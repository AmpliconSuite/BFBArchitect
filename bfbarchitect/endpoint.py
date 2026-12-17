"""BFB reconstruction using interval endpoints across all solvers."""
import logging
import math
import os
import sys
import tempfile
import time
from contextlib import contextmanager, nullcontext
from typing import NamedTuple, Optional


if __package__:
    from bfbarchitect.BFBSolver import (
        _add_variable, _build_bfb_string, _cbc_has_solution,
        _cbc_is_infeasible, _cbc_is_optimal, _solve_cbc,
    )
    from bfbarchitect.read_paths import add_read_path_model, normalize_read_paths, path_is_satisfied, read_path_metrics
else:
    from BFBSolver import (
        _add_variable, _build_bfb_string, _cbc_has_solution,
        _cbc_is_infeasible, _cbc_is_optimal, _solve_cbc,
    )
    from read_paths import add_read_path_model, normalize_read_paths, path_is_satisfied, read_path_metrics


UNSUPPORTED_FOLDBACK_COPY_PENALTY = 1.0
DEFAULT_MAX_TIME = 900  # seconds for one reconstruction, all of its solves included
LOGGER = logging.getLogger('BFBArchitect')
# Gurobi 13-14 and MOSEK 11.2 can, rarely, call a solution optimal that breaks a constraint or sets a binary variable
# to 0.5. Both report such violations themselves, and solving again without presolve avoids them.
MAX_VIOLATION = 1e-4


def _endpoint_model(cn_observed, left_observed, right_observed, direction, multiplicity, steps):
    """Build the interval model and expose its endpoint choices and decoder."""
    import pulp

    n = len(cn_observed)
    model = pulp.LpProblem('endpoint_BFB', sense=pulp.LpMinimize)
    segments = range(1, n + 1)
    times = range(1, steps + 1)
    orientation = {t: (t - 1 + (direction < 0)) % 2 for t in times}
    joins_at_last = multiplicity // 2
    joins_at_first = (multiplicity - 1) // 2

    def binary(name):
        return _add_variable(model, name, cat='Binary')

    start = {(t, i): binary(f'start_{t}_{i}') for t in times for i in segments}
    end = {(t, i): binary(f'end_{t}_{i}') for t in times for i in segments}
    left = {t: _add_variable(model, f'left_{t}', lowBound=1, upBound=n) for t in times}
    right = {t: _add_variable(model, f'right_{t}', lowBound=1, upBound=n) for t in times}
    for t in times:
        model += pulp.lpSum(start[t, i] for i in segments) == 1
        model += pulp.lpSum(end[t, i] for i in segments) == 1
        model += left[t] == pulp.lpSum(i * start[t, i] for i in segments)
        model += right[t] == pulp.lpSum(i * end[t, i] for i in segments)
        model += left[t] <= right[t]
    model += left[1] == 1
    model += right[1] == n
    # Each timestep starts at the end where the previous one stopped. The witness and palindrome constraints below
    # already imply this for whole solutions. Stating it rules out fractional ones, which speeds up every solver.
    for t in times[1:]:
        shared = end if orientation[t] else start
        for i in segments:
            model += shared[t, i] - shared[t - 1, i] == 0

    def guarded_equal(a, b, enabled):
        limit = (n - 1) * (1 - enabled)
        model.addConstraint(a - b <= limit)
        model.addConstraint(b - a <= limit)

    # Each appended interval needs a super consecutive sequence with a
    # palindrome between the two timesteps. Orientation fixes the parity.
    pairs = [(p, q) for p in times for q in range(p + 1, steps + 1, 2)]
    palindrome = {(p, q): binary(f'palindrome_{p}_{q}') for p, q in pairs}
    witness = {(p, q): binary(f'witness_{p}_{q}') for p, q in pairs}
    witnesses_by_step = {q: [] for q in range(2, steps + 1)}
    for p, q in pairs:
        inner = palindrome[p, q]
        if q == p + 1:
            model += inner == 1
        else:
            model += inner <= palindrome[p + 1, q - 1]
            guarded_equal(left[p + 1], left[q - 1], inner)
            guarded_equal(right[p + 1], right[q - 1], inner)
        use = witness[p, q]
        witnesses_by_step[q].append(use)
        model += use <= inner
        if orientation[q] == 0:
            guarded_equal(left[p], left[q], use)
            model += right[q] - right[p] <= (n - 1) * (1 - use)
        else:
            guarded_equal(right[p], right[q], use)
            model += left[p] - left[q] <= (n - 1) * (1 - use)
    for witnesses in witnesses_by_step.values():
        model += pulp.lpSum(witnesses) >= 1

    def discrepancy(observed, predicted, name):
        error = _add_variable(model, f'error_{name}', lowBound=0)
        model.addConstraint(predicted - observed <= error)
        model.addConstraint(observed - predicted <= error)
        return error

    copies = {i: _add_variable(model, f'cn_{i}', lowBound=0, upBound=steps) for i in segments}
    loss = []
    for i in segments:
        added = pulp.lpSum(start[t, i] for t in times)
        removed = pulp.lpSum(end[t, i - 1] for t in times) if i > 1 else 0
        model += copies[i] == (copies[i - 1] if i > 1 else 0) + added - removed
        loss.append(discrepancy(cn_observed[i - 1], multiplicity * copies[i], f'cn_{i}'))

        left_fb = multiplicity * pulp.lpSum(start[t, i] for t in range(1, steps) if orientation[t])
        right_fb = multiplicity * pulp.lpSum(end[t, i] for t in range(1, steps) if not orientation[t])
        # Alternating copies join half the time at the end of the unit and
        # the remaining times at its start.
        if joins_at_last:
            if orientation[steps]:
                left_fb += joins_at_last * start[steps, i]
            else:
                right_fb += joins_at_last * end[steps, i]
        if joins_at_first:
            if not orientation[1] and i == 1:
                left_fb += joins_at_first
            elif orientation[1] and i == n:
                right_fb += joins_at_first
        for side, observed, predicted in (
            ('left', left_observed[i - 1], left_fb),
            ('right', right_observed[i - 1], right_fb),
        ):
            loss.append(discrepancy(observed, predicted, f'{side}_{i}'))
            if observed == 0:
                loss.append(UNSUPPORTED_FOLDBACK_COPY_PENALTY * predicted)
    model += pulp.lpSum(loss)

    def decode(value=lambda var: var.value()):
        return [(round(value(left[t])), round(value(right[t])), orientation[t], t) for t in times]

    ranks = ((t, (n + 1) * left[t] + right[t]) for t in range(2, steps + 1))
    return model, decode, ranks, start, end, orientation


def endpoint_timesteps(cn, left, right, multiplicity):
    scaled_max_cn = max(cn) / multiplicity
    scaled_foldbacks = (sum(left) + sum(right)) / multiplicity
    return max(1, round(max(scaled_max_cn, scaled_foldbacks + 1)))


class _EndpointResult(NamedTuple):
    candidates: list
    objective: Optional[float]
    optimal: bool
    infeasible: bool = False  # proved, not merely unsolved in the time allowed


@contextmanager
def _mps_file(model):
    """Write the model as an MPS file for Gurobi or MOSEK to read.

    Gurobi and MOSEK are driven through their own APIs, not PuLP's solver adapters, whose internals
    change between PuLP releases. PuLP's part is building the model and writing it as MPS.
    """
    import pulp

    if model.sense != pulp.LpMinimize:
        raise ValueError('The endpoint model must be a minimization')
    with tempfile.TemporaryDirectory(prefix='bfbarchitect_') as directory:
        path = os.path.join(directory, 'endpoint.mps')
        model.writeMPS(path)
        yield path


def _solve_gurobi(model, decode, endpoint_choices, *, threads, seconds, log_file, verbose,
                  pool_solutions, score_fn):
    import gurobipy
    from gurobipy import GRB

    env = gurobipy.Env(empty=True)
    native = None
    try:
        env.setParam('OutputFlag', int(bool(verbose or log_file)))
        env.setParam('LogToConsole', int(verbose))
        if log_file:
            env.setParam('LogFile', str(log_file))
        env.start()
        with _mps_file(model) as path:
            native = gurobipy.read(path, env)
        parameters = dict(Threads=threads, Seed=42, MIPGap=0, MIPGapAbs=0, FeasibilityTol=1e-8, IntFeasTol=1e-8)
        if seconds is not None:
            parameters['TimeLimit'] = seconds
        if pool_solutions > 1:
            parameters.update(PoolSearchMode=2, PoolSolutions=pool_solutions, PoolGap=0.0)
        for name, value in parameters.items():
            native.setParam(name, value)
        gurobi_vars = {var.VarName: var for var in native.getVars()}
        # MPS files do not carry the constant part of the objective.
        offset = model.objective.constant - native.ObjCon
        if pool_solutions > 1:
            for name, gurobi_var in gurobi_vars.items():
                gurobi_var.PoolIgnore = int(name not in endpoint_choices)

        def callback(problem, where):
            if where != GRB.Callback.MIPSOL:
                return
            objective = problem.cbGet(GRB.Callback.MIPSOL_OBJ)
            if objective >= GRB.INFINITY:
                return
            sequence = _build_bfb_string(decode(lambda var: problem.cbGetSolution(gurobi_vars[var.name])))
            try:
                score = score_fn(sequence)
            except Exception as exc:
                LOGGER.warning('Could not score the Gurobi incumbent: %s', exc)
            else:
                LOGGER.info('  [incumbent] obj=%.4f score=%.4f', objective + offset, score)

        def violated():
            return native.SolCount and max(native.ConstrVio, native.BoundVio, native.IntVio) > MAX_VIOLATION

        native.optimize(callback if score_fn is not None else None)
        if violated():
            if seconds is not None:
                native.setParam('TimeLimit', max(0, seconds - native.Runtime))
            native.setParam('Presolve', 0)
            native.reset()
            native.optimize(callback if score_fn is not None else None)
            if violated():
                LOGGER.warning('Gurobi returned a solution that breaks the constraints; ignoring it.')
                return _EndpointResult([], None, False)
        optimal = native.Status == GRB.OPTIMAL
        if not native.SolCount:
            # The objective cannot be negative, so INF_OR_UNBD also means infeasible.
            return _EndpointResult([], None, False, native.Status in (GRB.INFEASIBLE, GRB.INF_OR_UNBD))

        objective = native.ObjVal + offset
        if pool_solutions == 1:
            return _EndpointResult([decode(lambda var: gurobi_vars[var.name].X)], objective, optimal)
        value_attr = getattr(GRB.Attr, 'PoolNX', 'Xn')
        objective_attr = getattr(GRB.Attr, 'PoolNObjVal', 'PoolObjVal')
        schedules = []
        for index in range(native.SolCount):
            native.Params.SolutionNumber = index
            if abs(native.getAttr(objective_attr) + offset - objective) <= 1e-7:
                schedules.append(tuple(decode(lambda var: gurobi_vars[var.name].getAttr(value_attr))))
        return _EndpointResult(list(dict.fromkeys(schedules)), objective, optimal)
    finally:
        if native is not None:
            native.dispose()
        env.dispose()


def _solve_mosek(model, *, threads, seconds, log_file, verbose):
    """Solve with MOSEK and store the solution in the PuLP variables. Returns (has_solution, optimal, infeasible)."""
    import mosek

    with (open(log_file, 'a') if log_file else nullcontext()) as log, mosek.Env() as env, env.Task() as task:
        stream = log.write if log else (sys.stdout.write if verbose else None)
        if stream:
            task.set_Stream(mosek.streamtype.log, stream)
            task.set_Stream(mosek.streamtype.msg, stream)
        task.putintparam(mosek.iparam.read_mps_format, mosek.mpsformat.free)
        with _mps_file(model) as path:
            task.readdata(path)
        task.putintparam(mosek.iparam.num_threads, threads)
        task.putdouparam(mosek.dparam.mio_tol_rel_gap, 0.0)
        task.putdouparam(mosek.dparam.mio_tol_abs_gap, 0.0)
        for presolve in (mosek.presolvemode.free, mosek.presolvemode.off):
            task.putintparam(mosek.iparam.presolve_use, presolve)
            if seconds is not None:
                task.putdouparam(mosek.dparam.optimizer_max_time, seconds)
            task.optimize()
            if stream:
                task.solutionsummary(mosek.streamtype.msg)
            if not task.solutiondef(mosek.soltype.itg):
                return False, False, False
            status = task.getsolsta(mosek.soltype.itg)
            optimal = status == mosek.solsta.integer_optimal
            if not (optimal or status == mosek.solsta.prim_feas):
                infeasible = task.getprosta(mosek.soltype.itg) in (
                    mosek.prosta.prim_infeas, mosek.prosta.prim_infeas_or_unbounded)
                return False, False, infeasible
            info = task.getsolutioninfo(mosek.soltype.itg)  # 1, 2, 5: constraint, bound and integer violations
            if max(info[1], info[2], info[5]) <= MAX_VIOLATION:
                break
            task.deletesolution(mosek.soltype.itg)
            if seconds is not None:
                seconds = max(0, seconds - task.getdouinf(mosek.dinfitem.optimizer_time))
        else:
            LOGGER.warning('MOSEK returned a solution that breaks the constraints; ignoring it.')
            return False, False, False
        names = [task.getvarname(index) for index in range(task.getnumvar())]
        values = dict(zip(names, task.getxx(mosek.soltype.itg)))
    for var in model.variables():
        if var.name in values:
            var.varValue = values[var.name]
    return True, optimal, False


def _solve_once(model, decode, endpoint_choices, solver, *, seconds, deadline, threads,
                log_file, verbose, pool_solutions, score_fn=None):
    import pulp

    if solver == 'gurobi':
        return _solve_gurobi(model, decode, endpoint_choices, threads=threads, seconds=seconds,
                             log_file=log_file, verbose=verbose, pool_solutions=pool_solutions,
                             score_fn=score_fn)
    if solver == 'mosek':
        has_solution, optimal, infeasible = _solve_mosek(model, threads=threads, seconds=seconds,
                                                         log_file=log_file, verbose=verbose)
    else:
        result = _solve_cbc(model, seconds, threads, deadline)
        has_solution = _cbc_has_solution(model, result)
        optimal = _cbc_is_optimal(model, result)
        infeasible = _cbc_is_infeasible(result)
    if not has_solution:
        return _EndpointResult([], None, False, infeasible)
    return _EndpointResult([decode()], pulp.value(model.objective), optimal)


def _read_path_tiebreak(model, paths, start, end, orientation, primary, whole, solve, deadline):
    from pulp import PulpSolverError, lpSum

    def support(schedule):
        sequence = _build_bfb_string(schedule)
        return read_path_metrics(sequence, paths)['support_satisfied']

    best_support = max(map(support, primary.candidates))
    incumbents = [schedule for schedule in primary.candidates if support(schedule) == best_support]
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
        LOGGER.warning('Solver time budget exhausted before read-path tie-break.')
        return _EndpointResult(incumbents, primary.objective, False)

    template = _build_bfb_string([(1, len(start) // len(orientation), orientation[1], 1)])
    variable_paths = [path for path in paths if not path_is_satisfied(template, path.segments)]
    weighted = add_read_path_model(model, variable_paths, start, end, orientation,
                                   lambda name: _add_variable(model, name, cat='Binary'))
    if not weighted:
        return primary
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
        LOGGER.warning('Solver time budget exhausted while building read-path constraints.')
        return _EndpointResult(incumbents, primary.objective, False)

    _limit_objective(model, primary.objective, whole, 'read_primary_objective')
    model.setObjective(-lpSum(weighted))
    try:
        secondary = solve(remaining)
    except PulpSolverError:
        LOGGER.warning('Read-path tie-break failed; returning the best available incumbent.')
        return _EndpointResult(incumbents, None, False)
    if secondary.candidates and support(secondary.candidates[0]) < best_support:
        # The solver missed a sequence it was given. Its objective must not steer the canonical tie-break.
        LOGGER.warning('Read-path tie-break returned less read support than a known sequence; keeping that sequence, '
                       'which may differ between runs.')
        return _EndpointResult(incumbents, None, False)
    if secondary.candidates:
        incumbents = secondary.candidates
    if not secondary.optimal:
        LOGGER.warning('Read-path tie-break did not prove optimality; returning the best available incumbent.')
    return _EndpointResult(incumbents, secondary.objective, secondary.optimal)


def _limit_objective(model, limit, whole, name):
    """Constrain the current objective to at most `limit`.

    Whole-number counts give whole-number fits, so a half-unit margin is exact and leaves no room for solver rounding.
    """
    model += model.objective <= (math.floor(limit + 1e-5) + 0.5 if whole else limit + 1e-7), name


def _canonical_solution(model, result, ranks, n, whole, solve, deadline, solver):
    """Choose one of the solutions tied at the proved optimum, the same one for every solver, thread count and seed.

    Keep the objective at its optimum. Then, from timestep 2 on, minimize (n + 1) * left + right and fix that
    timestep before moving to the next: the lowest left segment wins, then the lowest right segment.
    """
    from pulp import PulpSolverError

    incumbent = result.candidates[0]
    _limit_objective(model, result.objective, whole, 'canonical_primary_objective')
    for t, rank in ranks:
        remaining = None if deadline is None else deadline - time.monotonic()
        if remaining is not None and remaining <= 0:
            problem = 'ran out of time'
        else:
            model.setObjective(rank)
            try:
                step = solve(remaining)
            except PulpSolverError:
                problem = 'failed'
            else:
                problem = None if step.optimal else 'did not finish'
        if problem:
            LOGGER.warning('%s tie-break %s; returning the last sequence found, which may differ between runs.',
                           solver.upper(), problem)
            break
        incumbent = step.candidates[0]
        left, right = incumbent[t - 1][:2]
        model += rank == (n + 1) * left + right, f'canonical_prefix_{t}'
    return incumbent


def reconstruct_endpoint(cn, left, right, direction, multiplicity, solver, *, threads=8,
                         log_file=None, verbose=False, max_time=DEFAULT_MAX_TIME, read_paths=None,
                         pool_solutions=1, min_lp_bound=None, score_fn=None):
    """Fit full-count observations, then break ties: by read support if given, then by the canonical rule.

    min_lp_bound is the largest acceptable fit per BFB subsequence. Returns ([], None) if nothing fits within it.
    max_time is in seconds and covers every solve of this reconstruction.
    """
    paths = normalize_read_paths(read_paths, len(cn))
    steps = endpoint_timesteps(cn, left, right, multiplicity)
    LOGGER.info('ILP timesteps: %d. Unsupported foldback penalty: %g per copy.',
                steps, UNSUPPORTED_FOLDBACK_COPY_PENALTY)
    model, decode, ranks, start, end, orientation = _endpoint_model(cn, left, right, direction, multiplicity, steps)
    endpoint_choices = {var.name for var in start.values()} | {var.name for var in end.values()}
    deadline = None if max_time is None else time.monotonic() + max_time

    def solve(seconds, *, score_fn=None):
        return _solve_once(
            model, decode, endpoint_choices, solver, seconds=seconds, deadline=deadline, threads=threads,
            log_file=log_file, verbose=verbose, pool_solutions=pool_solutions, score_fn=score_fn)

    whole = all(float(count).is_integer() for count in (*cn, *left, *right))
    if min_lp_bound is not None:
        # Users supply a bound per BFB subsequence. The model fits full counts.
        _limit_objective(model, min_lp_bound * multiplicity, whole, 'fit_limit')
    primary = solve(max_time, score_fn=score_fn)
    if not primary.candidates:
        if min_lp_bound is None:
            raise RuntimeError(f'{solver.upper()} did not return a feasible integer BFB solution')
        if primary.infeasible:
            LOGGER.info('No BFB sequence fits within the limit of %g per copy.', min_lp_bound)
        else:
            LOGGER.warning('%s stopped before finding a BFB sequence within the fit limit of %g per copy or ruling one '
                           'out; returning none.', solver.upper(), min_lp_bound)
        return [], None

    result = primary
    if not primary.optimal:
        LOGGER.warning('%s did not prove the ILP objective optimal; using the best feasible sequence, '
                       'which may differ between runs.', solver.upper())
    elif paths:
        result = _read_path_tiebreak(model, paths, start, end, orientation, primary, whole, solve, deadline)

    candidates = result.candidates
    # A Gurobi solution pool (--multiple) returns the tied sequences themselves.
    if result.optimal and (pool_solutions == 1 or solver != 'gurobi'):
        candidates = [_canonical_solution(model, result, ranks, len(cn), whole and not paths, solve, deadline, solver)]
    return [_build_bfb_string(schedule) for schedule in candidates], primary.objective
