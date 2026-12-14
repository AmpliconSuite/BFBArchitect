"""BFB reconstruction using interval endpoints across all solvers."""
import logging
import os
import sys
import tempfile
import time
from contextlib import contextmanager, nullcontext
from typing import NamedTuple, Optional


if __package__:
    from bfbarchitect.BFBSolver import (
        _add_variable, _build_bfb_string, _canonical_cbc_solution,
        _cbc_has_solution, _cbc_is_optimal, _solve_cbc,
    )
    from bfbarchitect.read_paths import add_read_path_model, normalize_read_paths, path_is_satisfied, read_path_metrics
else:
    from BFBSolver import (
        _add_variable, _build_bfb_string, _canonical_cbc_solution,
        _cbc_has_solution, _cbc_is_optimal, _solve_cbc,
    )
    from read_paths import add_read_path_model, normalize_read_paths, path_is_satisfied, read_path_metrics


UNSUPPORTED_FOLDBACK_COPY_PENALTY = 1.0
LOGGER = logging.getLogger('BFBArchitect')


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
    cutoff_hit: bool = False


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
                  pool_solutions, cutoff, score_fn):
    import gurobipy
    from gurobipy import GRB

    env = gurobipy.Env(empty=True)
    native = None
    cutoff_hit = False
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
            nonlocal cutoff_hit
            # Gurobi can finish at the root without emitting a MIPNODE callback.
            if cutoff is not None and where == GRB.Callback.MIP:
                if (problem.cbGet(GRB.Callback.MIP_NODCNT) == 0
                        and cutoff + 1e-7 < problem.cbGet(GRB.Callback.MIP_OBJBND) + offset < GRB.INFINITY):
                    cutoff_hit = True
                    problem.terminate()
            elif score_fn is not None and where == GRB.Callback.MIPSOL:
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

        if cutoff is not None or score_fn is not None:
            native.optimize(callback)
        else:
            native.optimize()
        optimal = native.Status == GRB.OPTIMAL
        # A model solved entirely in presolve may not report a root bound.
        if cutoff is not None and optimal and native.NodeCount == 0 and native.ObjBound + offset > cutoff + 1e-7:
            cutoff_hit = True
        if cutoff_hit:
            LOGGER.info('Gurobi endpoint root LP bound exceeded the configured cutoff.')
            return _EndpointResult([], None, False, cutoff_hit=True)
        if not native.SolCount:
            return _EndpointResult([], None, False)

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
    """Solve with MOSEK and store the solution in the PuLP variables. Returns (has_solution, optimal)."""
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
        if seconds is not None:
            task.putdouparam(mosek.dparam.optimizer_max_time, seconds)
        task.optimize()
        if stream:
            task.solutionsummary(mosek.streamtype.msg)
        if not task.solutiondef(mosek.soltype.itg):
            return False, False
        status = task.getsolsta(mosek.soltype.itg)
        optimal = status == mosek.solsta.integer_optimal
        if not (optimal or status == mosek.solsta.prim_feas):
            return False, False
        names = [task.getvarname(index) for index in range(task.getnumvar())]
        values = dict(zip(names, task.getxx(mosek.soltype.itg)))
    for var in model.variables():
        if var.name in values:
            var.varValue = values[var.name]
    return True, optimal


def _solve_once(model, decode, endpoint_choices, solver, *, seconds, deadline, threads,
                log_file, verbose, pool_solutions, cutoff=None, score_fn=None):
    import pulp

    if solver == 'gurobi':
        return _solve_gurobi(model, decode, endpoint_choices, threads=threads, seconds=seconds,
                             log_file=log_file, verbose=verbose, pool_solutions=pool_solutions,
                             cutoff=cutoff, score_fn=score_fn)
    if solver == 'mosek':
        has_solution, optimal = _solve_mosek(model, threads=threads, seconds=seconds,
                                             log_file=log_file, verbose=verbose)
    else:
        result = _solve_cbc(model, seconds, threads, deadline)
        has_solution = _cbc_has_solution(model, result)
        optimal = _cbc_is_optimal(model, result)
    if not has_solution:
        return _EndpointResult([], None, False)
    return _EndpointResult([decode()], pulp.value(model.objective), optimal)


def _read_path_tiebreak(model, paths, start, end, orientation, primary, solve, deadline):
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

    model += model.objective <= primary.objective + 1e-7, 'read_primary_objective'
    model.setObjective(-lpSum(weighted))
    try:
        secondary = solve(remaining)
    except PulpSolverError:
        LOGGER.warning('Read-path tie-break failed; returning the best available incumbent.')
        return _EndpointResult(incumbents, None, False)
    if secondary.candidates and support(secondary.candidates[0]) >= best_support:
        incumbents = secondary.candidates
    if not secondary.optimal:
        LOGGER.warning('Read-path tie-break did not prove optimality; returning the best available incumbent.')
    return _EndpointResult(incumbents, secondary.objective, secondary.optimal)


def reconstruct_endpoint(cn, left, right, direction, multiplicity, solver, *, threads=8,
                         log_file=None, verbose=False, max_time=900, read_paths=None,
                         pool_solutions=1, min_lp_bound=None, score_fn=None):
    """Fit full-count observations, then optionally optimize read support on tied fits."""
    paths = normalize_read_paths(read_paths, len(cn))
    steps = endpoint_timesteps(cn, left, right, multiplicity)
    LOGGER.info('ILP timesteps: %d. Unsupported foldback penalty: %g per copy.',
                steps, UNSUPPORTED_FOLDBACK_COPY_PENALTY)
    model, decode, ranks, start, end, orientation = _endpoint_model(cn, left, right, direction, multiplicity, steps)
    endpoint_choices = {var.name for var in start.values()} | {var.name for var in end.values()}
    deadline = None if max_time is None else time.monotonic() + max_time

    def solve(seconds, *, cutoff=None, score_fn=None):
        return _solve_once(
            model, decode, endpoint_choices, solver, seconds=seconds, deadline=deadline, threads=threads,
            log_file=log_file, verbose=verbose, pool_solutions=pool_solutions, cutoff=cutoff, score_fn=score_fn)

    # Users supply a bound per BFB subsequence. The model fits full counts.
    cutoff = None if min_lp_bound is None else min_lp_bound * multiplicity
    primary = solve(max_time, cutoff=cutoff, score_fn=score_fn)
    if primary.cutoff_hit:
        return [], None
    if not primary.candidates:
        raise RuntimeError(f'{solver.upper()} did not return a feasible integer BFB solution')

    result = primary
    if not primary.optimal:
        LOGGER.warning('%s did not prove the ILP objective optimal; using the best feasible sequence.',
                       solver.upper())
    elif paths:
        result = _read_path_tiebreak(model, paths, start, end, orientation, primary, solve, deadline)

    candidates = result.candidates
    if solver == 'cbc' and result.optimal:
        candidates = [_canonical_cbc_solution(model, model.objective, result.objective,
                                              ranks, decode, deadline, threads)]
    return [_build_bfb_string(schedule) for schedule in candidates], primary.objective
