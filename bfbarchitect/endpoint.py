"""Single-sequence BFB reconstruction using interval endpoints."""
import logging
import time
from pathlib import Path


if __package__:
    from bfbarchitect.BFBSolver import (
        _add_variable, _build_bfb_string, _canonical_cbc_solution,
        _cbc_has_solution, _cbc_is_optimal, _solve_cbc,
    )
else:
    from BFBSolver import (
        _add_variable, _build_bfb_string, _canonical_cbc_solution,
        _cbc_has_solution, _cbc_is_optimal, _solve_cbc,
    )


UNSUPPORTED_FOLDBACK_COPY_PENALTY = 1.0
LOGGER = logging.getLogger('BFBArchitect')


def _endpoint_model(cn_observed, left_observed, right_observed, direction, multiplicity, steps):
    """Build the interval model and return its decoder and CBC tie-break order."""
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

    def decode():
        return [(round(left[t].value()), round(right[t].value()), orientation[t], t) for t in times]

    ranks = ((t, (n + 1) * left[t] + right[t]) for t in range(2, steps + 1))
    return model, decode, ranks


def endpoint_timesteps(cn, left, right, multiplicity):
    scaled_max_cn = max(cn) / multiplicity
    scaled_foldbacks = (sum(left) + sum(right)) / multiplicity
    return max(1, round(max(scaled_max_cn, scaled_foldbacks + 1)))


def reconstruct_endpoint(cn, left, right, direction, multiplicity, solver,
                         *, threads=8, log_file=None, verbose=False, max_time=900):
    """Return one BFB sequence fitted to full-count observations."""
    import pulp

    steps = endpoint_timesteps(cn, left, right, multiplicity)
    LOGGER.info('ILP timesteps: %d. Unsupported foldback penalty: %g per copy.',
                steps, UNSUPPORTED_FOLDBACK_COPY_PENALTY)
    model, decode, ranks = _endpoint_model(cn, left, right, direction, multiplicity, steps)
    if solver == 'gurobi':
        from gurobipy import GRB

        native_log = str(Path(log_file).with_suffix('.gurobi.log')) if log_file else None
        adapter = pulp.GUROBI(msg=bool(verbose or native_log), LogToConsole=int(verbose),
                              logPath=native_log, threads=threads, Seed=42, timeLimit=max_time,
                              MIPGap=0, MIPGapAbs=0, FeasibilityTol=1e-8, IntFeasTol=1e-8)
        try:
            model.solve(adapter)
            has_solution = model.solverModel.SolCount > 0
            optimal = model.solverModel.Status == GRB.OPTIMAL
        finally:
            adapter.close()
    elif solver == 'mosek':
        import mosek

        adapter = pulp.MOSEK(msg=verbose, timeLimit=max_time, options={
            'MSK_IPAR_NUM_THREADS': threads, 'MSK_DPAR_MIO_TOL_REL_GAP': 0.0, 'MSK_DPAR_MIO_TOL_ABS_GAP': 0.0,
        })
        model.solve(adapter)
        optimal = adapter.solsta == mosek.solsta.integer_optimal
        has_solution = optimal or adapter.solsta == mosek.solsta.prim_feas
    else:
        deadline = time.monotonic() + max_time
        result = _solve_cbc(model, max_time, threads, deadline)
        has_solution = _cbc_has_solution(model, result)
        optimal = _cbc_is_optimal(model, result)

    if not has_solution:
        raise RuntimeError(f'{solver.upper()} did not return a feasible integer BFB solution')
    objective_value = pulp.value(model.objective)
    if solver == 'cbc' and optimal:
        schedule = _canonical_cbc_solution(model, model.objective, objective_value,
                                           ranks, decode, deadline, threads)
    else:
        schedule = decode()
        if not optimal:
            LOGGER.warning('%s did not prove the ILP objective optimal; using the best feasible sequence.',
                           solver.upper())
    return [_build_bfb_string(schedule)], objective_value
