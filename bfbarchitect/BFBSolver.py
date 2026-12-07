import logging
import time as _time

LOGGER = logging.getLogger('BFBArchitect')

def _build_bfb_string(consecutive_sequences):
    """Build a flat BFB segment list from sorted (i, j, d, t) tuples."""
    BFB_string = []
    for (i, j, d, _) in sorted(consecutive_sequences, key=lambda x: x[3]):
        if d == 0:
            BFB_string += list(range(i, j + 1))
        else:
            BFB_string += [-x for x in range(j, i - 1, -1)]
    return BFB_string

def _add_variable(model, name, **kwargs):
    """Create an ILP variable. PuLP 4 creates variables through the model; older PuLP constructs them directly."""
    if hasattr(model, 'add_variable'):
        return model.add_variable(name, **kwargs)
    from pulp import LpVariable
    return LpVariable(name=name, **kwargs)

def _cbc_command(max_time, max_threads):
    """Return the CBC command. PuLP 4 removed PULP_CBC_CMD, and Conda's older PuLP has no bundled CBC to run."""
    import pulp
    # A positive absolute gap can label zero-gap solves GapLimit in newer CBC.
    settings = dict(timeLimit=max_time, threads=max_threads, msg=0,
                    gapRel=0, gapAbs=0, options=["RandomS 42"])
    if hasattr(pulp, 'PULP_CBC_CMD'):
        bundled_cbc = pulp.PULP_CBC_CMD(**settings)
        if bundled_cbc.available():
            return bundled_cbc
    return pulp.COIN_CMD(**settings)


def _solve_cbc(model, max_time, max_threads, deadline):
    """Solve with CBC, retrying with another seed if the CBC process aborts.

    Some CBC builds hit an internal assertion on a particular search path.
    """
    from pulp import PulpSolverError

    for seed in (None, 1, 7):
        command = _cbc_command(max_time, max_threads)
        if seed is not None:
            command.options = [f'RandomS {seed}']
        try:
            return model.solve(command)
        except PulpSolverError:
            if seed == 7:
                raise
            if deadline is not None:
                max_time = deadline - _time.monotonic()
                if max_time <= 0:
                    raise
            LOGGER.warning('CBC stopped unexpectedly; retrying with another random seed.')


def _cbc_has_solution(model, result):
    """PuLP 4 returns solve statistics; PuLP 2/3 store solution status on the model."""
    if hasattr(result, 'has_solution'):
        return result.has_solution
    return model.sol_status in (1, 2)  # optimal or integer feasible


def _cbc_is_optimal(model, result):
    if hasattr(result, 'has_solution'):
        return result.has_solution and result.status.name == 'Optimal'
    # Old PuLP can report status=Optimal for a time-limited integer incumbent.
    return result == 1 and model.sol_status == 1


def _canonical_cbc_solution(model, objective, objective_value, order, decode, deadline, max_threads):
    """Fix each proved-optimal prefix within the original CBC time budget."""
    from pulp import PulpSolverError

    incumbent = decode()
    model += objective <= objective_value + 1e-7, 'canonical_primary_objective'
    for t, rank_objective in order:
        remaining = None if deadline is None else deadline - _time.monotonic()
        if remaining is not None and remaining <= 0:
            LOGGER.warning('CBC time budget exhausted before deterministic tie-break completed; returning the last feasible solution.')
            break
        model.setObjective(rank_objective)
        try:
            result = _solve_cbc(model, remaining, max_threads, deadline)
        except PulpSolverError:
            LOGGER.warning('CBC deterministic tie-break failed; returning the last feasible solution.')
            break
        if not _cbc_is_optimal(model, result):
            LOGGER.warning('CBC deterministic tie-break did not finish; returning the last feasible solution.')
            break
        incumbent = decode()
        rank = round(rank_objective.value())
        model += rank_objective == rank, f'canonical_prefix_{t}'
    return incumbent


def _reconstruct_endpoint(*args, **kwargs):
    # The endpoint module uses the CBC helpers above.
    if __package__:
        from bfbarchitect.endpoint import reconstruct_endpoint
    else:
        from endpoint import reconstruct_endpoint
    return reconstruct_endpoint(*args, **kwargs)


def reconstruct_BFB_cbc(C, L, R, start, max_time=900, max_threads=8, read_paths=None):
    strings, objective = _reconstruct_endpoint(
        C, L, R, start, 1, 'cbc', threads=max_threads, max_time=max_time, read_paths=read_paths)
    return strings[0], objective


def reconstruct_BFB_gurobi(C, L, R, start, max_time=900, max_threads=8, pool_solutions=50,
                           log_file=None, verbose=False, score_fn=None, min_lp_bound=None, read_paths=None):
    return _reconstruct_endpoint(
        C, L, R, start, 1, 'gurobi', threads=max_threads, max_time=max_time, pool_solutions=pool_solutions,
        log_file=log_file, verbose=verbose, score_fn=score_fn, min_lp_bound=min_lp_bound, read_paths=read_paths)


def reconstruct_BFB_mosek(C, L, R, start, max_time=900, max_threads=8, log_file=None, verbose=False, read_paths=None):
    return _reconstruct_endpoint(
        C, L, R, start, 1, 'mosek', threads=max_threads, max_time=max_time,
        log_file=log_file, verbose=verbose, read_paths=read_paths)


def check_BFB_string(string):
    if len(string) == 0:
        return False
    original_len = max([abs(seg) for seg in string])
    pos = len(string) - 1
    # print(pos)
    while pos >= original_len:
        # Find the longest palindromic suffix
        positions = [i for i, seg in enumerate(string[:pos]) if seg == -string[pos]]
        i = None
        for j in positions:
            if is_palindrome(string[j:pos+1]):
                i = j
                break
        if i == None:
            return False
        pos = (i+pos)//2
        # print(pos)
    return True

def is_palindrome(sequence):
    # Check if a new sequence is a palindrome with even length
    if len(sequence) % 2 == 1:
        return False
    i, mid = 0, len(sequence)//2
    while i < mid:
        if sequence[i] != -sequence[-i-1]:
            return False
        i += 1
    return True

def print_BFB_string(BFB_string, print_to_console=True):
    sequence = []
    for segment in BFB_string:
        if segment > 0:
            sequence.append(str(segment) + '+')
        else:
            # sequence += str(-segment) + '\u0305 '
            sequence.append(str(-segment) + '-')
    string = ','.join(sequence)
    if print_to_console:
        print(string)
    return string
