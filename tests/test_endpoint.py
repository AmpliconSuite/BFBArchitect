import itertools
import types
import unittest
from unittest.mock import patch

import pulp
from bfbarchitect import endpoint
from bfbarchitect.endpoint import reconstruct_endpoint

SOLVERS = ('gurobi', 'mosek', 'cbc')


def intervals(sequence):
    """The (left, right) segments of each timestep. Consecutive timesteps have opposite signs."""
    blocks = [[abs(s) for s in block] for _, block in itertools.groupby(sequence, key=lambda s: s > 0)]
    return [(min(block), max(block)) for block in blocks]


class EndpointTests(unittest.TestCase):
    def test_first_join_uses_original_count_scale_and_copy_penalty(self):
        for cn, left, right, direction, sequence in (
            ([3, 6], [0, 1], [0, 3], 1, [1, 2, -2]),
            ([6, 3], [3, 0], [1, 0], -2, [-2, -1, 1]),
        ):
            with self.subTest(direction=direction):
                strings, objective = reconstruct_endpoint(cn, left, right, direction, 3, 'cbc', threads=1)
                self.assertEqual(strings, [sequence])
                self.assertAlmostEqual(objective, 2.0)

    def test_commercial_solvers_match_cbc(self):
        # Gurobi and MOSEK go through solver-specific PuLP adapter code that changed in PuLP 4.
        for solver in ('gurobi', 'mosek'):
            for cn, left, right, direction, sequence in (
                ([3, 6], [0, 1], [0, 3], 1, [1, 2, -2]),
                ([6, 3], [3, 0], [1, 0], -2, [-2, -1, 1]),
            ):
                with self.subTest(solver=solver, direction=direction):
                    strings, objective = self.solve(solver, cn, left, right, 3, direction=direction)
                    self.assertEqual(strings, [sequence])
                    self.assertAlmostEqual(objective, 2.0)

    def gurobi(self, cn, left, right, multiplicity, *, direction=1, threads=1, **kwargs):
        return self.solve('gurobi', cn, left, right, multiplicity, direction=direction, threads=threads, **kwargs)

    def solve(self, solver, cn, left, right, multiplicity, *, direction=1, threads=1, **kwargs):
        try:
            return reconstruct_endpoint(cn, left, right, direction, multiplicity, solver,
                                        threads=threads, **kwargs)
        except ImportError as exc:
            self.skipTest(str(exc))
        except Exception as exc:
            if 'license' in str(exc).lower():
                self.skipTest(str(exc))
            raise

    def test_pool_returns_distinct_endpoint_schedules_with_best_objective(self):
        strings, objective = self.gurobi([2, 3], [0, 0], [0, 1], 1, pool_solutions=50)
        self.assertCountEqual(strings, [[1, 2, -2, 2], [1, 2, -2, -1, 1, 2]])
        self.assertAlmostEqual(objective, 3.0)

    def test_every_solver_returns_the_same_tied_sequence(self):
        # Each case has at least two sequences with the best fit.
        for cn, left, right, direction in (
            ([2, 3], [0, 0], [0, 1], 1),
            ([6, 5, 7], [2, 0, 1], [0, 1, 2], 1),
            ([4, 7, 6, 3], [2, 2, 2, 0], [0, 0, 1, 0], -4),
        ):
            tied, best = self.gurobi(cn, left, right, 1, direction=direction, pool_solutions=50)
            self.assertGreater(len(tied), 1)
            self.assertLess(len(tied), 50)
            expected = min(tied, key=intervals)
            for solver in SOLVERS:
                for threads in (1, 2):
                    with self.subTest(cn=cn, direction=direction, solver=solver, threads=threads):
                        strings, objective = self.solve(solver, cn, left, right, 1,
                                                        direction=direction, threads=threads)
                        self.assertEqual(strings, [expected])
                        self.assertAlmostEqual(objective, best)

    def test_unfinished_tiebreak_keeps_the_best_fit_and_warns(self):
        solve_once, calls = endpoint._solve_once, []

        def stop_after_primary(*args, **kwargs):
            calls.append(solve_once(*args, **kwargs) if not calls else endpoint._EndpointResult([], None, False))
            return calls[-1]

        for solver in SOLVERS:
            calls.clear()
            with self.subTest(solver=solver), \
                    patch.object(endpoint, '_solve_once', side_effect=stop_after_primary), \
                    self.assertLogs('BFBArchitect', level='WARNING') as logs:
                strings, objective = self.solve(solver, [2, 3], [0, 0], [0, 1], 1)
                self.assertEqual(strings, [endpoint._build_bfb_string(calls[0].candidates[0])])
                self.assertAlmostEqual(objective, 3.0)
                self.assertIn('may differ between runs', logs.output[-1])

    def test_fit_limit_rejects_the_same_fits_with_every_solver(self):
        cn, left, right = [9, 17, 4], [4, 5, 0], [0, 5, 1]  # best fit 4 at multiplicity 2
        for solver in SOLVERS:
            with self.subTest(solver=solver):
                free = self.solve(solver, cn, left, right, 2, direction=-3)
                self.assertAlmostEqual(free[1], 4.0)
                self.assertEqual(self.solve(solver, cn, left, right, 2, direction=-3, min_lp_bound=2), free)
                with patch.object(endpoint.LOGGER, 'warning') as warning:
                    self.assertEqual(
                        self.solve(solver, cn, left, right, 2, direction=-3, min_lp_bound=1.9), ([], None))
                warning.assert_not_called()  # proved, not out of time

    def test_fit_limit_undecided_in_time_warns_and_returns_nothing(self):
        unfinished = types.SimpleNamespace(has_solution=False, status=types.SimpleNamespace(name='TimeLimit'))
        with patch.object(pulp.LpProblem, 'solve', return_value=unfinished), \
                self.assertLogs('BFBArchitect', level='WARNING') as logs:
            self.assertEqual(reconstruct_endpoint([2, 3], [0, 0], [0, 1], 1, 1, 'cbc', min_lp_bound=25), ([], None))
        self.assertIn('stopped before finding', logs.output[-1])

    def test_gurobi_cutoff_uses_full_objective_including_fixed_join(self):
        # One subsequence per interval, with one missing foldback at each end.
        self.assertEqual(self.gurobi([3], [0], [0], 3, min_lp_bound=1.34), ([[1]], 4.0))
        self.assertEqual(self.gurobi([3], [0], [0], 3, min_lp_bound=1.30), ([], None))

    def test_gurobi_cutoff_can_stop_a_model_solved_at_the_root(self):
        cn, left, right = [9, 17, 4], [4, 5, 0], [0, 5, 1]
        strings, objective = self.gurobi(cn, left, right, 2, direction=-3, threads=2, min_lp_bound=2.1)
        self.assertTrue(strings)
        self.assertAlmostEqual(objective, 4.0)
        self.assertEqual(
            self.gurobi(cn, left, right, 2, direction=-3, threads=2, min_lp_bound=0.01),
            ([], None),
        )
