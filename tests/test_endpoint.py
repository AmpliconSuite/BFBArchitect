import unittest

from bfbarchitect.endpoint import reconstruct_endpoint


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
