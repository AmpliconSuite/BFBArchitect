import contextlib
import io
import logging
import sys
import types
import unittest
from unittest.mock import patch

import pulp
import bfbarchitect.BFBSolver as solver
import bfbarchitect.endpoint as endpoint
import bfbarchitect.BFBArchitect as bfb
import bfbarchitect.batch_run as batch
from bfbarchitect.BFBArchitect import compute_bfb_scores
from enumerate_bfb import fit


class CbcTieBreakTests(unittest.TestCase):
    cn, lf, rf = [2, 3], [0, 0], [0, 1]

    def test_default_canonicalizes_tied_solutions(self):
        with patch.object(endpoint, '_canonical_solution',
                          wraps=endpoint._canonical_solution) as canonical:
            sequence, objective = solver.reconstruct_BFB_cbc(
                self.cn, self.lf, self.rf, 1, max_time=30, max_threads=1)
        canonical.assert_called_once()
        self.assertEqual(sequence, [1, 2, -2, -1, 1, 2])
        self.assertAlmostEqual(objective, 3.0)

    def test_public_reconstruction_is_deterministic_by_default(self):
        segments = [('chr1', 1, 100, 3, 0, 0), ('chr1', 101, 200, 4, 0, 0)]
        strings, scores, multiplicity = bfb.reconstruct_bfb(
            segments, self.cn, self.lf, self.rf, 0, solver='cbc', silent=True, threads=1)
        self.assertEqual(strings, [[1, 2, -2, -1, 1, 2]])
        self.assertAlmostEqual(scores[0], 10 / 3)
        self.assertEqual(multiplicity, 1)

    def test_cli_has_no_tiebreak_switch(self):
        output = io.StringIO()
        with patch.object(sys, 'argv', ['BFBArchitect.py', '--help']), \
                contextlib.redirect_stdout(output), self.assertRaises(SystemExit) as result:
            bfb.main()
        self.assertEqual(result.exception.code, 0)
        self.assertNotIn('--deterministic-cbc', output.getvalue())

    def test_batch_cli_has_no_tiebreak_switch(self):
        self.assertNotIn('--deterministic-cbc', batch.build_parser().format_help())

    def test_automatic_fallback_to_cbc_is_deterministic(self):
        reconstruct_endpoint = bfb.reconstruct_endpoint

        def call_endpoint(cn, lf, rf, direction, multiplicity, backend, **kwargs):
            if backend == 'gurobi':
                raise RuntimeError('Gurobi license unavailable')
            return reconstruct_endpoint(cn, lf, rf, direction, multiplicity, backend, **kwargs)

        with patch.object(bfb, 'reconstruct_endpoint', side_effect=call_endpoint), \
                patch.object(bfb, '_detect_non_gurobi_solver', return_value='cbc'):
            strings, objective = bfb._solve_bfb_ilp(
                self.cn, self.lf, self.rf, 1, solver='gurobi', multiple=False,
                auto_solver=True, warn=False, threads=1)
        self.assertEqual(strings, [[1, 2, -2, -1, 1, 2]])
        self.assertAlmostEqual(objective, 3.0)

    def test_tied_solutions_are_identical_across_seeds_and_threads(self):
        command = solver._cbc_command
        expected = {}
        for start in (1, -1):
            for seed, threads in ((1, 1), (42, 1), (7, 2)):
                def seeded_command(max_time, max_threads):
                    result = command(max_time, max_threads)
                    result.options = [f'RandomS {seed}', f'randomCbcSeed {seed}']
                    return result
                with self.subTest(start=start, seed=seed, threads=threads), \
                        patch.object(solver, '_cbc_command', side_effect=seeded_command):
                    sequence, objective = solver.reconstruct_BFB_cbc(
                        self.cn, self.lf, self.rf, start, max_time=30, max_threads=threads)
                    self.assertAlmostEqual(objective, 3.0 if start == 1 else 2.0)
                    self.assertTrue(solver.check_BFB_string(sequence))
                    score = compute_bfb_scores(self.cn, self.lf, self.rf, [sequence], 1,
                                               logging.getLogger('test'), silent=True)
                    if start not in expected:
                        expected[start] = (sequence, score)
                    self.assertEqual((sequence, score), expected[start])
        self.assertEqual(expected[1][0], [1, 2, -2, -1, 1, 2])
        self.assertAlmostEqual(expected[1][1][0], 10 / 3)

    def test_primary_objective_is_preserved(self):
        original_solve = pulp.LpProblem.solve
        for start in (1, -1):
            primary = []

            def record_primary(model, command):
                result = original_solve(model, command)
                if not primary:
                    primary.append(model.objective.value())
                return result

            with self.subTest(start=start), patch.object(pulp.LpProblem, 'solve', new=record_primary):
                sequence, objective = solver.reconstruct_BFB_cbc(
                    self.cn, self.lf, self.rf, start, max_time=30, max_threads=1)
                self.assertAlmostEqual(objective, primary[0])
                self.assertAlmostEqual(fit(sequence, self.cn, self.lf, self.rf), objective)
                self.assertAlmostEqual(objective, 3.0 if start == 1 else 2.0)

    def test_interrupted_tiebreak_keeps_the_original_feasible_sequence(self):
        original_solve = pulp.LpProblem.solve
        original_decode = endpoint._solve_once
        snapshots = []

        def record_primary(*args, **kwargs):
            result = original_decode(*args, **kwargs)
            if not snapshots:
                snapshots.append(solver._build_bfb_string(result.candidates[0]))
            return result

        def interrupted(model, command):
            if snapshots:
                return types.SimpleNamespace(has_solution=False,
                                             status=types.SimpleNamespace(name='TimeLimit'))
            return original_solve(model, command)

        with patch.object(pulp.LpProblem, 'solve', new=interrupted), \
                patch.object(endpoint, '_solve_once', side_effect=record_primary), \
                self.assertLogs('BFBArchitect', level='WARNING'):
            sequence, objective = solver.reconstruct_BFB_cbc(
                self.cn, self.lf, self.rf, 1, max_time=30, max_threads=1)
        self.assertEqual(sequence, snapshots[0])
        self.assertAlmostEqual(objective, 3.0)

    def test_time_limited_primary_solution_skips_tiebreak(self):
        original_solve = pulp.LpProblem.solve

        def time_limited(model, command):
            original_solve(model, command)
            return types.SimpleNamespace(has_solution=True,
                                         status=types.SimpleNamespace(name='TimeLimit'))

        with patch.object(pulp.LpProblem, 'solve', new=time_limited), \
                patch.object(endpoint, '_canonical_solution') as canonical, \
                self.assertLogs('BFBArchitect', level='WARNING'):
            sequence, _ = solver.reconstruct_BFB_cbc(
                self.cn, self.lf, self.rf, 1, max_time=30, max_threads=1)
        canonical.assert_not_called()
        self.assertTrue(solver.check_BFB_string(sequence))

    def test_exhausted_budget_keeps_incumbent_without_more_solves(self):
        original_solve = pulp.LpProblem.solve
        snapshots = []

        def solve_once(model, command):
            result = original_solve(model, command)
            snapshots.append(result)
            return result

        with patch.object(pulp.LpProblem, 'solve', new=solve_once), \
                patch.object(solver._time, 'monotonic', side_effect=[0, 31]), \
                self.assertLogs('BFBArchitect', level='WARNING'):
            sequence, objective = solver.reconstruct_BFB_cbc(
                self.cn, self.lf, self.rf, 1, max_time=30, max_threads=1)
        self.assertEqual(len(snapshots), 1)
        self.assertTrue(solver.check_BFB_string(sequence))
        self.assertAlmostEqual(objective, 3.0)

    def test_no_integer_solution_raises_instead_of_returning_a_fractional_string(self):
        result = types.SimpleNamespace(has_solution=False)
        with patch.object(pulp.LpProblem, 'solve', return_value=result):
            with self.assertRaisesRegex(RuntimeError, 'feasible integer BFB solution'):
                solver.reconstruct_BFB_cbc(self.cn, self.lf, self.rf, 1)

    def test_closed_gap_counts_as_proven_optimal(self):
        # The fit is 25, 1 of it constant. CBC's bound leaves the constant out.
        model = types.SimpleNamespace(objective=types.SimpleNamespace(value=lambda: 25.0, constant=1.0))
        for status, bound, proven in (('Optimal', None, True), ('GapLimit', 24.0, True), ('GapLimit', 23.0, False),
                                      ('GapLimit', None, False), ('TimeLimit', 24.0, False)):
            result = types.SimpleNamespace(has_solution=True, status=types.SimpleNamespace(name=status), best_bound=bound)
            with self.subTest(status=status, bound=bound):
                self.assertIs(solver._cbc_is_optimal(model, result), proven)

    def test_tiebreak_runs_when_cbc_stops_within_the_gap_tolerance(self):
        # CBC Devel 2026-03-23 reports "within gap tolerance" here although the gap is closed.
        for problem, expected, best in (
                (([4, 3, 2], [0, 1, 0], [0, 0, 2], -3, 1), [-3, -2, -1, 1, 2, 3, -3, -2, -1, 1], 7.0),
                (([9, 11], [0, 0], [2, 0], 1, 3), [1, 2, -2, -1, 1, -1], 25.0)):
            with self.subTest(problem=problem):
                strings, objective = endpoint.reconstruct_endpoint(*problem, 'cbc', threads=1)
                self.assertEqual(strings, [expected])
                self.assertAlmostEqual(objective, best)

    def test_legacy_time_limit_is_not_treated_as_proven_optimal(self):
        model = types.SimpleNamespace(sol_status=2)
        self.assertTrue(solver._cbc_has_solution(model, 1))
        self.assertFalse(solver._cbc_is_optimal(model, 1))


class CbcProcessFailureTests(unittest.TestCase):
    cn, lf, rf = [2, 3], [0, 0], [0, 1]
    canonical = [1, 2, -2, -1, 1, 2]

    def run_with_failures(self, failing_calls):
        """Solve normally, except that the numbered CBC calls raise as an aborted process does."""
        original_solve = pulp.LpProblem.solve
        self.options = []
        self.primary = []

        def solve(model, command):
            self.options.append(command.options)
            if len(self.options) in failing_calls:
                raise pulp.PulpSolverError('Pulp: Error while trying to execute')
            return original_solve(model, command)

        original_primary_solve = endpoint._solve_once

        def record_primary(*args, **kwargs):
            result = original_primary_solve(*args, **kwargs)
            if not self.primary:
                self.primary = result.candidates[0]
            return result

        with patch.object(pulp.LpProblem, 'solve', new=solve), \
                patch.object(endpoint, '_solve_once', side_effect=record_primary):
            return solver.reconstruct_BFB_cbc(self.cn, self.lf, self.rf, 1, max_time=30, max_threads=1)

    def test_primary_failure_retries_with_another_seed(self):
        with self.assertLogs('BFBArchitect', level='WARNING') as logs:
            sequence, objective = self.run_with_failures({1})
        self.assertEqual(self.options[:2], [['RandomS 42'], ['RandomS 1']])
        self.assertEqual(sequence, self.canonical)
        self.assertAlmostEqual(objective, 3.0)
        self.assertIn('retrying with another random seed', logs.output[0])

    def test_tiebreak_failure_retries_and_stays_canonical(self):
        with self.assertLogs('BFBArchitect', level='WARNING'):
            sequence, objective = self.run_with_failures({2})
        self.assertEqual(self.options[1:3], [['RandomS 42'], ['RandomS 1']])
        self.assertEqual(sequence, self.canonical)
        self.assertAlmostEqual(objective, 3.0)

    def test_repeated_primary_failure_raises_after_three_attempts(self):
        with self.assertLogs('BFBArchitect', level='WARNING'), self.assertRaises(pulp.PulpSolverError):
            self.run_with_failures({1, 2, 3})
        self.assertEqual(self.options, [['RandomS 42'], ['RandomS 1'], ['RandomS 7']])

    def test_repeated_tiebreak_failure_keeps_the_feasible_solution(self):
        with self.assertLogs('BFBArchitect', level='WARNING') as logs:
            sequence, objective = self.run_with_failures({2, 3, 4})
        self.assertEqual(sequence, solver._build_bfb_string(self.primary))
        self.assertAlmostEqual(objective, 3.0)
        self.assertEqual(len(self.options), 4)
        self.assertIn('tie-break failed', logs.output[-1])

    def test_failure_after_the_deadline_does_not_retry(self):
        with patch.object(pulp.LpProblem, 'solve',
                          side_effect=pulp.PulpSolverError('aborted')) as solve, \
                patch.object(solver._time, 'monotonic', return_value=100), \
                self.assertRaises(pulp.PulpSolverError):
            solver._solve_cbc(pulp.LpProblem(), 30, 1, deadline=100)
        self.assertEqual(solve.call_count, 1)


if __name__ == '__main__':
    unittest.main()
