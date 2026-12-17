import logging
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import bfbarchitect.BFBArchitect as bfb


class SolverSelectionTests(unittest.TestCase):
    @staticmethod
    def _fake_gurobi_module(expected_license=None, home_default=False):
        module = types.ModuleType("gurobipy")

        class Env:
            def __init__(self, empty=False):
                self.empty = empty

            def setParam(self, name, value):
                pass

            def start(self):
                if expected_license is not None:
                    if os.environ.get("GRB_LICENSE_FILE") != expected_license:
                        raise RuntimeError("No Gurobi license found")
                elif home_default:
                    if not Path(os.path.expanduser("~/gurobi.lic")).is_file():
                        raise RuntimeError("No Gurobi license found")

            def dispose(self):
                pass

        module.Env = Env
        return module

    def test_gurobi_selected_through_grb_license_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            license_file = Path(tmpdir) / "mounted" / "gurobi.lic"
            license_file.parent.mkdir()
            license_file.touch()
            fake_gurobi = self._fake_gurobi_module(str(license_file))

            with patch.dict(os.environ, {
                    "HOME": str(Path(tmpdir) / "root"),
                    "GRB_LICENSE_FILE": str(license_file),
            }, clear=True), patch.dict(sys.modules, {"gurobipy": fake_gurobi}):
                self.assertEqual(bfb.detect_solver(), "gurobi")

    def test_mosek_selected_through_directory_in_license_variable(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            license_dir = Path(tmpdir) / "mounted-mosek"
            license_dir.mkdir()
            (license_dir / "mosek.lic").touch()
            fake_mosek = types.ModuleType("mosek")

            with patch.dict(os.environ, {
                    "HOME": str(Path(tmpdir) / "root"),
                    "MOSEKLM_LICENSE_FILE": str(license_dir),
            }, clear=True), patch.dict(sys.modules, {"mosek": fake_mosek}), \
                    patch.object(bfb, "_gurobi_availability_error",
                                 return_value="gurobipy is not installed"):
                self.assertEqual(bfb.detect_solver(), "mosek")

    def test_mosek_license_variable_accepts_documented_formats(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            license_file = Path(tmpdir) / "mosek.lic"
            license_file.touch()
            values = (
                str(license_file),
                "@licenses.example.org",
                "27007@licenses.example.org",
                f"{Path(tmpdir) / 'missing.lic'}{os.pathsep}{license_file}",
                "START_LICENSE\nFEATURE PTS redacted\nEND_LICENSE",
            )
            for value in values:
                with self.subTest(value=value.splitlines()[0]), \
                        patch.dict(os.environ, {"MOSEKLM_LICENSE_FILE": value}, clear=True):
                    self.assertTrue(bfb._mosek_license_configured())

    def test_home_license_locations_remain_supported(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            home = Path(tmpdir)
            (home / "gurobi.lic").touch()
            (home / "mosek").mkdir()
            (home / "mosek" / "mosek.lic").touch()
            fake_gurobi = self._fake_gurobi_module(home_default=True)
            fake_mosek = types.ModuleType("mosek")

            with patch.dict(os.environ, {"HOME": str(home)}, clear=True), \
                    patch.dict(sys.modules, {
                        "gurobipy": fake_gurobi,
                        "mosek": fake_mosek,
                    }):
                self.assertIsNone(bfb._gurobi_availability_error())
                self.assertTrue(bfb._mosek_available())

    def test_detect_solver_validates_gurobi_before_selecting_it(self):
        with patch.object(bfb, "_gurobi_availability_error", return_value=None), \
             patch.object(bfb, "_mosek_available", return_value=False):
            self.assertEqual(bfb.detect_solver(), "gurobi")

    def test_detect_solver_falls_back_when_gurobi_license_checkout_fails(self):
        with patch.object(bfb, "_gurobi_availability_error",
                          return_value="Could not resolve host: token.gurobi.com"), \
             patch.object(bfb, "_mosek_available", return_value=False):
            self.assertEqual(bfb.detect_solver(), "cbc")

    def test_missing_solver_packages_select_cbc(self):
        with patch.dict(os.environ, {"HOME": "/nonexistent"}, clear=True), \
                patch.dict(sys.modules, {"gurobipy": None, "mosek": None}):
            self.assertEqual(bfb.detect_solver(), "cbc")

    def test_installed_packages_without_licenses_select_cbc(self):
        fake_gurobi = self._fake_gurobi_module(expected_license="unconfigured")
        fake_mosek = types.ModuleType("mosek")
        with tempfile.TemporaryDirectory() as tmpdir, \
                patch.dict(os.environ, {"HOME": tmpdir}, clear=True), \
                patch.dict(sys.modules, {
                    "gurobipy": fake_gurobi,
                    "mosek": fake_mosek,
                }):
            self.assertEqual(bfb.detect_solver(), "cbc")

    def test_multiple_with_non_gurobi_warns_and_runs_single_solution(self):
        with patch.object(bfb, "reconstruct_endpoint", return_value=([[1]], 0.0)) as endpoint:
            with self.assertLogs("BFBArchitect", level=logging.WARNING) as logs:
                strings, obj_val = bfb._solve_bfb_ilp(
                    [1], [0], [0], 1,
                    solver="cbc", multiple=True, auto_solver=False)

        self.assertEqual(strings, [[1]])
        self.assertEqual(obj_val, 0.0)
        endpoint.assert_called_once()
        self.assertEqual(endpoint.call_args.kwargs["pool_solutions"], 1)
        self.assertIn("--multiple requires Gurobi", logs.output[0])

    def test_multiplicity_is_independent_of_solver(self):
        segments = [('chr1', 1, 100, 31), ('chr1', 101, 200, 9)]
        for backend in ('gurobi', 'cbc', 'mosek'):
            with self.subTest(solver=backend), patch.object(bfb, '_solve_bfb_ilp', return_value=([], 0)):
                _, _, multiplicity = bfb.reconstruct_bfb(
                    segments, [30, 8], [0, 0], [0, 0], 0, solver=backend, silent=True)
                self.assertEqual(multiplicity, 3)

    def test_multiplicity_uses_the_rounded_timestep_limit(self):
        for cn, foldbacks, expected in (
            (12, 0, 1),
            (13, 0, 2),
            (25, 0, 2),
            (26, 0, 3),
            (1, 11, 1),
            (1, 12, 2),
            (1, 23, 2),
            (1, 24, 3),
            (59, 63, 6),
        ):
            with self.subTest(cn=cn, foldbacks=foldbacks):
                self.assertEqual(bfb._choose_multiplicity([cn], [foldbacks], [0]), expected)

    def test_default_uses_endpoint_with_full_counts(self):
        with patch.object(bfb, "reconstruct_endpoint", return_value=([[1]], 0.0)) as endpoint:
            self.assertEqual(bfb._solve_bfb_ilp([5], [0], [2], 1, "cbc", False,
                                               multiplicity=3), ([[1]], 0.0))
        endpoint.assert_called_once_with(
            [5], [0], [2], 1, 3, "cbc", threads=8, log_file=None, verbose=False,
            read_paths=None, pool_solutions=1, min_lp_bound=None, score_fn=None, max_time=900)

    def test_time_limit_reaches_every_solver(self):
        for backend in ("gurobi", "mosek", "cbc"):
            for max_time in (7200, None):
                with self.subTest(solver=backend, max_time=max_time), \
                        patch.object(bfb, "reconstruct_endpoint", return_value=([[1]], 0.0)) as endpoint:
                    bfb.reconstruct_bfb([("chr1", 1, 100, 3)], [2], [0], [0], 0, solver=backend,
                                        silent=True, max_time=max_time)
                    self.assertEqual(endpoint.call_args.kwargs["max_time"], max_time)

    def test_fallback_solver_gets_only_the_remaining_time(self):
        failure = RuntimeError("Gurobi license unavailable")
        for elapsed, expected in ((8, [10, 2]), (11, [10])):
            with self.subTest(elapsed=elapsed), \
                    patch.object(bfb.time, "monotonic", side_effect=[100, 100 + elapsed]), \
                    patch.object(bfb, "_detect_non_gurobi_solver", return_value="cbc"), \
                    patch.object(bfb, "reconstruct_endpoint", side_effect=[failure, ([[1]], 0.0)]) as endpoint:
                if len(expected) == 1:
                    with self.assertRaises(RuntimeError):
                        bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True, warn=False, max_time=10)
                else:
                    bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True, warn=False, max_time=10)
                self.assertEqual([call.kwargs["max_time"] for call in endpoint.call_args_list], expected)

    def test_explicit_gurobi_cutoff_uses_endpoint_with_full_counts(self):
        with patch.object(bfb, "reconstruct_endpoint", return_value=([], None)) as endpoint:
            result = bfb._solve_bfb_ilp([6], [0], [3], 1, "gurobi", False,
                                        min_lp_bound=25, multiplicity=3)
        self.assertEqual(result, ([], None))
        self.assertEqual(endpoint.call_args.args, ([6], [0], [3], 1, 3, "gurobi"))
        self.assertEqual(endpoint.call_args.kwargs["min_lp_bound"], 25)

    def test_gurobi_cutoff_falls_back_to_endpoint_on_cbc(self):
        with patch.object(bfb, "reconstruct_endpoint",
                          side_effect=[RuntimeError("WLS network is unreachable"), ([[1]], 0.0)]) as endpoint, \
             patch.object(bfb, "_detect_non_gurobi_solver", return_value="cbc"):
            result = bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False,
                                        min_lp_bound=25, auto_solver=True, warn=False)
        self.assertEqual(result, ([[1]], 0.0))
        self.assertEqual([call.args[5] for call in endpoint.call_args_list], ["gurobi", "cbc"])

    def test_auto_selected_gurobi_retries_cbc_on_token_failure(self):
        with patch.object(bfb, "reconstruct_endpoint",
                          side_effect=[RuntimeError("Could not resolve host: token.gurobi.com"), ([[1]], 0.0)]) as endpoint, \
             patch.object(bfb, "_detect_non_gurobi_solver", return_value="cbc"):
            with self.assertLogs("BFBArchitect", level=logging.WARNING) as logs:
                result = bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True)

        self.assertEqual(result, ([[1]], 0.0))
        self.assertEqual([call.args[5] for call in endpoint.call_args_list], ["gurobi", "cbc"])
        self.assertIn("retrying with CBC solver", logs.output[0])

    def test_auto_selected_gurobi_retries_mosek(self):
        with patch.object(bfb, "reconstruct_endpoint",
                          side_effect=[RuntimeError("WLS network is unreachable"), ([[1]], 0.0)]) as endpoint, \
             patch.object(bfb, "_detect_non_gurobi_solver", return_value="mosek"):
            with self.assertLogs("BFBArchitect", level=logging.WARNING) as logs:
                result = bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True)

        self.assertEqual(result, ([[1]], 0.0))
        self.assertEqual([call.args[5] for call in endpoint.call_args_list], ["gurobi", "mosek"])
        self.assertIn("retrying with MOSEK solver", logs.output[0])

    def test_auto_selection_retries_cbc_when_mosek_license_fails(self):
        failures = [RuntimeError("WLS network is unreachable"),
                    RuntimeError("MOSEK license server is not responding"), ([[1]], 0.0)]
        with patch.object(bfb, "reconstruct_endpoint", side_effect=failures) as endpoint, \
             patch.object(bfb, "_detect_non_gurobi_solver", return_value="mosek"):
            with self.assertLogs("BFBArchitect", level=logging.WARNING) as logs:
                result = bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True)

        self.assertEqual(result, ([[1]], 0.0))
        self.assertEqual([call.args[5] for call in endpoint.call_args_list], ["gurobi", "mosek", "cbc"])
        self.assertEqual(len(logs.output), 2)
        self.assertIn("retrying with MOSEK solver", logs.output[0])
        self.assertIn("retrying with CBC solver", logs.output[1])

    def test_gurobi_network_error_code_triggers_automatic_fallback(self):
        error = RuntimeError("remote service unavailable")
        error.errno = 10022
        with patch.object(bfb, "reconstruct_endpoint", side_effect=[error, ([[1]], 0.0)]) as endpoint, \
             patch.object(bfb, "_detect_non_gurobi_solver", return_value="cbc"):
            bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True, warn=False)
        self.assertEqual([call.args[5] for call in endpoint.call_args_list], ["gurobi", "cbc"])

    def test_non_availability_solver_error_is_not_retried(self):
        with patch.object(bfb, "reconstruct_endpoint",
                          side_effect=RuntimeError("invalid model construction")) as endpoint:
            with self.assertRaisesRegex(RuntimeError, "invalid model construction"):
                bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=True)
        endpoint.assert_called_once()

    def test_inline_license_contents_are_redacted_from_fallback_log(self):
        license_text = "START_LICENSE\nFEATURE PTS highly-secret\nEND_LICENSE"
        with patch.dict(os.environ, {"MOSEKLM_LICENSE_FILE": license_text}, clear=True), \
             patch.object(bfb, "reconstruct_endpoint",
                          side_effect=[RuntimeError(f"Rejected {license_text}"), ([[1]], 0.0)]):
            with self.assertLogs("BFBArchitect", level=logging.WARNING) as logs:
                bfb._solve_bfb_ilp([1], [0], [0], 1, "mosek", False, auto_solver=True)

        combined_logs = "\n".join(logs.output)
        self.assertNotIn("highly-secret", combined_logs)
        self.assertIn("details redacted", combined_logs)

    def test_explicit_gurobi_does_not_fallback_on_token_failure(self):
        with patch.object(bfb, "reconstruct_endpoint",
                          side_effect=RuntimeError("Could not resolve host: token.gurobi.com")) as endpoint:
            with self.assertRaisesRegex(RuntimeError, "token.gurobi.com"):
                bfb._solve_bfb_ilp([1], [0], [0], 1, "gurobi", False, auto_solver=False)
        endpoint.assert_called_once()

    def test_explicit_mosek_does_not_fallback_on_license_failure(self):
        with patch.object(bfb, "reconstruct_endpoint",
                          side_effect=RuntimeError("MOSEK license server is not responding")) as endpoint:
            with self.assertRaisesRegex(RuntimeError, "license server"):
                bfb._solve_bfb_ilp([1], [0], [0], 1, "mosek", False, auto_solver=False)
        endpoint.assert_called_once()


if __name__ == "__main__":
    unittest.main()
