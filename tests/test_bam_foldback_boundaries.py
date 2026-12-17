import logging
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import bfbarchitect.BFBArchitect as bfb
from bfbarchitect.datatypes import SV


class BamFoldbackBoundaryTests(unittest.TestCase):
    def run_preprocessing(self, svs, **kwargs):
        segments=[('chr1',1000,1999),('chr1',2000,2999)]
        with tempfile.TemporaryDirectory() as directory:
            prefix=str(Path(directory)/'test')
            with patch.object(bfb,'create_logger',return_value=logging.getLogger('BFBArchitect')), \
                    patch.object(bfb,'call_SVs',return_value=svs), \
                    patch.object(bfb,'segment_region',return_value=(segments,[])), \
                    patch.object(bfb,'get_coverage_and_rc',return_value=(20,10)), \
                    patch.object(bfb,'_solve_bfb_ilp',return_value=([],0)) as solve:
                bfb.reconstruct_bfb_from_bam('unused.bam','unused.cns','chr1:100-3999',prefix,
                                             coverage=10,no_expansion=True,solver='cbc',centromere_dict={'chr1':0}, **kwargs)
            return solve

    def test_trimmed_flank_foldbacks_do_not_crash_or_change_retained_counts(self):
        retained_left=SV('chr1',1000,'-','chr1',1000,'-')
        retained_right=SV('chr1',2999,'+','chr1',2999,'+')
        excluded_left=SV('chr1',500,'-','chr1',500,'-')
        excluded_right=SV('chr1',3500,'+','chr1',3500,'+')
        with self.assertLogs('BFBArchitect',level='WARNING') as logs:
            solve=self.run_preprocessing({retained_left:5,retained_right:10,excluded_left:20,excluded_right:20})
        self.assertEqual(solve.call_args.args[1],[1.0,0.0])
        self.assertEqual(solve.call_args.args[2],[0.0,2.0])
        self.assertEqual(sum('outside retained BFB segments' in line for line in logs.output),2)

    def test_no_foldback_boundary_exits_before_segmentation(self):
        for sv in (
            SV('chr2', 200, '-', 'chr2', 250, '-'),
            SV('chr1', 1003999, '+', 'chr1', 1004000, '+'),
        ):
            with self.subTest(sv=sv), self.assertLogs('BFBArchitect', level='INFO') as logs:
                with self.assertRaises(SystemExit) as exit_result:
                    self.run_preprocessing({sv: 5})
            self.assertEqual(exit_result.exception.code, 0)
            self.assertTrue(any('No foldback inversion found in this region' in line for line in logs.output))

    def test_missing_internal_left_boundary_still_raises(self):
        with self.assertRaisesRegex(ValueError,'inside a retained BFB segment'):
            self.run_preprocessing({SV('chr1',1500,'-','chr1',1500,'-'):5})

    def test_missing_internal_right_boundary_still_raises(self):
        with self.assertRaisesRegex(ValueError,'inside a retained BFB segment'):
            self.run_preprocessing({SV('chr1',2500,'+','chr1',2500,'+'):5})

    def test_read_path_mode_keeps_its_default_fit_limit_without_usable_reads(self):
        svs = {SV('chr1', 1000, '-', 'chr1', 1000, '-'): 5}
        for kwargs, expected in (({}, bfb._DEFAULT_LP_BOUND), ({'use_read_paths': True}, 25),
                                 ({'use_read_paths': True, 'min_lp_bound': None}, None)):
            with self.subTest(**kwargs), patch.object(bfb, 'read_paths_from_bam', return_value=[]):
                self.assertEqual(self.run_preprocessing(svs, **kwargs).call_args.kwargs['min_lp_bound'], expected)

    def test_deletion_correction_requires_opt_in_and_preserves_foldbacks(self):
        svs = {
            SV('chr1', 1000, '-', 'chr1', 1000, '-'): 5,
            SV('chr1', 1100, '+', 'chr1', 1900, '-'): 10,
        }
        default = self.run_preprocessing(svs)
        disabled = self.run_preprocessing(svs, deletion=False)
        enabled = self.run_preprocessing(svs, deletion=True)
        self.assertEqual(default.call_args.args[0], [3, 3])
        self.assertEqual(disabled.call_args.args, default.call_args.args)
        self.assertEqual(enabled.call_args.args[0], [5, 3])
        self.assertEqual(enabled.call_args.args[1:3], default.call_args.args[1:3])
