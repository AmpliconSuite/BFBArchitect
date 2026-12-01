import math
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, call, patch

from bfbarchitect import utils


class NormalCoverageTests(unittest.TestCase):
    def test_calibration_excludes_sparse_anchor_and_uses_only_retained_bases(self):
        with tempfile.TemporaryDirectory() as tmp:
            cns = Path(tmp) / 'sample.cns'
            cns.write_text('chromosome\tstart\tend\tlog2\n'
                           'chr1\t0\t6000000\t0\n'
                           f'chr2\t0\t600000\t{math.log2(1.1)}\n'
                           f'chr3\t0\t600000\t{math.log2(0.9)}\n')
            cnr = cns.with_suffix('.cnr')
            cnr.write_text('chromosome\tstart\tend\tlog2\tdepth\tweight\n'
                           'chr1\t0\t100000\t0\t40\t0.9\n'
                           'chr1\t100000\t6000000\t0\t40\t0.2\n'
                           'chr2\t0\t250000\t0.1375\t44\t0.9\n'
                           'chr2\t250000\t540000\t0.1375\t44\t0.9\n'
                           'chr3\t0\t600000\t-0.152\t36\t0.9\n')
            bam = SimpleNamespace(references=('chr1', 'chr2', 'chr3'))
            opened = MagicMock()
            opened.__enter__.return_value = bam

            def aligned_bases(bam, chrom, start, end, quality):
                return {'chr2': 44, 'chr3': 36}[chrom] * (end - start), 1

            with patch.object(utils.pysam, 'AlignmentFile', return_value=opened), \
                    patch.object(utils, '_count_aligned_bases', side_effect=aligned_bases) as counts:
                estimate = utils.get_normal_coverage(cns, 'sample.bam', cnr)
            self.assertAlmostEqual(estimate, 40)
            counts.assert_has_calls([
                call(bam, 'chr2', 0, 540000, 0),
                call(bam, 'chr3', 0, 600000, 0),
            ], any_order=True)
            self.assertEqual(counts.call_count, 2)

    def test_cns_only_keeps_legacy_anchor_selection_at_cutoff(self):
        with tempfile.TemporaryDirectory() as tmp:
            cns = Path(tmp) / 'sample.cns'
            cns.write_text('chromosome\tstart\tend\tlog2\n'
                           'chr1\t0\t1000000\t-0.1\n'
                           'chr2\t0\t4999999\t0\n'
                           'chr3\t0\t4999999\t0.1\n'
                           'chr4\t0\t1000000\t0.2\n')
            with patch.object(utils, 'get_coverage_and_rc', return_value=(35, 1)) as count:
                self.assertEqual(utils.get_normal_coverage(cns, 'sample.bam'), 35)
            self.assertEqual([q.args[1][0] for q in count.call_args_list],
                             ['chr2', 'chr3', 'chr1', 'chr4'])

    def test_missing_or_unusable_bins_use_cns_and_bam(self):
        with tempfile.TemporaryDirectory() as tmp:
            cns = Path(tmp) / 'sample.cns'
            cns.write_text('chromosome\tstart\tend\tlog2\nchr1\t0\t1499999\t0\n')
            cnr = cns.with_suffix('.cnr')
            cnr.write_text('chromosome\tstart\tend\tlog2\tdepth\tweight\n'
                           'chr1\t0\t5000\t0\t41\t0.95\n')
            opened = MagicMock()
            opened.__enter__.return_value.references = ('chr1',)
            with patch.object(utils.pysam, 'AlignmentFile', return_value=opened), \
                    patch.object(utils, 'get_coverage_and_rc', return_value=(35, 1)):
                self.assertEqual(utils.get_normal_coverage(cns, 'sample.bam'), 35)
                with self.assertLogs('BFBArchitect', level='WARNING') as messages:
                    self.assertEqual(utils.get_normal_coverage(cns, 'sample.bam', cnr), 35)
            self.assertIn('Insufficient usable autosomal baseline bins', messages.output[0])
