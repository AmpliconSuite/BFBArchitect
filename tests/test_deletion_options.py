import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import bfbarchitect.BFBArchitect as bfb
import bfbarchitect.batch_run as batch
import bfbarchitect.graph_input as graph
from bfbarchitect.datatypes import SV


class DeletionOptionTests(unittest.TestCase):
    options = (([], False), (['--deletion'], True))

    def test_graph_cli_forwards_default_and_explicit_options(self):
        for flags, enabled in self.options:
            with self.subTest(flags=flags), \
                    patch('sys.argv', ['BFBArchitect.py', '--graph', 'unused_graph.txt',
                                       '--output_prefix', 'unused', '--no-plot', *flags]), \
                    patch.object(bfb, 'run_bfb_from_graph') as run:
                bfb.main()
                self.assertIs(run.call_args.kwargs['deletion'], enabled)

    def test_graph_cli_forwards_the_time_limit(self):
        for flags, expected in (([], 900), (['--max-time', '7200'], 7200), (['--max-time', '0'], None)):
            with self.subTest(flags=flags), \
                    patch('sys.argv', ['BFBArchitect.py', '--graph', 'unused_graph.txt',
                                       '--output_prefix', 'unused', '--no-plot', *flags]), \
                    patch.object(bfb, 'run_bfb_from_graph') as run:
                bfb.main()
                self.assertEqual(run.call_args.kwargs['max_time'], expected)

    def test_batch_forwards_default_and_explicit_options(self):
        foldback = SV('chr1', 1000, '-', 'chr1', 1010, '-')
        for flags, enabled in self.options:
            with self.subTest(flags=flags), \
                    patch('sys.argv', ['BFBArchitect-batch', '--directory', 'unused',
                                       '--bam', 'unused.bam', '--cns', 'unused.cns',
                                       '--output_prefix', 'unused', '--no-plot', *flags]), \
                    patch.object(batch, '_resolve_cnr_file', return_value=None), \
                    patch.object(batch, 'find_foldbacks', return_value=[foldback]), \
                    patch.object(batch, 'reconstruct_bfb_from_bam') as run:
                batch.main()
                self.assertIs(run.call_args.kwargs['deletion'], enabled)

    def test_batch_forwards_the_fit_and_time_limits(self):
        foldback = SV('chr1', 1000, '-', 'chr1', 1010, '-')
        for flags, limit, max_time in (
                ([], bfb._DEFAULT_LP_BOUND, 900), (['--min-lp-bound', '30', '--max-time', '60'], 30, 60),
                (['--min-lp-bound', '0', '--max-time', '0'], None, None)):
            with self.subTest(flags=flags), \
                    patch('sys.argv', ['BFBArchitect-batch', '--directory', 'unused',
                                       '--bam', 'unused.bam', '--cns', 'unused.cns',
                                       '--output_prefix', 'unused', '--no-plot', *flags]), \
                    patch.object(batch, '_resolve_cnr_file', return_value=None), \
                    patch.object(batch, 'find_foldbacks', return_value=[foldback]), \
                    patch.object(batch, 'reconstruct_bfb_from_bam') as run:
                batch.main()
                self.assertEqual(run.call_args.kwargs['min_lp_bound'], limit)
                self.assertEqual(run.call_args.kwargs['max_time'], max_time)

    def test_graph_entry_points_apply_correction_only_when_enabled(self):
        with tempfile.TemporaryDirectory() as directory:
            filename = Path(directory) / 'test_graph.txt'
            filename.write_text(
                'sequence\tchr1:1-\tchr1:100000+\t6\t30\t100000\t20\n'
                'sequence\tchr1:100001-\tchr1:200000+\t2\t10\t100000\t20\n'
                'sequence\tchr1:200001-\tchr1:300000+\t6\t30\t100000\t20\n'
                'sequence\tchr1:300001-\tchr1:400000+\t1\t5\t100000\t20\n'
                'discordant\tchr1:100000+->chr1:200001-\t4\t20\n'
                'discordant\tchr1:299990+->chr1:300000+\t2\t20\n'
            )
            region = ('chr1', 1, 300000)
            entry_points = (
                (graph.find_bfb_candidate_regions, (filename,)),
                (graph.subsect_graph_for_region, (filename, [region])),
                (graph.whole_graph_as_region, (filename,)),
            )
            original = graph.apply_deletion_cn_correction
            for function, args in entry_points:
                for kwargs in ({}, {'deletion': False}, {'deletion': True}):
                    with self.subTest(function=function.__name__, kwargs=kwargs), \
                            patch.object(graph, 'apply_deletion_cn_correction',
                                         wraps=original) as correction:
                        function(*args, **kwargs)
                        self.assertEqual(correction.called, kwargs.get('deletion', False))
                        if correction.called:
                            corrected, adjustments = original(*correction.call_args.args)
                            self.assertTrue(adjustments)
                            self.assertEqual(corrected['chr1'][1][2], 6)
