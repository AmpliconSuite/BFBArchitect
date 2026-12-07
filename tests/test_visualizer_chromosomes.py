import itertools
import io
import logging
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import matplotlib.pyplot as plt

import bfbarchitect.BFBArchitect as bfb
import bfbarchitect.BFBVisualizer as viz
from bfbarchitect import batch_run


class VisualizerChromosomeTests(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tmpdir.name)
        self.fonts = plt.rc_context({'font.family': 'DejaVu Sans'})
        self.fonts.__enter__()

    @staticmethod
    def close_plot_log():
        logger = logging.getLogger('BFBVisualizer')
        for handler in logger.handlers[:]:
            logger.removeHandler(handler)
            handler.close()

    def tearDown(self):
        self.close_plot_log()
        plt.close('all')
        self.fonts.__exit__(None, None, None)
        self.tmpdir.cleanup()

    def fixtures(self, graph_chrom, cnr_chrom=None, segments=1, gene_chrom=None):
        self.close_plot_log()
        start, end = 1000000, 1000000 + segments * 100000
        graph = self.root / 'sample_graph.txt'
        lines = [f'sequence\t{graph_chrom}:{start + i * 100000}-\t'
                 f'{graph_chrom}:{start + (i + 1) * 100000}+\t4\t20\t100000\t10'
                 for i in range(segments)]
        lines.append(f'discordant\t{graph_chrom}:{end - 10}+->{graph_chrom}:{end}+\t2\t10')
        graph.write_text('\n'.join(lines) + '\n')
        cycles = self.root / 'sample_cycles.txt'
        sequence = '1+,1-' if segments == 1 else '1+,2+,2-,1-'
        cycles.write_text(f'Path=1;Copy_count=1;Segments={sequence};'
                          'Path_constraints_satisfied=;Score=0;Multiplicity=1\n')
        cnr = None
        if cnr_chrom is not None:
            cnr = self.root / 'sample.cnr'
            cnr.write_text('chromosome\tstart\tend\tlog2\n'
                           f'{cnr_chrom}\t{start}\t{end}\t1\n')
        gene = None
        if gene_chrom is not None:
            gene = self.root / 'sample.gtf'
            gene.write_text(f'{gene_chrom}\tsource\tgene\t1020000\t1080000\t.\t+\t.\t'
                            'gene_id "g1"; gene_name "GENE1";\n')
        return graph, cycles, cnr, gene, start, end

    def test_foldbacks_match_both_prefix_styles(self):
        for graph_chrom, requested in itertools.product(('7', 'chr7'), repeat=2):
            with self.subTest(graph=graph_chrom, requested=requested):
                graph, _, _, _, start, end = self.fixtures(graph_chrom)
                coordinates = viz.parse_segment_coordinates(graph, 1)
                foldbacks = viz.parse_foldback_coordinate(graph, coordinates, requested, start, end)
                self.assertEqual(len(foldbacks), 1)
                self.assertEqual(foldbacks[0]['segment_name'], 'A')
                self.assertEqual(foldbacks[0]['chrom'], graph_chrom)
                self.assertEqual(coordinates['A']['chrom'], graph_chrom)

    def test_cnr_numeric_chromosomes_match_aliases_and_exclude_other_chromosomes(self):
        for cnr_chrom, requested in itertools.product(('7', 'chr7'), repeat=2):
            with self.subTest(cnr=cnr_chrom, requested=requested):
                _, _, cnr, _, start, end = self.fixtures('7', cnr_chrom)
                with cnr.open('a') as handle:
                    handle.write(f'17\t{start}\t{end}\t3\n')
                x, ranges, y = viz.extract_fcna(cnr, requested, start, end)
                self.assertEqual(x, [(start + end) // 2])
                self.assertEqual(ranges, [(start, end)])
                self.assertEqual(y, [3.0])

    def test_render_single_and_multiple_segments_with_and_without_cnr(self):
        pairs = [('7', 'chr7'), ('chr7', '7'), ('7', '7'), ('chr7', 'chr7'),
                 ('scaffold_chr7', 'scaffold_chr7')]
        for segments, (graph_chrom, annotation_chrom), with_cnr in itertools.product(
                (1, 2), pairs, (False, True)):
            with self.subTest(segments=segments, graph=graph_chrom,
                              annotation=annotation_chrom, cnr=with_cnr):
                graph, cycles, cnr, gene, start, end = self.fixtures(
                    graph_chrom, annotation_chrom if with_cnr else None,
                    segments, annotation_chrom)
                output = str(self.root / 'plot')
                with patch.object(viz, 'plot_foldbacks', wraps=viz.plot_foldbacks) as foldbacks, \
                        patch.object(viz, 'plot_structure', wraps=viz.plot_structure) as structure, \
                        patch.object(viz, 'plot_genes', wraps=viz.plot_genes) as genes:
                    viz.visualize_BFB(cycles, graph, cnr, output, gene_annotation=gene)
                self.assertTrue((self.root / 'plot.png').is_file())
                self.assertEqual(len(foldbacks.call_args.args[1]), 1)
                self.assertEqual(foldbacks.call_args.args[3], end - start)
                self.assertEqual(structure.call_args.args[4], end - start)
                ax = genes.call_args.args[0]
                self.assertIn('GENE1', [text.get_text() for text in ax.texts])
                title_chrom = ax.get_title().split()[1][:-1]
                self.assertEqual(title_chrom, graph_chrom)
                if not with_cnr:
                    self.assertNotIn('--cnr None', (self.root / 'plot_visualization.log').read_text())

    def test_cnr_without_overlapping_bins_uses_graph_copy_numbers(self):
        _, _, cnr, _, _, _ = self.fixtures('chr7', 'chr17')
        output = self.root / 'sample'
        with patch.object(viz, 'plot_foldbacks', wraps=viz.plot_foldbacks) as foldbacks:
            bfb._plot_reconstruction(str(output), cnr_file=cnr, gene=None, multiple=False,
                                     centromere_dict=None)
        self.assertTrue(output.with_suffix('.png').is_file())
        self.assertEqual(foldbacks.call_args.args[2], 4.0)
        self.assertIn('Using graph segment copy numbers.',
                      (self.root / 'sample_visualization.log').read_text())

    def test_custom_centromere_is_used_with_either_prefix_style(self):
        for graph_chrom, bed_chrom in [('7', 'chr7'), ('chr7', '7')]:
            with self.subTest(graph=graph_chrom, bed=bed_chrom):
                graph, cycles, _, _, _, _ = self.fixtures(graph_chrom)
                bed = self.root / 'centromere.bed'
                bed.write_text(f'{bed_chrom}\t500000\t500100\n')
                with patch.object(viz.plt, 'title', wraps=viz.plt.title) as title:
                    viz.visualize_BFB(cycles, graph, None, str(self.root / 'plot'), centromere=bed)
                self.assertEqual(title.call_args.args[0], f'plot {graph_chrom}q')

    def test_reconstruction_commands_render_default_png_with_expected_copy_number_track(self):
        graph, cycles, companion, _, start, end = self.fixtures('7', '7')
        cns = self.root / 'sample.cns'
        cns.touch()
        unpaired = self.root / 'unpaired.cns'
        unpaired.touch()
        explicit = self.root / 'explicit.cnr'
        explicit.write_text(companion.read_text())

        def write_outputs(*args, output_prefix=None, **kwargs):
            prefix = output_prefix if output_prefix is not None else args[3]
            Path(f'{prefix}_graph.txt').write_text(graph.read_text())
            Path(f'{prefix}_cycles.txt').write_text(cycles.read_text())

        cases = [
            ('companion', bfb, cns, [], companion),
            ('explicit', bfb, cns, ['--cnr', str(explicit)], explicit),
            ('fallback', bfb, unpaired, [], None),
            ('skip', bfb, cns, ['--no-plot'], None),
            ('skip-explicit', bfb, cns, ['--no-plot', '--cnr', str(explicit)], explicit),
            ('batch-companion', batch_run, cns, [], companion),
            ('batch', batch_run, cns, ['--cnr', str(explicit)], explicit),
        ]
        for name, module, cns_file, flags, expected_cnr in cases:
            with self.subTest(name=name):
                prefix = self.root / name
                argv = [name, '--bam', 'unused.bam', '--cns', str(cns_file),
                        '--output_prefix', str(prefix), *flags]
                foldback = SimpleNamespace(chrom1='7', bp1=start, bp2=end)
                if module is batch_run:
                    argv += ['--directory', 'unused']
                    prefix = Path(f'{prefix}_amplicon1')
                else:
                    argv += ['--region', f'7:{start}-{end}']
                self.close_plot_log()
                with patch('sys.argv', argv), \
                        patch.object(module, 'reconstruct_bfb_from_bam', side_effect=write_outputs) as reconstruct, \
                        patch.object(batch_run, 'find_foldbacks', return_value=[foldback]), \
                        redirect_stdout(io.StringIO()):
                    module.main()
                self.assertEqual(reconstruct.call_args.kwargs['cnr_fn'],
                                 str(explicit) if '--cnr' in flags else None)
                png = Path(f'{prefix}.png')
                if '--no-plot' in flags:
                    self.assertFalse(png.exists())
                    continue
                with png.open('rb') as handle:
                    self.assertEqual(handle.read(8), b'\x89PNG\r\n\x1a\n')
                log = Path(f'{prefix}_visualization.log').read_text()
                if expected_cnr is not None:
                    self.assertIn(f'--cnr {expected_cnr}', log)
                else:
                    self.assertNotIn('--cnr', log)

    def test_png_numbering_depends_on_the_number_of_candidates(self):
        graph, cycles, _, _, _, _ = self.fixtures('7')
        first_path = cycles.read_text()
        for count in (1, 3):
            with self.subTest(count=count):
                cycles.write_text(''.join(first_path.replace('Path=1;', f'Path={i};', 1)
                                          for i in range(1, count + 1)))
                prefix = self.root / f'candidates-{count}'
                self.close_plot_log()
                viz.visualize_BFB(cycles, graph, None, str(prefix), multiple=True)
                expected = ([f'{prefix.name}.png'] if count == 1 else
                            [f'{prefix.name}_{i}.png' for i in range(1, count + 1)])
                self.assertEqual(sorted(f.name for f in self.root.glob(f'{prefix.name}*.png')),
                                 expected)

    def test_empty_cnr_match_reports_the_chromosome(self):
        graph, cycles, cnr, _, _, _ = self.fixtures('7', '8')
        with self.assertRaisesRegex(ValueError, "No copy-number bins for chromosome '7'"):
            viz.visualize_BFB(cycles, graph, cnr, str(self.root / 'plot'))


if __name__ == '__main__':
    unittest.main()
