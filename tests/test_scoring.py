import logging
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from bfbarchitect import BFBArchitect as bfb
from bfbarchitect.read_paths import reverse_path


class BFBScoringTests(unittest.TestCase):
    def setUp(self):
        self.logger = logging.getLogger(__name__)
        self.segments = [('chr1', 1, 100, 2), ('chr1', 101, 200, 4)]

    def test_multiplicity_matches_expanded_sequence(self):
        units = ([1, 2, -2], [-2, -1, 1], [1, 2, -2, 2], [-2, -1, 1, -1])
        for unit in units:
            for multiplicity in range(1, 6):
                with self.subTest(unit=unit, multiplicity=multiplicity):
                    reverse = list(reverse_path(unit))
                    expanded = (unit + reverse) * (multiplicity // 2) + unit * (multiplicity % 2)
                    C, L, R = [4, 7], [1, 1], [2, 3]
                    expected, = bfb.compute_bfb_scores(C, L, R, [expanded], 1,
                                                       self.logger, silent=True)
                    score, = bfb.compute_bfb_scores(C, L, R, [unit], multiplicity,
                                                    self.logger, silent=True)
                    self.assertAlmostEqual(score, expected)

    def test_unsupported_join_contributes_to_score(self):
        score, = bfb.compute_bfb_scores([3, 6], [0, 1], [0, 3], [[1, 2, -2]], 3,
                                        self.logger, silent=True)
        # The join at segment 1 contributes 0.5 to each foldback score term.
        self.assertAlmostEqual(score, 1.0)

    def test_reconstruction_returns_only_scored_candidates(self):
        valid = [[1, 2, -2], [1, 2, -2, 2]]
        candidates = [[1, 2, 1], valid[0], [], valid[1]]
        with patch.object(bfb, '_solve_bfb_ilp', return_value=(candidates, 0)):
            with self.assertLogs('BFBArchitect', level='WARNING'):
                sequences, scores, multiplicity = bfb.reconstruct_bfb(
                    self.segments, [1, 3], [0, 1], [0, 1], 0, solver='cbc', silent=True)
        self.assertEqual(sequences, valid)
        self.assertEqual(multiplicity, 1)
        self.assertEqual(len(scores), 2)
        self.assertGreater(scores[0], scores[1])
        self.assertAlmostEqual(scores[1], 0)

    def test_cycles_writer_pairs_scores_with_valid_candidates(self):
        candidates = [[1, 2, 1], [1, 2, -2], [], [1, 2, -2, 2]]
        for scores in ([1.25, 0.5], [None, 1.25, None, 0.5]):
            with self.subTest(scores=scores), TemporaryDirectory() as directory:
                path = Path(directory) / 'cycles.txt'
                bfb.write_bfb_cycles(path, self.segments, candidates, scores, 1)
                rows = [line for line in path.read_text().splitlines()
                        if line.startswith('Path=')]
                self.assertEqual(len(rows), 2)
                self.assertTrue(rows[0].startswith('Path=2;'))
                self.assertIn(';Score=1.25;', rows[0])
                self.assertTrue(rows[1].startswith('Path=4;'))
                self.assertIn(';Score=0.5;', rows[1])
