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
