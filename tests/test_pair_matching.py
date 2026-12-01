from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from pair_matching import assignments


class PairingRanks(unittest.TestCase):
    def test_registered_matching_can_win(self):
        result = assignments([[0.8, 0, 0], [0, 0.8, 0], [0, 0, 0.8]])
        self.assertEqual((result["possible"], result["rank_first"], result["rank_last"]), (6, 1, 1))
        self.assertEqual(result["best_assignment"], [0, 1, 2])

    def test_alternative_matching_and_ties(self):
        result = assignments([[0.2, 0.9], [0.8, 0.1]])
        self.assertEqual(result["rank_first"], 2)
        self.assertAlmostEqual(result["best_score"], 0.85)
        self.assertEqual(result["best_assignment"], [1, 0])
        result = assignments([[0.2, 0.2], [0.2, 0.2]])
        self.assertEqual((result["rank_first"], result["rank_last"], result["best_ties"]), (1, 2, 2))

    def test_missing_or_unbounded_scores(self):
        for matrix in (
            [[1.0]],
            [[1.0, 1.0], [0.0]],
            [[1.0, None], [0.2, 1.0]],
            [[1.0, float("inf")], [0.2, 1.0]],
        ):
            with self.subTest(matrix=matrix), self.assertRaises(ValueError):
                assignments(matrix)
