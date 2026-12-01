from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from paired_statistics import paired_values, partition, relationship, sign_distribution


class PairedStatistics(unittest.TestCase):
    def test_exact_signs_four_equal_effects(self):
        result = sign_distribution([2., 2., 2., 2.])
        self.assertEqual(result["assignments"], 16)
        self.assertEqual(result["as_extreme"], 2)
        self.assertEqual(result["exact_two_sided_p"], 1/8)
        self.assertEqual(result["means"].count(0.), 6)
        self.assertEqual(sign_distribution([0.,0.,0.])["exact_two_sided_p"], 1.)
        with self.assertRaises(ValueError):
            sign_distribution([1.] * 13)

    def test_exact_partition_and_constants(self):
        rows = [("a", 1., 3.), ("b", 4., 6.)]
        self.assertEqual(partition(rows), {"total_ss": 13., "subject_ss": 9., "condition_ss": 4., "residual_ss": 0.})
        noisy = partition([("a",1.,5.), ("b", 4., 6.)])
        self.assertAlmostEqual(noisy["total_ss"], sum(noisy[k] for k in ("subject_ss","condition_ss","residual_ss")))
        self.assertEqual(partition([("a",1.,1.),("b",1.,1.)])["total_ss"],0.)

    def test_subject_order_and_undefined_correlations(self):
        def row(s,c):
            return {"subject_id":s, "condition":c, "size_factor":1.}
        samples = [row("b","T"),row("a","R"),row("b","R"),row("a","T")]
        rows = paired_values([7,1,3,3],samples,{"reference":"R","target":"T"})
        self.assertEqual(rows,[("a",1.,2.),("b",2.,3.)])
        self.assertIsNone(relationship(rows,rows)["target minus reference"]["pearson"])
        self.assertAlmostEqual(relationship(rows,rows)["pooled samples"]["pearson"],1.)
        with self.assertRaises(ValueError):
            paired_values([7,1,3],samples,{"reference":"R","target":"T"})
        with self.assertRaises(ValueError):
            relationship(rows,rows[::-1])
