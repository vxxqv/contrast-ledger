"""Known-answer checks for diagnostics and paired deletion summaries."""

from pathlib import Path
import math
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from analysis_tools import disagreement, filter_sweep, hist_p, midranks, pearson, score_truth
from annotate_genes import mapping
from pair_influence import summarize


class DiagnosticTests(unittest.TestCase):
    def test_midrank_ties_and_anticorrelation(self):
        self.assertEqual(midranks([5, 3, 3, 2]), [4, 2.5, 2.5, 1])
        self.assertAlmostEqual(pearson([1, 2, 3], [6, 4, 2]), -1)
        self.assertIsNone(pearson([1, 1], [4, 7]))

    def test_histogram_boundaries_and_missing_fields(self):
        self.assertEqual(hist_p([0., .25, .99, 1., None], 4),
                         {"bins": [1, 1, 0, 2], "observed": 4, "missing": 1})
        with self.assertRaises(ValueError):
            hist_p([1.01])

    def test_count_thresholds_on_the_boundary(self):
        result = filter_sweep([[10, 9], [10, 10], [0, 0]], [10], [1, 2])
        self.assertEqual([r["retained"] for r in result], [2, 1])

    def test_shared_calls_and_opposite_signs_with_missing_values(self):
        result = disagreement([2, 1, -2, 0], [1, -1, -3, None],
                              [.02, .04, None, .9], [.01, .5, .2, .8])
        self.assertEqual((result["paired_effects"], result["opposed_nonzero"]), (3, 1))
        self.assertEqual((result["called_both"], result["left_only"], result["neither"]), (1, 1, 1))
        self.assertEqual(result["comparable_adjusted_p"], 3)
        self.assertEqual(result["jaccard_called"], .5)

    def test_influential_subject_and_missing_refit(self):
        a, b = summarize({"signal": 1., "absent": 2.}, {"A": {"signal": -.3}, "B": {"signal": 1.1}, "C": {}})
        self.assertEqual(a["most_influential_pair"], "A")
        self.assertEqual((a["opposite_sign"], a["available"], a["missing"]), (True, 2, 1))
        self.assertAlmostEqual(a["max_abs_change"], 1.3)
        self.assertIsNone(b["opposite_sign"])
        self.assertIsNone(b["min_log2fc"])

    def test_seeded_truth_retains_false_calls(self):
        r = score_truth(["up", "down", "stable", "low"], [1, 1, 1, None], [.05,.8,.02,None])
        self.assertEqual((r["signed_correct"],r["true_discoveries"],r["false_discoveries"],r["missing_adjusted_p"]),
                         (1,1,1,1))
        self.assertEqual(r["realized_false_discovery_fraction"], .5)

    def test_ambiguous_or_withdrawn_symbols_are_not_joined(self):
        header = "ensembl_gene_id\tstatus\tsymbol\thgnc_id\tname\n"
        rows = "E1\tApproved\tA\tH1\ta\nE1\tApproved\tB\tH2\tb\nE2\tWithdrawn\tC\tH3\tc\nE3\tApproved\tD\tH4\td\n"
        self.assertEqual(mapping((header+rows).encode()), {"E3": ("D","H4","d")})
