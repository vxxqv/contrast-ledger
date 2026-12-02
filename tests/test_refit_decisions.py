import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from refit_decisions import call


class SignedOmissions(unittest.TestCase):
    def test_explicit_fate_of_each_row(self):
        for row, expected in [
            (None, "F"),
            ({"padj": "NA", "log2FoldChange": 1}, "M"),
            ({"padj": "0.05001", "log2FoldChange": "-7"}, "N"),
            ({"padj": ".05", "log2FoldChange": "1"}, "U"),
            ({"padj": "0", "log2FoldChange": "-2"}, "D"),
            ({"padj": "0", "log2FoldChange": "0"}, "Z"),
        ]:
            self.assertEqual(call(row), expected)

    def test_invalid_probability_or_fit(self):
        for q, fc in [(-1, 1), (1.01, 0), (0.5, float("inf"))]:
            with self.assertRaises(ValueError):
                call({"padj": q, "log2FoldChange": fc})
