"""Known results for the independent fit comparison and supplied biological evidence."""

from pathlib import Path
import json
import sys
import unittest
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from export_culture_workbench import compare_fit


class CulturePanel(unittest.TestCase):
    def setUp(self):
        self.row = {k: "1" for k in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")}

    def test_exact_comparison_and_missingness(self):
        row = {**self.row, "padj": "NA"}
        data = {"a": row}
        self.assertEqual(
            compare_fit(data, data), {"numeric_fields": 5, "maximum_absolute_difference": 0, "genes": 1}
        )
        with self.assertRaises(ValueError):
            compare_fit(data, {"a": self.row})
        with self.assertRaises(ValueError):
            compare_fit(data, {"b": row})
        with self.assertRaises(ValueError):
            compare_fit(data, {"a": {**row, "baseMean": "2"}})

    def test_registered_patient_cells_and_measured_fits(self):
        with ZipFile(ROOT / "web/downloads/culture-comparisons.zip") as z:
            panel = json.loads(z.read("panel_manifest.json"))
            counts = json.loads(z.read("independent_counts.json"))
            numerical = json.loads(z.read("fit_comparison.json"))
            self.assertEqual(panel["biological_samples"], 23)
            self.assertEqual(panel["sequencing_runs"], 27)
            self.assertEqual(counts["total_count_values"], 2780492)
            self.assertEqual(numerical["genes"], 16815)
            for id, c in panel["contrasts"].items():
                expected = 3 if c["time"] == "24h" and c["reference"] == "Control" else 4
                self.assertEqual(len(c["patients"]), expected)
                self.assertEqual(len(c["sample_ids"]), 2 * expected)
                self.assertEqual(c["excluded_incomplete"], ["4"] if expected == 3 else [])
                self.assertEqual(counts["contrasts"][id]["count_values"], 63193 * expected * 2)
