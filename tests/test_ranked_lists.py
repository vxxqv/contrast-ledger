"""Check signed ranking, ties, exact source scores, missingness and the three distributed cases."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from export_ranked_lists import ranked


class RankedLists(unittest.TestCase):
    def test_signed_ties_and_missing(self):
        result, summary = ranked(b"gene_id\tstat\nZ\t2.0\nA\t2\nD\t-3\nB\tNA\n")
        self.assertEqual(result, b"A\t2\nZ\t2.0\nD\t-3\n")
        self.assertEqual(
            (summary["tie_groups"], summary["features_in_ties"], summary["missing_statistics"]),
            (1, 2, 1),
        )

    def test_invalid_statistic_or_id_fails(self):
        for rows in ("X\tinf\n", "x\t1\nx\t2\n", "two ids\t2\n", "x\tNA\n"):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                ranked(("gene_id\tstat\n" + rows).encode())

    def test_downloads_match_native_fit_tables(self):
        with ZipFile(ROOT / "web/downloads/ranked-enrichment-inputs.zip") as ranks:
            records = json.loads(ranks.read("manifest.json"))
            for case, receipt in records.items():
                with ZipFile(ROOT / "web/downloads" / (case + "-tables.zip")) as z:
                    raw = z.read("de_results.tsv")
                output, summary = ranked(raw)
                self.assertEqual(output, ranks.read(case + ".rnk"))
                self.assertEqual(receipt["fit_table_sha256"], sha256(raw).hexdigest())
                self.assertEqual(receipt["finite_scores"], summary["finite_scores"])
