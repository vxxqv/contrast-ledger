"""Check the shipped documents against their recorded executions without R or internet."""

from hashlib import sha256
import json
from pathlib import Path
import unittest

from test_reports import ReportDownloads
from test_validate import ROOT
from report import WORKFLOW_FILES


class PackagedExamples(unittest.TestCase):
    def test_downloads_and_source_files_remain_traceable(self):
        for case in ("fixture", "missing-pair", "airway", "parathyroid"):
            with self.subTest(case=case):
                directory = ROOT / "examples" / case
                receipt = (directory / "run_manifest.json").read_bytes()
                manifest = json.loads(receipt)
                downloads = ReportDownloads()
                downloads.feed((directory / "report.html").read_text(encoding="utf-8"))
                self.assertEqual(downloads.files["run_manifest.json"], receipt)
                for path in WORKFLOW_FILES:
                    current = sha256((ROOT / path).read_bytes()).hexdigest()
                    self.assertEqual(manifest["execution"]["workflow_files"][Path(path).name], current)
                audit = downloads.files["design_audit.json"]
                self.assertEqual(sha256(audit).hexdigest(), manifest["design_audit"]["sha256"])
                if case == "missing-pair":
                    self.assertEqual(manifest["status"], "design_rejected")
                    self.assertIsNone(manifest["execution"]["fit_exit"])
                    self.assertEqual(manifest["results"], {})
                    self.assertIn("INCOMPLETE_PAIR", [i["code"] for i in json.loads(audit)["issues"]])
                else:
                    self.assertEqual(manifest["status"], "fitted")
                    self.assertEqual(manifest["execution"]["fit_exit"], 0)
                    self.assertIn("de_results.tsv", manifest["results"])
                if case == "fixture":
                    self.assertEqual(sha256(downloads.files["rejected_design_audit.json"]).hexdigest(),
                                     manifest["rejected_example_audit"]["sha256"])
                if case == "airway":
                    self.assertEqual(manifest["data_kind"], "airway")
                    self.assertEqual(manifest["source_receipt"]["assay"]["features"], 63677)
                if case == "parathyroid":
                    self.assertEqual(manifest["data_kind"], "parathyroid")
                    self.assertEqual(manifest["source_receipt"]["assay"]["features"], 63193)


if __name__ == "__main__":
    unittest.main()
