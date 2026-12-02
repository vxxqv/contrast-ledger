"""Check the shipped documents against their recorded executions without R or internet."""

from hashlib import sha256
import json
from pathlib import Path
import unittest

from test_reports import ReportDownloads
from test_validate import ROOT
from report import VERSION, WORKFLOW_FILES, hash_value


# Exported from the original annotated tag, independently of the HTML and its embedded receipt.
ORIGINAL_SOURCE_RECORD_SHA256 = "018c8e71918e10791a13327b3c92b8d40eed54ef4feacd1e819881f004973855"


class PackagedExamples(unittest.TestCase):
    def test_downloads_and_source_files_remain_traceable(self):
        source_record = (ROOT / "release/v0.1.0-example-sources.json").read_bytes()
        self.assertEqual(sha256(source_record).hexdigest(), ORIGINAL_SOURCE_RECORD_SHA256)
        original = json.loads(source_record)
        for case in ("fixture", "missing-pair", "airway", "parathyroid"):
            with self.subTest(case=case):
                directory = ROOT / "examples" / case
                receipt = (directory / "run_manifest.json").read_bytes()
                manifest = json.loads(receipt)
                downloads = ReportDownloads()
                downloads.feed((directory / "report.html").read_text(encoding="utf-8"))
                self.assertEqual(downloads.files["run_manifest.json"], receipt)
                version = manifest["software"]["version"]
                if f"v{version}" == original["source_tag"]:
                    receipt_path = f"examples/{case}/run_manifest.json"
                    self.assertEqual(sha256(receipt).hexdigest(), original["run_manifests"][receipt_path])
                    source_hashes = original["workflow_files"]
                else:
                    self.assertEqual(version, VERSION)
                    source_hashes = {path: sha256((ROOT / path).read_bytes()).hexdigest()
                                     for path in WORKFLOW_FILES}
                expected = {Path(path).name: digest for path, digest in source_hashes.items()}
                self.assertEqual(manifest["execution"]["workflow_files"], expected)
                self.assertEqual(manifest["execution"]["workflow_source_sha256"], hash_value(expected))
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
