from base64 import b64decode
from html.parser import HTMLParser
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from test_validate import COUNTS, ROOT, SAMPLES
from report import read_rows, write_report
from validate import validate


class ReportDownloads(HTMLParser):
    def __init__(self):
        super().__init__()
        self.files = {}

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if tag == "a" and "download" in values:
            prefix, encoded = values["href"].split(",", 1)
            if prefix != "data:application/json;base64":
                raise AssertionError("receipt download must be a standalone JSON file")
            self.files[values["download"]] = b64decode(encoded, validate=True)


class ReportTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.root = Path(self.scratch.name)
        self.counts = self.root / "counts.tsv"
        self.samples = self.root / "samples.tsv"
        self.counts.write_text(COUNTS, encoding="utf-8")
        self.samples.write_text(SAMPLES, encoding="utf-8")

    def invoke(self, output, *options):
        return subprocess.run(
            [sys.executable, str(ROOT / "scripts/run_local.py"), "--counts", str(self.counts),
             "--samples", str(self.samples), "--reference", "control", "--target", "treated",
             "--outdir", str(output), *options],
            capture_output=True, check=False, text=True, encoding="utf-8", timeout=12,
        )

    def test_validation_only_has_a_receipt_and_escapes_user_identifiers(self):
        injected = '<script>alert("escaped")</script>'
        self.samples.write_text(SAMPLES.replace("\tA\t", f"\t{injected}\t"), encoding="utf-8")
        output = self.root / "run"
        result = self.invoke(output, "--validate-only")
        self.assertEqual(result.returncode, 0, result.stderr)
        html = (output / "report/report.html").read_text(encoding="utf-8")
        receipt = json.loads((output / "report/run_manifest.json").read_text(encoding="utf-8"))
        self.assertNotIn("<script>", html)
        self.assertIn("&lt;script&gt;", html)
        self.assertNotIn('id="fit"', html)
        self.assertFalse((output / "fit").is_dir())
        self.assertEqual(receipt["status"], "validated_only")
        self.assertIsNone(receipt["execution"]["fit_exit"])
        self.assertEqual(receipt["results"], {})

    def test_result_table_preserves_literal_quotes_in_identifiers(self):
        results = self.root / "result.tsv"
        results.write_text('gene_id\tvalue\n"quoted"\t1\nquoted\t2\n', encoding="utf-8")
        self.assertEqual([row["gene_id"] for row in read_rows(results)], ['"quoted"', "quoted"])

    def test_report_downloads_match_the_exact_saved_receipts(self):
        good = self.root / "accepted"
        bad = self.root / "rejected"
        validate(self.counts, self.samples, "control", "treated", good)
        self.samples.write_text(SAMPLES.replace("a1\t", "mismatch\t"), encoding="utf-8")
        validate(self.counts, self.samples, "control", "treated", bad)
        output = self.root / "report"
        write_report(good / "design_audit.json", output, comparison_audit=bad / "design_audit.json")
        downloads = ReportDownloads()
        downloads.feed((output / "report.html").read_text(encoding="utf-8"))
        self.assertEqual(downloads.files, {
            "run_manifest.json": (output / "run_manifest.json").read_bytes(),
            "design_audit.json": (good / "design_audit.json").read_bytes(),
            "rejected_design_audit.json": (bad / "design_audit.json").read_bytes(),
        })

    def test_invalid_design_writes_a_report_without_starting_a_fit(self):
        self.samples.write_text(SAMPLES.replace("b1\t", "missing-in-counts\t"), encoding="utf-8")
        output = self.root / "rejected"
        result = self.invoke(output, "--rscript", str(self.root / "no-rscript"))
        self.assertEqual(result.returncode, 2, result.stderr)
        receipt = json.loads((output / "report/run_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "design_rejected")
        self.assertIsNone(receipt["scientific_fingerprint_sha256"])
        self.assertFalse((output / "fit.log").exists())
        html = (output / "report/report.html").read_text(encoding="utf-8")
        self.assertIn("SAMPLE_SET_MISMATCH", html)
        self.assertIn("Only in counts", html)

    def test_unavailable_r_is_reported_as_an_execution_failure(self):
        output = self.root / "no-r"
        result = self.invoke(output, "--rscript", str(self.root / "no-rscript"))
        self.assertEqual(result.returncode, 3, result.stderr)
        receipt = json.loads((output / "report/run_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "fit_failed")
        self.assertEqual(receipt["execution"]["fit_exit"], 127)
        self.assertNotIn('id="fit"', (output / "report/report.html").read_text(encoding="utf-8"))

    def test_report_checks_that_the_fit_and_audit_use_the_same_bytes(self):
        design = self.root / "design"
        validate(self.counts, self.samples, "control", "treated", design)
        fit = self.root / "fit"
        fit.mkdir()
        (fit / "fit_summary.json").write_text(json.dumps({
            "status": "fitted", "contrast": ["condition", "treated", "control"],
            "feature_counts": {"raw": 2}, "canonical_md5": {"counts": "0" * 32, "samples": "0" * 32},
        }), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "different canonical counts"):
            write_report(design / "design_audit.json", self.root / "report", fit_dir=fit)
        self.assertFalse((self.root / "report").exists())

    def test_report_checks_that_the_canonical_export_is_unchanged(self):
        design = self.root / "design"
        validate(self.counts, self.samples, "control", "treated", design)
        with (design / "samples.tsv").open("a", encoding="utf-8") as stream:
            stream.write("a2\tA\ttreated\n")
        with self.assertRaisesRegex(ValueError, "canonical samples changed"):
            write_report(design / "design_audit.json", self.root / "report")

    def test_report_checks_sha256_in_a_current_fit(self):
        design = self.root / "design"
        audit = validate(self.counts, self.samples, "control", "treated", design)
        fit = self.root / "fit"
        fit.mkdir()
        (fit / "fit_summary.json").write_text(json.dumps({
            "status": "fitted", "contrast": ["condition", "treated", "control"],
            "feature_counts": {"raw": 2},
            "canonical_sha256": {"counts": audit["canonical_inputs"]["counts"]["sha256"],
                                 "samples": "0" * 64},
        }), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "different canonical samples"):
            write_report(design / "design_audit.json", self.root / "report", fit_dir=fit)


if __name__ == "__main__":
    unittest.main()
