"""Verify the allowed count-source receipt and reject numerical or provenance tampering."""

from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from validate import validate


class NfCoreCounts(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.counts = self.root / "counts.tsv"
        self.samples = self.root / "samples.tsv"
        self.counts.write_bytes(b"gene_id\ta\tb\tc\td\nG1\t3\t4\t5\t6\n")
        self.samples.write_bytes(b"sample_id\tsubject_id\tcondition\na\tS1\tref\nb\tS1\ttrt\nc\tS2\tref\nd\tS2\ttrt\n")
        self.receipt = dict(schema_version=1, kind="nfcore_differentialabundance", adapter_version=1,
                            upstream_pipeline="nf-core/differentialabundance", supported_upstream_version="2.0.0",
                            object_sha256="a"*64, mapping_sha256="b"*64, assay="counts", normalized=False,
                            replaced=False, exported_files_sha256={f.stem: sha256(f.read_bytes()).hexdigest()
                                                                    for f in (self.counts, self.samples)})

    def audit(self, name):
        path = self.root / "receipt.json"
        path.write_text(json.dumps(self.receipt), encoding="utf-8")
        return validate(self.counts, self.samples, "ref", "trt", self.root / name, path)

    def test_bound_export_accepts_complete_pairs(self):
        self.assertEqual(self.audit("valid")["status"], "accepted")

    def test_replaced_and_normalized_assays_rejected(self):
        for name in ("normalized", "replaced"):
            with self.subTest(name=name):
                self.receipt[name] = True
                self.assertIn("SOURCE_RECEIPT_MISMATCH", [r["code"] for r in self.audit(name)["issues"]])
                self.receipt[name] = False

    def test_changed_matrix_or_missing_object_identity(self):
        self.counts.write_bytes(self.counts.read_bytes().replace(b"3\t4", b"4\t3"))
        self.assertEqual(self.audit("changed")["status"], "rejected")
        self.receipt["object_sha256"] = "unverified"
        self.assertEqual(self.audit("object")["status"], "rejected")
