import csv
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from make_fixture import DEFAULT_SEED, make_fixture  # noqa: E402
from validate import MAX_COUNT, validate  # noqa: E402


COUNTS = "gene_id\ta0\ta1\tb0\tb1\ng2\t31\t21\t17\t18\ng1\t11\t22\t12\t24\n"
SAMPLES = "sample_id\tsubject_id\tcondition\na0\tA\tcontrol\na1\tA\ttreated\nb0\tB\tcontrol\nb1\tB\ttreated\n"


class DesignTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.root = Path(self.scratch.name)
        self.run_index = 0

    def design(self, counts=COUNTS, samples=SAMPLES, reference="control", target="treated"):
        self.run_index += 1
        counts_path = self.root / "input-counts.tsv"
        samples_path = self.root / "input-samples.tsv"
        counts_path.write_text(counts, encoding="utf-8", newline="")
        samples_path.write_text(samples, encoding="utf-8", newline="")
        out = self.root / f"audit-{self.run_index}"
        audit = validate(counts_path, samples_path, reference, target, out)
        self.assertEqual(json.loads((out / "design_audit.json").read_text(encoding="utf-8")), audit)
        return audit, out

    def assert_rejected(self, code, counts=COUNTS, samples=SAMPLES, **contrast):
        audit, out = self.design(counts, samples, **contrast)
        self.assertEqual(audit["status"], "rejected")
        self.assertIn(code, {issue["code"] for issue in audit["issues"]})
        self.assertIsNone(audit["canonical_inputs"])
        self.assertEqual([path.name for path in out.iterdir()], ["design_audit.json"])
        return audit

    def test_valid_design_records_all_columns_and_pairs(self):
        audit, out = self.design()
        self.assertEqual(audit["status"], "accepted")
        self.assertEqual(audit["contrast"], {"reference": "control", "target": "treated",
                                             "design": "~ subject_id + condition"})
        self.assertEqual(audit["dimensions"]["complete_pairs"], 2)
        self.assertEqual(audit["sample_alignment"]["canonical_order"], ["a0", "a1", "b0", "b1"])
        self.assertEqual(out.joinpath("counts.tsv").read_bytes(),
                         b"gene_id\ta0\ta1\tb0\tb1\ng1\t11\t22\t12\t24\ng2\t31\t21\t17\t18\n")

    def test_shuffling_both_tables_preserves_canonical_bytes(self):
        original, _ = self.design()
        rows = list(csv.reader(io.StringIO(COUNTS), delimiter="\t"))
        raw = "".join("\t".join(row[i] for i in (0, 4, 2, 3, 1)) + "\r\n"
                      for row in (rows[0], *reversed(rows[1:])))
        lines = SAMPLES.splitlines()
        shuffled, _ = self.design("\ufeff" + raw, "\n".join((lines[0], *reversed(lines[1:]))) + "\n")
        self.assertEqual(shuffled["status"], "accepted")
        self.assertTrue(shuffled["sample_alignment"]["reordered_counts"])
        self.assertTrue(shuffled["sample_alignment"]["reordered_sheet"])
        self.assertNotEqual(shuffled["inputs"]["counts"]["sha256"], original["inputs"]["counts"]["sha256"])
        self.assertEqual(shuffled["canonical_inputs"], original["canonical_inputs"])

    def test_missing_pair_is_visible_when_count_and_sheet_ids_match(self):
        counts = "gene_id\ta0\ta1\tb0\ng1\t11\t22\t12\n"
        samples = "\n".join(SAMPLES.splitlines()[:-1]) + "\n"
        audit = self.assert_rejected("INCOMPLETE_PAIR", counts, samples)
        self.assertEqual(audit["sample_alignment"]["counts_only"], [])
        self.assertEqual(audit["sample_alignment"]["sheet_only"], [])
        broken = audit["pair_grid"][-1]
        self.assertEqual(broken["target_sample_ids"], [])
        self.assertEqual(broken["status"], "incomplete")
        self.assertEqual(broken["subject_id"], "B")

    def test_id_mismatches_keep_both_missing_sets(self):
        audit = self.assert_rejected("SAMPLE_SET_MISMATCH", samples=SAMPLES.replace("b1\tB", "unknown\tB"))
        self.assertEqual(audit["sample_alignment"]["counts_only"], ["b1"])
        self.assertEqual(audit["sample_alignment"]["sheet_only"], ["unknown"])

    def test_duplicate_identifiers_and_pair_cells(self):
        variants = [
            ("DUPLICATE_SAMPLE_ID", COUNTS, SAMPLES + "b1\tB\ttreated\n"),
            ("DUPLICATE_GENE_ID", COUNTS + "g1\t1\t1\t1\t1\n", SAMPLES),
            ("DUPLICATE_COUNT_HEADER", COUNTS.replace("\tb1\n", "\tb0\n", 1), SAMPLES),
            ("PAIR_CARDINALITY", COUNTS, SAMPLES.replace("b1\tB\ttreated", "b1\tB\tcontrol")),
        ]
        for code, counts, samples in variants:
            with self.subTest(code=code):
                self.assert_rejected(code, counts, samples)

    def test_count_token_failures_are_specific(self):
        for token, code in [
            ("-1", "NEGATIVE_COUNT"), ("1.5", "NON_INTEGER_COUNT"), ("1.0", "NON_INTEGER_COUNT"),
            ("NaN", "NON_INTEGER_COUNT"), ("1e3", "NON_INTEGER_COUNT"), ("٣", "NON_INTEGER_COUNT"),
            (str(MAX_COUNT + 1), "COUNT_OUT_OF_RANGE"), ("9" * 5000, "COUNT_OUT_OF_RANGE"),
        ]:
            with self.subTest(token=token[:15]):
                audit = self.assert_rejected(code, counts=COUNTS.replace("\t31\t", f"\t{token}\t"))
                issue = next(item for item in audit["issues"] if item["code"] == code)
                self.assertEqual((issue["line"], issue["gene_id"], issue["sample_id"]), (2, "g2", "a0"))

    def test_integer_limit_and_leading_zeros_are_canonical(self):
        audit, out = self.design(COUNTS.replace("\t31\t", f"\t000{MAX_COUNT}\t"))
        self.assertEqual(audit["status"], "accepted")
        self.assertIn(f"g2\t{MAX_COUNT}\t", (out / "counts.tsv").read_text(encoding="utf-8"))

    def test_exact_headers_row_width_and_blank_ids(self):
        cases = [
            ("COUNT_HEADER", COUNTS.replace("gene_id", "gene", 1), SAMPLES),
            ("SAMPLE_HEADER", COUNTS, SAMPLES.replace("subject_id", "subject", 1)),
            ("COUNT_ROW_WIDTH", COUNTS.replace("17\t18", "17"), SAMPLES),
            ("SAMPLE_ROW_WIDTH", COUNTS, SAMPLES.replace("a0\tA\tcontrol", "a0\tA")),
            ("EMPTY_OR_INVALID_ID", COUNTS.replace("g1\t", " g1\t"), SAMPLES),
            ("EMPTY_OR_INVALID_ID", COUNTS, SAMPLES.replace("a0\tA", "a0\t")),
        ]
        for code, counts, samples in cases:
            with self.subTest(code=code):
                self.assert_rejected(code, counts, samples)

    def test_bad_labels_and_zero_library_fail(self):
        self.assert_rejected("INVALID_CONTRAST", target="control")
        self.assert_rejected("INVALID_CONTRAST", target="two words")
        self.assert_rejected("UNEXPECTED_CONDITION", samples=SAMPLES.replace("b1\tB\ttreated", "b1\tB\tother"))
        self.assert_rejected("ZERO_LIBRARY", counts=COUNTS.replace("31\t", "0\t").replace("11\t", "0\t"))

    def test_one_pair_cannot_support_a_dispersion_fit(self):
        self.assert_rejected("INSUFFICIENT_PAIRS", "gene_id\ta0\ta1\ng1\t4\t8\n",
                             "sample_id\tsubject_id\tcondition\na0\tA\tcontrol\na1\tA\ttreated\n")

    def test_source_receipt_rejects_a_byte_change_in_the_supplied_table(self):
        fixture = self.root / "fixture"
        make_fixture(fixture, DEFAULT_SEED)
        original_counts = fixture / "counts.tsv"
        meta = fixture / "samples.tsv"
        source = fixture / "source_receipt.json"
        accepted = validate(original_counts, meta, "control", "treated", self.root / "good", source)
        self.assertEqual(accepted["source"]["kind"], "fixture")
        changed = self.root / "changed.tsv"
        changed.write_bytes(b"\xef\xbb\xbf" + original_counts.read_bytes())
        bad = validate(changed, meta, "control", "treated", self.root / "bad", source)
        self.assertEqual(bad["status"], "rejected")
        self.assertIn("SOURCE_RECEIPT_MISMATCH", [issue["code"] for issue in bad["issues"]])

    def test_output_directory_reuse_is_refused(self):
        _, out = self.design()
        before = (out / "counts.tsv").read_bytes()
        with self.assertRaises(FileExistsError):
            validate(self.root / "input-counts.tsv", self.root / "input-samples.tsv", "control", "treated", out)
        self.assertEqual((out / "counts.tsv").read_bytes(), before)

    def test_airway_label_requires_the_original_export_even_if_a_receipt_matches_other_tables(self):
        from hashlib import md5

        _, canonical = self.design()
        lock_path = ROOT / "data/airway/source.json"
        receipt = json.loads(lock_path.read_text(encoding="utf-8"))
        receipt["exported_files_md5"] = {
            name: md5((canonical / f"{name}.tsv").read_bytes(), usedforsecurity=False).hexdigest()
            for name in ("counts", "samples")
        }
        source = self.root / "source.json"
        source.write_text(json.dumps(receipt), encoding="utf-8")
        audit = validate(canonical / "counts.tsv", canonical / "samples.tsv", "control", "treated",
                         self.root / "second", source)
        self.assertEqual(audit["status"], "rejected")
        self.assertTrue(any("locked original airway" in issue["message"] for issue in audit["issues"]))


if __name__ == "__main__":
    unittest.main()
