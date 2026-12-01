from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_runs import compare  # noqa: E402


DE_HEADER = "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\n"


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def case(self, name, *, gene="g1", lfc="+1.25", adj="0.05", raw_size="40000000",
             reference="control", target="treated", fingerprint="one"):
        root = self.root / name
        fit = root / "fit"
        fit.mkdir(parents=True)
        report = root / "report"
        report.mkdir()
        data = {
            "de_results.tsv": DE_HEADER + f"{gene}\t30\t{lfc}\t0.4\t2\t0.04\t{adj}\n",
            "pca_scores.tsv": "sample_id\tsubject_id\tcondition\tPC1\tPC2\ns1\tA\tcontrol\t0.1\t-0.2\n",
            "sample_qc.tsv": "sample_id\tsubject_id\tcondition\traw_library_size\tretained_library_size\tsize_factor\n"
                             f"s1\tA\tcontrol\t{raw_size}\t15000\t1.0\n",
        }
        result_hashes = {}
        for filename, value in data.items():
            (fit / filename).write_bytes(value.encode())
            result_hashes[filename] = {"sha256": sha256(value.encode()).hexdigest()}
        receipt = {
            "schema_version": 1, "status": "fitted", "results": result_hashes,
            "scientific_definition": {"canonical_sha256": {}, "contrast": {"reference": reference, "target": target},
                                      "model": {}, "settings": {}},
            "scientific_fingerprint_sha256": fingerprint, "raw_inputs": {}, "execution": {"runner": "native"},
        }
        (report / "run_manifest.json").write_text(json.dumps(receipt), encoding="utf-8")
        return root

    def test_nearby_effects_and_equivalent_integer_formats_are_comparable(self):
        a = self.case("a")
        b = self.case("b", lfc="1.250000001", raw_size="4e7")
        result = compare(a, b)
        self.assertEqual(result["status"], "equivalent")
        self.assertEqual(result["tables"]["sample_qc.tsv"]["differing_fields"], 0)

    def test_one_count_difference_and_na_disagreement_are_reported(self):
        a = self.case("a")
        b = self.case("b", adj="NA", raw_size="40000001")
        result = compare(a, b)
        self.assertEqual(result["status"], "different")
        self.assertEqual(result["tables"]["sample_qc.tsv"]["first_differing_fields"], [["s1", "raw_library_size"]])
        self.assertEqual(result["tables"]["de_results.tsv"]["first_differing_fields"], [["g1", "padj"]])

    def test_opposite_contrast_is_blocked_before_comparing_effects(self):
        a = self.case("a")
        b = self.case("b", lfc="-1.25", reference="treated", target="control")
        with self.assertRaisesRegex(ValueError, "definition differs in contrast"):
            compare(a, b)

    def test_literal_leading_quotes_are_part_of_the_gene_key(self):
        with self.assertRaisesRegex(ValueError, "row identities differ"):
            compare(self.case("plain"), self.case("quoted", gene='"g1"'))

    def test_corrupted_result_cannot_be_compared(self):
        a = self.case("a")
        b = self.case("b")
        (b / "fit/de_results.tsv").write_text(DE_HEADER, encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "result digest mismatch"):
            compare(a, b)


if __name__ == "__main__":
    unittest.main()
