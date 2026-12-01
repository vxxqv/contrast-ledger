"""The interchange format accepts the recorded comparison and rejects incompatible shapes."""

from copy import deepcopy
import json
from pathlib import Path
import unittest

try:
    from jsonschema import Draft202012Validator
except ImportError:
    Draft202012Validator = None


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(Draft202012Validator, "Install jsonschema==4.26.0 to validate the interchange schemas.")
class ComparisonContract(unittest.TestCase):
    def test_observed_public_comparison_and_negative_examples(self):
        spec = json.loads((ROOT / "schemas/run-comparison.schema.json").read_bytes())
        Draft202012Validator.check_schema(spec)
        validator = Draft202012Validator(spec)
        good = json.loads((ROOT / "release/airway-r-patch-comparison.json").read_bytes())
        validator.validate(good)
        self.assertFalse(validator.is_valid(dict(good, status="unknown")))
        bad = deepcopy(good)
        bad["tables"]["de_results.tsv"]["differing_fields"] = -1
        self.assertFalse(validator.is_valid(bad))
