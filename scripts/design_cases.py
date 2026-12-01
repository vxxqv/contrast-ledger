"""Generate twelve inspectable paired designs and require the registered diagnoses."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from design_summary import summarize
from make_fixture import DEFAULT_SEED, make_fixture
from validate import validate, write_json, write_tsv


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


CASES = [
    ("complete", "Complete pairs", None), ("missing", "Missing treatment", "INCOMPLETE_PAIR"),
    ("mismatch", "Unmatched sample ID", "SAMPLE_SET_MISMATCH"), ("reordered", "Shuffled sample order", None),
    ("duplicate-sample", "Duplicate sample", "DUPLICATE_SAMPLE_ID"),
    ("duplicate-gene", "Repeated feature ID", "DUPLICATE_GENE_ID"),
    ("duplicate-cell", "Two controls for one subject", "PAIR_CARDINALITY"),
    ("unknown", "Unexpected condition", "UNEXPECTED_CONDITION"), ("empty", "Empty library", "ZERO_LIBRARY"),
    ("fractional", "Fractional counts", "NON_INTEGER_COUNT"), ("negative", "Negative count", "NEGATIVE_COUNT"),
    ("single", "One independent subject", "INSUFFICIENT_PAIRS"),
]


def materialize(case, count_file, sample_file):
    c, s = read_table(count_file), read_table(sample_file)
    if case == "missing":
        c, s = [row[:-1] for row in c], s[:-1]
    elif case == "mismatch":
        s[-1][0] = "unmatched-treated"
    elif case == "reordered":
        s = [s[0], *reversed(s[1:])]
        c = [[row[0], *reversed(row[1:])] for row in c]
    elif case == "duplicate-sample":
        s.append(s[-1][:])
    elif case == "duplicate-gene":
        c.append(c[1][:])
    elif case == "duplicate-cell":
        s[-1][2] = "control"
    elif case == "unknown":
        s[-1][2] = "other"
    elif case == "empty":
        for row in c[1:]:
            row[-1] = "0"
    elif case == "fractional":
        c[1][1] = "0.25"
    elif case == "negative":
        c[1][1] = "-1"
    elif case == "single":
        c, s = [row[:3] for row in c], s[:3]
    return c, s


def build(out):
    out.mkdir(parents=True, exist_ok=False)
    fixture = out / "source"
    make_fixture(fixture, DEFAULT_SEED)
    registry = []
    for name, label, expected in CASES:
        directory = out / name
        directory.mkdir()
        c, s = materialize(name, fixture / "counts.tsv", fixture / "samples.tsv")
        counts, samples = directory / "counts.tsv", directory / "samples.tsv"
        write_tsv(counts, c[0], c[1:])
        write_tsv(samples, s[0], s[1:])
        audit_dir = directory / "design"
        audit = validate(counts, samples, "control", "treated", audit_dir)
        codes = [i["code"] for i in audit["issues"]]
        if (expected and (audit["status"] != "rejected" or expected not in codes)) or (
                expected is None and (codes or audit["status"] != "accepted")):
            raise RuntimeError(f"{name} did not produce its registered outcome: {codes}")
        summary = summarize(audit)
        registry.append({"id": name, "title": label, "data_kind": "synthetic_fixture", "expected_code": expected,
                         "receipt_sha256": sha256((audit_dir / "design_audit.json").read_bytes()).hexdigest(),
                         "audit": audit, "summary": summary, "sample_sheet": samples.read_text(encoding="utf-8")})
    write_json(out / "cases.json", {"schema_version": 1, "seed": DEFAULT_SEED, "cases": registry})
    return registry


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    cases = build(args.out)
    print(f"Verified {len(cases)} synthetic case diagnoses.")
