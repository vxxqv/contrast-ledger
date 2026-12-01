"""Compare two completed runs of the same estimand within explicit tolerances."""

import argparse
import csv
from decimal import Decimal, InvalidOperation
from hashlib import sha256
import io
import json
import math
from pathlib import Path


TABLES = {
    "de_results.tsv": ("gene_id", ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"), ()),
    "sample_qc.tsv": ("sample_id", ("raw_library_size", "retained_library_size", "size_factor"),
                      ("subject_id", "condition")),
    "pca_scores.tsv": ("sample_id", ("PC1", "PC2"), ("subject_id", "condition")),
}
EXACT_INTEGER_COLUMNS = {"raw_library_size", "retained_library_size"}


def read_manifest(root):
    manifest = json.loads((root / "report/run_manifest.json").read_text(encoding="utf-8"))
    if manifest.get("schema_version") != 1 or manifest.get("status") != "fitted":
        raise ValueError(f"expected a completed version 1 fit in {root}")
    return manifest


def read_table(root, name, metadata, key, required):
    path = root / "fit" / name
    data = path.read_bytes()
    if sha256(data).hexdigest() != metadata["results"][name]["sha256"]:
        raise ValueError(f"result digest mismatch: {path}")
    with io.StringIO(data.decode("utf-8"), newline="") as file:
        table = csv.DictReader(file, delimiter="\t", quoting=csv.QUOTE_NONE)
        if not table.fieldnames or (key, *required) != tuple(table.fieldnames):
            raise ValueError(f"unexpected result columns: {path}")
        rows = {}
        for row in table:
            if row[key] in rows or row.get(None) is not None or any(value is None for value in row.values()):
                raise ValueError(f"duplicate ID or malformed row: {path}")
            rows[row[key]] = row
    return rows


def compare_table(left_root, right_root, left, right, name, key, numeric, text, rtol, atol):
    columns = (*text, *numeric)
    a = read_table(left_root, name, left, key, columns)
    b = read_table(right_root, name, right, key, columns)
    if a.keys() != b.keys():
        raise ValueError(f"row identities differ for {name}")
    errors = []
    compared = 0
    max_absolute_delta = 0.0
    for identifier, row in a.items():
        for field in text:
            if row[field] != b[identifier][field]:
                errors.append((identifier, field))
        for field in numeric:
            first = row[field]
            second = b[identifier][field]
            if "NA" in (first, second):
                if first != second:
                    errors.append((identifier, field))
                continue
            if field in EXACT_INTEGER_COLUMNS:
                try:
                    x_integer, y_integer = Decimal(first), Decimal(second)
                except InvalidOperation as error:
                    raise ValueError(f"invalid library size in {name}, {identifier}, {field}") from error
                if any(not size.is_finite() or size < 0 or size >= 2**63 or size != size.to_integral_value()
                       for size in (x_integer, y_integer)):
                    raise ValueError(f"invalid library size in {name}, {identifier}, {field}")
                compared += 1
                max_absolute_delta = max(max_absolute_delta, float(abs(x_integer - y_integer)))
                if x_integer != y_integer:
                    errors.append((identifier, field))
                continue
            x, y = float(first), float(second)
            if not math.isfinite(x) or not math.isfinite(y):
                raise ValueError(f"nonfinite numeric value in {name}, {identifier}, {field}")
            compared += 1
            max_absolute_delta = max(max_absolute_delta, abs(x - y))
            if not math.isclose(x, y, rel_tol=rtol, abs_tol=atol):
                errors.append((identifier, field))
    return {"rows": len(a), "numeric_fields_compared": compared, "max_absolute_delta": max_absolute_delta,
            "differing_fields": len(errors), "first_differing_fields": [list(pair) for pair in errors[:10]]}


def compare(left_root, right_root, rtol=1e-7, atol=1e-8):
    if not all(math.isfinite(value) and value >= 0 for value in (rtol, atol)):
        raise ValueError("tolerances must be finite and non-negative")
    left = read_manifest(left_root)
    right = read_manifest(right_root)
    for field in ("contrast", "canonical_sha256", "model", "settings"):
        if left["scientific_definition"][field] != right["scientific_definition"][field]:
            raise ValueError(f"runs are incomparable: scientific definition differs in {field}")
    if left["scientific_fingerprint_sha256"] != right["scientific_fingerprint_sha256"]:
        raise ValueError("runs are incomparable: scientific fingerprints differ")
    tables = {name: compare_table(left_root, right_root, left, right, name, *columns, rtol, atol)
              for name, columns in TABLES.items()}
    return {
        "schema_version": 1, "status": "equivalent" if all(row["differing_fields"] == 0 for row in tables.values())
        else "different", "scientific_fingerprint_sha256": left["scientific_fingerprint_sha256"],
        "tolerance": {"relative": rtol, "absolute": atol, "exact_integer_columns": sorted(EXACT_INTEGER_COLUMNS)},
        "raw_inputs_identical": left["raw_inputs"] == right["raw_inputs"],
        "same_execution_lane": left["execution"]["runner"] == right["execution"]["runner"],
        "tables": tables,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("left", type=Path)
    parser.add_argument("right", type=Path)
    parser.add_argument("--rtol", type=float, default=1e-7)
    parser.add_argument("--atol", type=float, default=1e-8)
    args = parser.parse_args()
    try:
        receipt = compare(args.left, args.right, args.rtol, args.atol)
    except (OSError, KeyError, ValueError) as error:
        parser.exit(2, f"comparison blocked: {error}\n")
    print(json.dumps(receipt, indent=2, allow_nan=False))
    return 0 if receipt["status"] == "equivalent" else 1


if __name__ == "__main__":
    raise SystemExit(main())
