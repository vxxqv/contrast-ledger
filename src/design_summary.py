"""Turn a design audit into an inspectable grid, alignment map and repair instructions."""

import argparse
import json
from pathlib import Path


REPAIRS = {
    "INCOMPLETE_PAIR": "Find the original sample in the experiment records. Restore both its count column and its metadata, or exclude the entire pair and record why.",
    "SAMPLE_SET_MISMATCH": "Compare the two sample ID lists. Confirm the identity in the source record before correcting a label.",
    "PAIR_CARDINALITY": "Determine which rows represent biological or technical replicates. Resolve repeated cells at the count and design level.",
    "DUPLICATE_SAMPLE_ID": "Locate both occurrences and use the original sample identifiers.",
    "DUPLICATE_GENE_ID": "Trace the duplicate feature identifiers to the counting or export step.",
    "NON_INTEGER_COUNT": "Return to the original integer count assay. Rounding an abundance estimate changes the input.",
    "NEGATIVE_COUNT": "Retrieve the original untransformed count matrix for this experiment.",
    "ZERO_LIBRARY": "Check the sample's input and counting logs before retaining it in a paired fit.",
    "UNEXPECTED_CONDITION": "Verify the recorded group labels and the two requested contrast levels.",
    "INSUFFICIENT_PAIRS": "Provide additional independent, complete subjects for the paired model.",
    "SOURCE_RECEIPT_MISMATCH": "Re-export the locked case or select the matching receipt for these exact inputs.",
    "DUPLICATE_COUNT_HEADER": "Recover the unique sample ID for each column from the original count export.",
    "INVALID_CONTRAST": "Choose two distinct observed labels and explicitly set the target and reference.",
}


def summarize(audit):
    if audit.get("schema_version") != 1 or audit.get("status") not in ("accepted", "rejected"):
        raise ValueError("expected a version 1 design audit")
    alignment = audit["sample_alignment"]
    dimensions = audit["dimensions"]
    grid = audit["pair_grid"]
    issues = []
    for raw in audit["issues"]:
        item = dict(raw)
        if "subject_id" in item:
            row = next((i for i, cell in enumerate(grid) if cell["subject_id"] == item["subject_id"]), None)
            item["grid_row"] = row
        item["repair"] = REPAIRS.get(item["code"], "Inspect the original field in the supplied count matrix or sample sheet.")
        issues.append(item)
    canonical = alignment["canonical_order"] or []
    counts_order = alignment["counts_order"]
    by_id = {name: i + 1 for i, name in enumerate(counts_order)}
    order = [{"sample_id": sample, "input_column": by_id[sample], "canonical_column": i + 1}
             for i, sample in enumerate(canonical)]
    return {"status": audit["status"], "contrast": audit["contrast"], "dimensions": dimensions,
            "grid": grid, "issues": issues, "order": order, "counts_only": alignment["counts_only"],
            "sheet_only": alignment["sheet_only"], "suppressed_issues": audit["suppressed_issue_count"],
            "fit_eligible": audit["status"] == "accepted"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    args = parser.parse_args()
    try:
        result = summarize(json.loads(args.audit.read_bytes()))
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, f"invalid audit: {exc}\n")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
