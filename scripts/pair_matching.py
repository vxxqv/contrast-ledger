"""Compare the declared sample pairing with all one-to-one assignments in a fitted case."""

import argparse
from itertools import permutations
import json
from math import fsum, isfinite, log2
from pathlib import Path
from statistics import mean
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from analysis_tools import checked_bytes, pearson
from compare_runs import read_manifest
from export_workbench import data_rows, keyed


def assignments(matrix):
    pairs = len(matrix)
    if not 2 <= pairs <= 8 or any(len(row) != pairs for row in matrix):
        raise ValueError("Exact pairing ranks need a square matrix of two to eight pairs.")
    if any(value is None or not isfinite(value) for row in matrix for value in row):
        raise ValueError("At least one cross-condition correlation is undefined.")
    tolerance = 1e-12
    declared = fsum(matrix[i][i] for i in range(pairs)) / pairs
    candidates = [
        (fsum(matrix[i][j] for i, j in enumerate(order)) / pairs, order)
        for order in permutations(range(pairs))
    ]
    candidates.sort(key=lambda item: (-item[0], item[1]))
    better = sum(score > declared + tolerance for score, _ in candidates)
    tied = sum(abs(score - declared) <= tolerance for score, _ in candidates)
    winner = candidates[0][0]
    return {
        "declared": declared,
        "rank_first": better + 1,
        "rank_last": better + tied,
        "strictly_better": better,
        "equally_scored": tied,
        "possible": len(candidates),
        "best_score": winner,
        "best_assignment": list(candidates[0][1]),
        "best_ties": sum(abs(x - winner) <= tolerance for x, _ in candidates),
        "scores": [x for x, _ in candidates],
    }


def measure(directory):
    receipt = read_manifest(directory)
    definition = receipt["scientific_definition"]
    raw = checked_bytes(directory / "design/counts.tsv", definition["canonical_sha256"]["counts"])
    fit = checked_bytes(directory / "fit/de_results.tsv", receipt["results"]["de_results.tsv"]["sha256"])
    sample_bytes = checked_bytes(
        directory / "fit/sample_qc.tsv", receipt["results"]["sample_qc.tsv"]["sha256"]
    )
    samples = data_rows(sample_bytes)
    contrast = definition["contrast"]
    subjects = sorted({r["subject_id"] for r in samples})
    if not 2 <= len(subjects) <= 8:
        raise ValueError("The exact matching audit supports two to eight fitted pairs.")
    order = {(r["condition"], r["subject_id"]): i for i, r in enumerate(samples)}
    left, right = ([order[(contrast[k], s)] for s in subjects] for k in ("reference", "target"))
    if len(order) != len(samples) or len(order) != 2 * len(subjects):
        raise ValueError("Each matched subject must have one reference and one target.")
    genes = keyed(fit, "gene_id").keys()
    profiles = []
    for r in data_rows(raw):
        if r["gene_id"] not in genes:
            continue
        original = [log2(1 + int(r[s["sample_id"]]) / float(s["size_factor"])) for s in samples]
        avg = mean(original)
        centered = [x - avg for x in original]
        profiles.append((fsum(x * x for x in centered), r["gene_id"], original, centered))
    profiles.sort(key=lambda row: (-row[0], row[1]))
    outputs = []
    for label, limit, field in (
        ("All fitted genes", len(profiles), 2),
        ("500 most variable, gene-centered", 500, 3),
        ("2,000 most variable, gene-centered", 2000, 3),
    ):
        selected = profiles[:limit]
        columns = list(zip(*(r[field] for r in selected), strict=True))
        matrix = [[pearson(columns[i], columns[j]) for j in right] for i in left]
        outputs.append(
            {"label": label, "features": len(selected), "correlations": matrix, **assignments(matrix)}
        )
    return {
        "source_fingerprint": receipt["scientific_fingerprint_sha256"],
        "contrast": contrast,
        "subjects": subjects,
        "reference_samples": [samples[i]["sample_id"] for i in left],
        "target_samples": [samples[i]["sample_id"] for i in right],
        "profiles": outputs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = measure(args.run)
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            json.dump(result, output, indent=2, allow_nan=False)
            output.write("\n")
        print(
            f"Compared {len(result['profiles'])} profile definitions against {result['profiles'][0]['possible']} assignments each."
        )
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"Pair matching blocked: {error}\n")
