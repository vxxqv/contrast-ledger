"""Inspect a fitted gene and one optional partner using the verified counts and size factors."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from analysis_tools import checked_bytes
from compare_runs import read_manifest
from export_workbench import data_rows, keyed
from paired_statistics import paired_values, partition, relationship, sign_distribution


def profile(run, gene, partner):
    receipt = read_manifest(run)
    definition = receipt["scientific_definition"]
    raw = checked_bytes(run / "design/counts.tsv", definition["canonical_sha256"]["counts"])
    sample_sheet = checked_bytes(run / "design/samples.tsv", definition["canonical_sha256"]["samples"])
    qc = checked_bytes(run / "fit/sample_qc.tsv", receipt["results"]["sample_qc.tsv"]["sha256"])
    fitted = checked_bytes(run / "fit/de_results.tsv", receipt["results"]["de_results.tsv"]["sha256"])
    measured = set(keyed(fitted, "gene_id"))
    requested = {gene, partner} if partner else {gene}
    if not requested <= measured:
        raise ValueError("Choose feature identifiers from the fitted result table")
    samples = data_rows(qc)
    metadata = data_rows(sample_sheet)
    for key in ("sample_id", "subject_id", "condition"):
        if [r[key] for r in samples] != [r[key] for r in metadata]:
            raise ValueError("The registered sample metadata and size-factor table differ")
    rows = {r["gene_id"]: r for r in data_rows(raw) if r["gene_id"] in requested}
    def extract(key):
        return paired_values([int(rows[key][s["sample_id"]]) for s in samples], samples, definition["contrast"])
    main = extract(gene)
    output = {"gene_id": gene, "source_fingerprint": receipt["scientific_fingerprint_sha256"],
              "scale": "log2(1 + count / DESeq2 size factor)",
              "contrast": definition["contrast"], "pairs": main, "sum_of_squares": partition(main),
              "sign_flips": sign_distribution([b - a for _, a, b in main])}
    if partner:
        output["partner"] = partner
        output["correlations"] = relationship(main, extract(partner))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--partner")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    try:
        data = json.dumps(profile(args.run, args.gene, args.partner), indent=2, allow_nan=False)
        if args.out:
            with args.out.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(data + "\n")
        else:
            print(data)
    except (OSError, KeyError, ValueError) as exc:
        parser.exit(2, f"Paired diagnostic failed: {exc}\n")
