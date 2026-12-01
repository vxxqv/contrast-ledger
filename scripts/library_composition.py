"""Audit full count libraries and export per-sample Lorenz curves and concentration statistics."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from library_profile import profile


def run(directory):
    receipt = json.loads((directory / "report/run_manifest.json").read_bytes())
    if receipt["status"] != "fitted":
        raise ValueError("Expected a completed run.")
    counts = (directory / "design/counts.tsv").read_bytes()
    qc = (directory / "fit/sample_qc.tsv").read_bytes()
    if (
        sha256(counts).hexdigest() != receipt["scientific_definition"]["canonical_sha256"]["counts"]
        or sha256(qc).hexdigest() != receipt["results"]["sample_qc.tsv"]["sha256"]
    ):
        raise ValueError("Input bytes differ from the recorded run.")
    t = csv.reader(io.StringIO(counts.decode("utf-8")), delimiter="\t")
    header = next(t)
    samples = header[1:]
    if header[0] != "gene_id" or len(set(samples)) != len(samples):
        raise ValueError("Invalid canonical table.")
    columns = {x: [] for x in samples}
    for row in t:
        for name, raw in zip(samples, row[1:], strict=True):
            columns[name].append(int(raw))
    values = {key: profile(x) for key, x in columns.items()}
    for record in csv.DictReader(io.StringIO(qc.decode("utf-8")), delimiter="\t"):
        if int(record["raw_library_size"]) != values[record["sample_id"]]["library_counts"]:
            raise ValueError("Library totals differ from the fit.")
    return {
        "schema_version": 1,
        "scientific_fingerprint": receipt["scientific_fingerprint_sha256"],
        "data_kind": receipt["data_kind"],
        "basis": "all input features before prefiltering",
        "samples": values,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    result = run(a.run)
    with a.out.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, separators=(",", ":"), allow_nan=False)
        out.write("\n")
    print("Compared", len(result["samples"]), "complete library sums against the fitted run.")
