"""Refit the paired model after deleting one whole biological pair at a time."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from report import verify_canonical
from validate import validate, write_json, write_tsv


def tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def effects(path, expected_hash=None):
    if expected_hash and sha256(path.read_bytes()).hexdigest() != expected_hash:
        raise ValueError("Full-run DE results differ from their manifest.")
    header, *rows = tsv(path)
    index = header.index("log2FoldChange")
    return {row[0]: float(row[index]) for row in rows if row[index] != "NA" and math.isfinite(float(row[index]))}


def summarize(full, fits):
    rows = []
    for gene, original in full.items():
        observed = [(name, subset[gene]) for name, subset in fits.items() if gene in subset]
        result = {"gene_id": gene, "full_log2fc": original, "available": len(observed),
                  "missing": len(fits) - len(observed), "min_log2fc": None, "max_log2fc": None,
                  "max_abs_change": None, "most_influential_pair": None, "opposite_sign": None}
        if observed:
            worst, effect = max(observed, key=lambda entry: abs(entry[1] - original))
            values = [value for _, value in observed]
            result.update(min_log2fc=min(values), max_log2fc=max(values), max_abs_change=abs(effect - original),
                          most_influential_pair=worst, opposite_sign=any(value * original < 0 for value in values))
        rows.append(result)
    return rows


def run(full_run, destination, rscript, timeout):
    design = full_run / "design"
    manifest = json.loads((full_run / "report/run_manifest.json").read_bytes())
    audit = json.loads((design / "design_audit.json").read_bytes())
    verify_canonical(audit, design)
    if manifest["status"] != "fitted" or audit["status"] != "accepted":
        raise ValueError("A completed, accepted full fit is required.")
    locked = {key: audit["canonical_inputs"][key]["sha256"] for key in ("counts", "samples")}
    definition = manifest["scientific_definition"]
    if locked != definition["canonical_sha256"] or audit["contrast"] != definition["contrast"]:
        raise ValueError("The full fit and design have different input identities or contrasts.")
    full = effects(full_run / "fit/de_results.tsv", manifest["results"]["de_results.tsv"]["sha256"])
    header, *samples = tsv(design / "samples.tsv")
    columns, *counts = tsv(design / "counts.tsv")
    subjects = list(dict.fromkeys(row[1] for row in samples))
    if len(subjects) < 3:
        raise ValueError("At least three complete subjects are required to leave two or more in every refit.")
    destination.mkdir(parents=True, exist_ok=False)
    fits, statuses = {}, []
    for index, subject in enumerate(subjects, 1):
        directory = destination / f"omit-{index:02d}"
        directory.mkdir()
        retained = [row for row in samples if row[1] != subject]
        positions = [0, *(columns.index(row[0]) for row in retained)]
        write_tsv(directory / "counts.tsv", [columns[j] for j in positions],
                  ([row[j] for j in positions] for row in counts))
        write_tsv(directory / "samples.tsv", header, retained)
        result = validate(directory / "counts.tsv", directory / "samples.tsv", audit["contrast"]["reference"],
                          audit["contrast"]["target"], directory / "design")
        entry = {"omitted": subject, "remaining_pairs": len(subjects) - 1,
                 "directory": directory.name, "fit_exit": None, "status": "invalid_design"}
        if result["status"] == "accepted":
            with (directory / "fit.log").open("xb") as output:
                try:
                    exitcode = subprocess.run([rscript, "--vanilla", str(ROOT / "src/fit_deseq2.R"),
                                               str(directory / "design"), str(directory / "fit")],
                                              stdout=output, stderr=subprocess.STDOUT, check=False,
                                              timeout=timeout).returncode
                except subprocess.TimeoutExpired:
                    exitcode = 124
            entry.update(fit_exit=exitcode, status="completed" if exitcode == 0 else "fit_failed")
            if exitcode == 0:
                path = directory / "fit/de_results.tsv"
                fits[subject] = effects(path)
                entry.update(genes=len(fits[subject]), results_sha256=sha256(path.read_bytes()).hexdigest())
        fits.setdefault(subject, {})
        statuses.append(entry)
    rows = summarize(full, fits)
    names = tuple(rows[0])
    output = destination / "influence.tsv"
    write_tsv(output, names, (["NA" if row[name] is None else str(row[name]) for name in names] for row in rows))
    detailed = destination / "refit_effects.tsv"
    write_tsv(detailed, ["gene_id", *subjects],
              ([gene, *(str(fits[s].get(gene, "NA")) for s in subjects)] for gene in full))
    complete = all(entry["status"] == "completed" for entry in statuses)
    write_json(destination / "influence_manifest.json",
               {"schema_version": 1, "status": "complete" if complete else "partial", "unit": "whole subject pair",
                "contrast": audit["contrast"], "canonical_sha256": locked,
                "scientific_fingerprint_sha256": manifest["scientific_fingerprint_sha256"], "fits": statuses,
                "results_sha256": {x.name: sha256(x.read_bytes()).hexdigest() for x in (output, detailed)},
                "interpretation": "Overlapping sensitivity fits. The range across deletions is descriptive."})
    print(f"{sum(x['status'] == 'completed' for x in statuses)} of {len(subjects)} refits completed.")
    return 0 if complete else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--timeout", type=int, default=300)
    args = parser.parse_args()
    if args.timeout < 1:
        parser.error("timeout must be positive")
    try:
        raise SystemExit(run(args.run, args.out, args.rscript, args.timeout))
    except (OSError, ValueError, KeyError) as error:
        parser.exit(2, f"Pair influence could not complete: {error}\n")
