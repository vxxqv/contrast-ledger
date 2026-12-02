"""Package the six verified fits, their patient grids and an independently matched reference fit."""

import argparse
import csv
from hashlib import sha256
import io
import json
import math
from pathlib import Path

from export_workbench import archive_files, keyed


def read_checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch: {path.name}")
    return data


def number(text):
    if text in ("NA", "NaN", ""):
        return None
    value = float(text)
    if not math.isfinite(value):
        raise ValueError("Unexpected nonfinite model output.")
    return value


def compare_fit(full, independent):
    if set(full) != set(independent):
        raise ValueError("The registered fit and the reconstructed fit have different feature sets.")
    count = 0
    maximum = 0.0
    for gene in full:
        for col in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
            x = number(full[gene][col])
            y = number(independent[gene][col])
            if x is None or y is None:
                if x != y:
                    raise ValueError("Missing-value pattern differs for " + gene)
                continue
            if not math.isclose(x, y, rel_tol=1e-7, abs_tol=1e-8):
                raise ValueError("The independently registered fit differs for " + gene)
            maximum = max(maximum, abs(x - y))
            count += 1
    return {"numeric_fields": count, "maximum_absolute_difference": maximum, "genes": len(full)}


def export(run, baseline, verification, out):
    manifest = json.loads((run / "panel_manifest.json").read_bytes())
    counts = json.loads(verification.read_bytes())
    reference = json.loads((baseline / "report/run_manifest.json").read_bytes())
    registry = Path(__file__).resolve().parents[1] / "data/parathyroid/source.json"
    lock = json.loads(registry.read_bytes())
    if not (
        reference["data_kind"] == "parathyroid"
        and manifest["archive_sha256"] == lock["archive"]["sha256"] == counts["source_sha256"]
        and set(manifest["contrasts"]) == set(counts["contrasts"])
        and len(manifest["contrasts"]) == 6
    ):
        raise ValueError(
            "Reference fit, panel inputs and independent reconstruction must match the registered study."
        )
    original = keyed(
        read_checked(baseline / "fit/de_results.tsv", reference["results"]["de_results.tsv"]["sha256"]),
        "gene_id",
    )
    files = {
        "source.json": registry.read_bytes(),
        "panel_manifest.json": (run / "panel_manifest.json").read_bytes(),
        "independent_counts.json": verification.read_bytes(),
    }
    for name, key in [
        ("source_runs.tsv", "source_runs_sha256"),
        ("observation_grid.tsv", "grid_sha256"),
    ]:
        files[name] = read_checked(run / "inputs" / name, manifest[key])
    grid = list(csv.DictReader(io.StringIO(files["observation_grid.tsv"].decode()), delimiter="\t"))
    retained = {}
    genes = {}
    comparison = None
    for slot, (key, case) in enumerate(manifest["contrasts"].items()):
        receipt_bytes = (run / "fits" / key / "report/run_manifest.json").read_bytes()
        receipt = json.loads(receipt_bytes)
        definition = receipt["scientific_definition"]
        if (
            receipt["scientific_fingerprint_sha256"] != case["scientific_fingerprint"]
            or definition["contrast"]["target"] != case["target"]
            or definition["contrast"]["reference"] != case["reference"]
            or any(
                receipt["raw_inputs"][field]["sha256"] != case[field + "_sha256"]
                for field in ("samples", "counts")
            )
            or sorted(definition["model"]["subject_levels"].values()) != sorted(case["patients"])
            or receipt["results"]["de_results.tsv"]["sha256"] != case["results_sha256"]
        ):
            raise ValueError("Native fit and culture design differ for " + key)
        result = read_checked(run / "fits" / key / "fit/de_results.tsv", case["results_sha256"])
        files[key + "-de.tsv"] = result
        files[key + "-run.json"] = receipt_bytes
        mappings = keyed(result, "gene_id")
        if key == "48h-dpn-vs-control":
            comparison = compare_fit(mappings, original)
        up = down = assessed = 0
        for gene, row in mappings.items():
            effect, se, q = (number(row[col]) for col in ("log2FoldChange", "lfcSE", "padj"))
            if q is not None:
                assessed += 1
                if q <= 0.05 and effect is not None:
                    up += int(effect > 0)
                    down += int(effect < 0)
            genes.setdefault(gene, [None] * 6)[slot] = [effect, se, q]
        retained[key] = {**case, "fitted": len(mappings), "assessed": assessed, "up": up, "down": down}
    if comparison is None:
        raise ValueError("The 48-hour DPN baseline is missing.")
    compact = {
        "accession": manifest["accession"],
        "contrasts": retained,
        "genes": genes,
        "grid": grid,
        "reconstruction": counts,
        "numerical_baseline": comparison,
    }
    files["fit_comparison.json"] = (json.dumps(comparison, indent=2) + "\n").encode()
    out.mkdir(parents=True, exist_ok=False)
    archive_files(out / "culture-comparisons.zip", files)
    # Preserve adjusted probabilities. Only display estimates and SEs are rounded; the ZIP contains native TSVs.
    for gene, row in genes.items():
        for value in row:
            if value is not None:
                value[:2] = [float(format(x, ".8g")) if x is not None else None for x in value[:2]]
    (out / "culture-data.js").write_text(
        "globalThis.CL_CULTURES="
        + json.dumps(compact, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
        + ";\n",
        encoding="utf-8",
        newline="\n",
    )
    print(
        json.dumps(
            {
                "contrasts": len(retained),
                "sample_cells": len(grid),
                "gene_union": len(genes),
                "independent_count_values": counts["total_count_values"],
                "baseline": comparison,
            }
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for item in ("run", "baseline", "verification", "out"):
        p.add_argument("--" + item, type=Path, required=True)
    a = p.parse_args()
    try:
        export(a.run, a.baseline, a.verification, a.out)
    except (OSError, KeyError, ValueError) as err:
        p.exit(2, f"Culture export stopped: {err}\n")
