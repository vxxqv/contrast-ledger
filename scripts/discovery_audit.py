"""Read the downloadable three-method result pack and audit discovery sets and effect intervals."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from discoveries import interval, mask


def verified_table(bundle, name, expected):
    data = bundle.read(name)
    if sha256(data).hexdigest() != expected:
        raise ValueError("Result bytes differ from the run record: " + name)
    table = csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE)
    rows = {}
    for row in table:
        gene = row["gene_id"]
        if not gene or gene in rows:
            raise ValueError("Empty or duplicate gene identity in " + name)
        rows[gene] = row
    return rows


def number(raw):
    return None if raw == "NA" else float(raw)


def audit(archive, alpha=.05, magnitude=0., direction="any", confidence=.95, margin=0.):
    with ZipFile(archive) as bundle:
        primary = json.loads(bundle.read("run_manifest.json"))
        secondary = json.loads(bundle.read("method_manifest.json"))
        definition = primary["scientific_definition"]
        directions = {k: definition["contrast"][k] for k in ("reference", "target")}
        if (primary["status"] != "fitted" or secondary["contrast"] != directions or
                secondary["canonical_sha256"] != definition["canonical_sha256"] or
                secondary["model"] != definition["model"]["formula"]):
            raise ValueError("Methods require the same canonical inputs and contrast.")
        ds = verified_table(bundle, "de_results.tsv", primary["results"]["de_results.tsv"]["sha256"])
        rest = verified_table(bundle, "method_results.tsv", secondary["results_sha256"]["method_results.tsv"])
    if ds.keys() != rest.keys():
        raise ValueError("Method feature identities differ.")
    partitions = {key: [] for key in range(8)}
    outside, intervals = [], Counter()
    for gene, d in ds.items():
        r = rest[gene]
        effect = number(d["log2FoldChange"])
        group = mask([effect, number(r["edger_log2fc"]), number(r["voom_log2fc"])],
                     [number(d["padj"]), number(r["edger_fdr"]), number(r["voom_fdr"])], alpha, magnitude, direction)
        (outside if group is None else partitions[group]).append(gene)
        value = interval(effect, number(d["lfcSE"]), confidence, margin)
        intervals[value["classification"] if value else "unassessed"] += 1
    return {"schema_version": 1, "scientific_fingerprint": primary["scientific_fingerprint_sha256"],
            "methods_in_bit_order": ["DESeq2","edgeR QLF","limma-voom"], "direction": direction, "alpha": alpha,
            "minimum_absolute_log2fc": magnitude, "wald_confidence": confidence, "magnitude_margin": margin,
            "observed_features": len(ds), "eligible_features": len(ds)-len(outside), "unassessed_features": outside,
            "patterns": {str(k): {"count": len(v), "gene_ids": v} for k,v in partitions.items()},
            "pointwise_intervals": intervals}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pack", type=Path)
    parser.add_argument("--alpha", type=float, default=.05)
    parser.add_argument("--magnitude", type=float, default=0.)
    parser.add_argument("--direction", choices=["any","up","down"], default="any")
    parser.add_argument("--confidence", type=float, default=.95)
    parser.add_argument("--margin", type=float, default=0.)
    parser.add_argument("--out", required=True, type=Path)
    a = parser.parse_args()
    result = audit(a.pack, a.alpha, a.magnitude, a.direction, a.confidence, a.margin)
    with a.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")
    print("Eligible features:", result["eligible_features"], "; three-method intersection:", result["patterns"]["7"]["count"])
