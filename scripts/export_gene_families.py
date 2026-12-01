"""Attach HGNC family membership and independently reproducible default tests to each browser case."""

import argparse
import csv
from collections import defaultdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from analysis_tools import number
from annotate_genes import locked_mapping
from gene_sets import analyze


def measured(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))
    ids = [r["gene_id"] for r in rows]
    if len(set(ids)) != len(ids):
        raise ValueError("Nonunique measured features.")
    universe = {r["gene_id"] for r in rows if number(r["padj"]) is not None and number(r["log2FoldChange"]) is not None}
    selected = {r["gene_id"] for r in rows if r["gene_id"] in universe and number(r["padj"]) <= .05}
    return ids, universe, selected


def case(groups, ids, universe, selected):
    order = {key: i for i,key in enumerate(ids)}
    kept = {name: values for name, values in groups.items() if 8 <= len(values & universe) <= 400}
    observed = analyze(universe, selected, kept, 8, 400)
    rows = [{"name": name, "members": sorted(order[v] for v in values if v in order), "source_size": len(values)}
            for name, values in sorted(kept.items())]
    return {"families": rows, "ordering": "original de_results.tsv row order", "coverage": len(universe),
            "selected": len(selected), "default_results": [{k: r[k] for k in ("set","hits","pvalue","adjusted_p")}
                                                          for r in observed]}


def build(hgnc, airway, fixture, truth, out, parathyroid=None):
    labels = locked_mapping(hgnc)
    groups = defaultdict(set)
    with hgnc.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            gene = row["ensembl_gene_id"]
            if gene in labels and row["status"] == "Approved":
                for group in filter(None,row["gene_group"].split("|")):
                    groups[group].add(gene)
    fgroups = defaultdict(set)
    with truth.open(encoding="utf-8", newline="") as stream:
        for i, row in enumerate(csv.DictReader(stream, delimiter="\t")):
            gene = row["gene_id"]
            fgroups["Planted " + row["planted_direction"]].add(gene)
            fgroups["Alternating " + ("odd" if i % 2 == 0 else "even")].add(gene)
    payload = {"airway": case(groups,*measured(airway)), "fixture": case(fgroups,*measured(fixture))}
    if parathyroid:
        payload["parathyroid"] = case(groups, *measured(parathyroid))
    text = json.dumps(payload, allow_nan=False, separators=(",", ":"), ensure_ascii=True).replace("<", "\\u003c")
    with out.open("x", encoding="utf-8", newline="\n") as file:
        file.write("globalThis.CL_FAMILIES=" + text + ";\n")
    print("Verified",len(payload["airway"]["families"]),"measurable HGNC families and",
          len(payload["fixture"]["families"]),"synthetic sets.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("hgnc", "airway", "fixture", "truth", "out"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--parathyroid", type=Path, help="Second public study DESeq2 results")
    a=p.parse_args()
    build(a.hgnc, a.airway, a.fixture, a.truth, a.out, a.parathyroid)
