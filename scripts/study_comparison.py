"""Compare reported effects for exact shared feature IDs in two different public experiments."""

import argparse
import csv
import io
import json
import sys
from math import isfinite
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from analysis_tools import midranks, pearson
from discovery_audit import number, verified_table


def read_pack(path):
    with ZipFile(path) as bundle:
        receipt = json.loads(bundle.read("run_manifest.json"))
        if receipt["status"] != "fitted":
            raise ValueError("A completed fit is required.")
        table = verified_table(bundle, "de_results.tsv", receipt["results"]["de_results.tsv"]["sha256"])
        symbols = (
            {
                r["gene_id"]: r["symbol"]
                for r in csv.DictReader(
                    io.StringIO(bundle.read("annotations.tsv").decode("utf-8")), delimiter="\t"
                )
            }
            if "annotations.tsv" in bundle.namelist()
            else {}
        )
    return receipt, table, symbols


def compare(left, right, alpha=0.05):
    if not isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("Alpha must lie between 0 and 1.")
    a, first, syms = read_pack(left)
    b, second, more_symbols = read_pack(right)
    shared = sorted(first.keys() & second.keys())
    compared = []
    missing = {"effect": 0, "adjusted_p": 0}
    intersections = {"both": 0, "left_only": 0, "right_only": 0, "neither": 0}
    for key in shared:
        l, r = first[key], second[key]
        effects = [number(x["log2FoldChange"]) for x in (l, r)]
        q = [number(x["padj"]) for x in (l, r)]
        if None in effects:
            missing["effect"] += 1
        if None in q:
            missing["adjusted_p"] += 1
        else:
            call = [value <= alpha for value in q]
            intersections[
                {
                    (True, True): "both",
                    (True, False): "left_only",
                    (False, True): "right_only",
                    (False, False): "neither",
                }[tuple(call)]
            ] += 1
        compared.append([key, syms.get(key) or more_symbols.get(key) or "", *effects, *q])
    complete = [row for row in compared if row[2] is not None and row[3] is not None]
    x, y = [row[2] for row in complete], [row[3] for row in complete]
    return {
        "schema_version": 1,
        "purpose": "Describe different experiments on exact shared stable feature IDs.",
        "studies": [
            {
                "kind": m["data_kind"],
                "contrast": m["scientific_definition"]["contrast"],
                "fingerprint": m["scientific_fingerprint_sha256"],
            }
            for m in (a, b)
        ],
        "features": {
            "left": len(first),
            "right": len(second),
            "shared": len(shared),
            "left_only": len(first.keys() - second.keys()),
            "right_only": len(second.keys() - first.keys()),
        },
        "missing_on_either": missing,
        "alpha": alpha,
        "discoveries_in_joint_testable_universe": intersections,
        "effect_pearson": pearson(x, y),
        "effect_spearman": pearson(midranks(x), midranks(y)) if x else None,
        "columns": [
            "gene_id",
            "symbol",
            "left_log2fc",
            "right_log2fc",
            "left_adjusted_p",
            "right_adjusted_p",
        ],
        "rows": compared,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("left", type=Path)
    p.add_argument("right", type=Path)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    result = compare(a.left, a.right, a.alpha)
    with a.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, separators=(",", ":"), allow_nan=False)
        f.write("\n")
    print(
        json.dumps(
            {
                key: result[key]
                for key in (
                    "features",
                    "missing_on_either",
                    "discoveries_in_joint_testable_universe",
                    "effect_spearman",
                )
            }
        )
    )
