"""Trace signed discovery decisions across every verified leave-one-pair-out fit."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
import json
from math import isfinite
from pathlib import Path

from compare_runs import read_manifest
from export_workbench import archive_files, keyed

CODES = {
    "U": "Up",
    "D": "Down",
    "N": "Uncalled",
    "M": "Missing adjusted p",
    "F": "Filtered out",
    "Z": "Called at zero effect",
}


def call(row, alpha=0.05):
    if row is None:
        return "F"
    if row["padj"] in ("NA", "", "NaN") or row["log2FoldChange"] in ("NA", "", "NaN"):
        return "M"
    q, effect = float(row["padj"]), float(row["log2FoldChange"])
    if not isfinite(effect) or not isfinite(q) or not 0 <= q <= 1:
        raise ValueError("A fit contains an invalid adjusted probability or effect.")
    return "N" if q > alpha else "U" if effect > 0 else "D" if effect < 0 else "Z"


def verified(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Results differ from the verified fit: " + path.name)
    return keyed(raw, "gene_id")


def measure(run, omissions):
    main = read_manifest(run)
    route = json.loads((omissions / "influence_manifest.json").read_bytes())
    if (
        route["status"] != "complete"
        or route["scientific_fingerprint_sha256"] != main["scientific_fingerprint_sha256"]
        or route["contrast"] != main["scientific_definition"]["contrast"]
    ):
        raise ValueError("The omission series and full fit use different scientific definitions.")
    maps = [verified(run / "fit/de_results.tsv", main["results"]["de_results.tsv"]["sha256"])]
    subjects = []
    for entry in route["fits"]:
        folder = entry["directory"]
        if entry["status"] != "completed" or Path(folder).name != folder or entry["omitted"] in subjects:
            raise ValueError("Each biological subject requires an identified successful omission fit.")
        maps.append(verified(omissions / folder / "fit/de_results.tsv", entry["results_sha256"]))
        subjects.append(entry["omitted"])
    if sorted(subjects) != sorted(main["scientific_definition"]["model"]["subject_levels"].values()):
        raise ValueError("The omitted subjects differ from the declared biological pairs.")
    rows = [
        [g, "".join(call(t.get(g)) for t in maps)] for g in sorted(set().union(*(set(t) for t in maps)))
    ]
    tested = [(g, calls) for g, calls in rows if calls[0] in "UD"]
    return {
        "fingerprint": main["scientific_fingerprint_sha256"],
        "alpha": 0.05,
        "subjects": subjects,
        "rows": rows,
        "eligible_definition": "Union of feature IDs in the full and omission tables. F marks prefilter absence and M an unassessed adjusted result.",
        "full_signed": len(tested),
        "all_same_signed": sum(all(c == calls[0] for c in calls[1:]) for _, calls in tested),
        "baseline_counts": dict(sorted(Counter(calls[0] for _, calls in rows).items())),
    }


def build(items, out):
    result = {case: measure(Path(run), Path(omission)) for case, run, omission in items}
    archives = {}
    for case, d in result.items():
        stream = StringIO(newline="")
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "full", *["omit_" + s for s in d["subjects"]]])
        writer.writerows([gene, *[CODES[c] for c in codes]] for gene, codes in d["rows"])
        archives[case + "-decisions.tsv"] = stream.getvalue().encode()
        archives[case + "-identity.json"] = (
            json.dumps({k: v for k, v in d.items() if k != "rows"}, indent=2) + "\n"
        ).encode()
    out.mkdir(parents=True, exist_ok=False)
    (out / "omission-decisions.js").write_text(
        "globalThis.CL_OMISSIONS="
        + json.dumps(result, separators=(",", ":"), ensure_ascii=True).replace("<", "\\u003c")
        + ";\n",
        encoding="utf-8",
        newline="\n",
    )
    archive_files(out / "omission-decisions.zip", archives)
    print(
        json.dumps(
            {case: {k: d[k] for k in ("full_signed", "all_same_signed")} for case, d in result.items()}
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case", action="append", nargs=3, metavar=("NAME", "RUN", "OMISSIONS"), required=True
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if len({row[0] for row in args.case}) != len(args.case) or any(
            not row[0].isalnum() for row in args.case
        ):
            raise ValueError("Each case needs a distinct alphanumeric name.")
        build(args.case, args.out)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(2, f"Decision export blocked: {error}\n")
