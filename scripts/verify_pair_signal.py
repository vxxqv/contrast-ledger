"""Test whether deleting the single planted responder attenuates the seeded pair-specific effect."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
from statistics import median


def load_rows(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError("Source bytes differ from the registered digest: " + path.name)
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t"))


def check(bench, influence):
    score = json.loads((bench / "pair-specific-score.json").read_bytes())
    full = json.loads((bench / "pair-specific/run/report/run_manifest.json").read_bytes())
    receipt = json.loads((influence / "influence_manifest.json").read_bytes())
    if (
        score["case"] != "pair-specific"
        or score["seed"] != 666
        or score["fit_exit"] != 0
        or full["scientific_fingerprint_sha256"] != receipt["scientific_fingerprint_sha256"]
        or receipt["status"] != "complete"
        or any(r["fit_exit"] != 0 for r in receipt["fits"])
    ):
        raise ValueError("Expected the completed registered pair-specific fit and its four refits.")
    truth = load_rows(bench / "pair-specific/truth.tsv", score["truth_sha256"])
    signal = {r["gene_id"] for r in truth if r["planted_direction"] in ("up", "down")}
    fits = load_rows(influence / "refit_effects.tsv", receipt["results_sha256"]["refit_effects.tsv"])
    subjects = [x["omitted"] for x in receipt["fits"]]
    if subjects != ["S1", "S2", "S3", "S4"] or len(signal) != 40:
        raise ValueError("The registered responder scenario has four pairs and 40 planted features.")
    data = []
    for subject in subjects:
        vals = [abs(float(r[subject])) for r in fits if r["gene_id"] in signal and r[subject] != "NA"]
        if len(vals) != len(signal):
            raise ValueError("At least one planted gene is unavailable in the refit.")
        data.append(
            {"omitted_pair": subject, "measured_features": len(vals), "median_abs_log2fc": median(vals)}
        )
    if data[0]["median_abs_log2fc"] >= min(r["median_abs_log2fc"] for r in data[1:]):
        raise ValueError("The observed deletion did not recover the planted responder.")
    return {
        "schema_version": 1,
        "data_kind": "seeded_benchmark",
        "scenario": score["case"],
        "seed": score["seed"],
        "known_responder": "S1",
        "effects_planted": 40,
        "fits": data,
        "truth_sha256": score["truth_sha256"],
        "source_fingerprint": receipt["scientific_fingerprint_sha256"],
        "refits_sha256": receipt["results_sha256"]["refit_effects.tsv"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, required=True)
    parser.add_argument("--influence", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    result = check(a.benchmark, a.influence)
    with a.out.open("x", encoding="utf-8", newline="\n") as sink:
        json.dump(result, sink, indent=2, allow_nan=False)
        sink.write("\n")
    print(json.dumps(result["fits"]))
