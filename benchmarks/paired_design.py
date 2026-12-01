"""Run six prespecified gamma–Poisson experiments and retain every observed score."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
from random import Random
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from analysis_tools import number, score_truth
from make_fixture import poisson
from validate import write_json, write_tsv


SCENARIOS = (
    ("strong", 111, 2.0, .25, 1., False), ("weak", 222, .35, .25, 1., False),
    ("subject-shift", 333, 1., 1.20, 1., False), ("library-imbalance", 444, 1., .25, .22, False),
    ("all-null", 555, 0., .25, 1., False), ("pair-specific", 666, 0., .25, 1., True),
)


def generate(folder, scenario):
    name, seed, logfc, subject_sd, depth_ratio, special = scenario
    rng, n_pairs = Random(seed), 4
    folder.mkdir(parents=True, exist_ok=False)
    samples = [(f"S{p+1}-{c}", f"S{p+1}", c) for p in range(n_pairs) for c in ("ref", "test")]
    counts, truth = [], {}
    for g in range(160):
        feature = f"bench-{g+1:03d}"
        sign = 1 if g < 20 else (-1 if g < 40 else 0)
        direction = sign if logfc or special else 0
        truth[feature] = {1: "up", -1: "down", 0: "stable"}[direction]
        baseline = rng.uniform(35, 140)
        values = []
        for pair in range(n_pairs):
            pair_mean = baseline * 2 ** rng.gauss(0, subject_sd)
            effect = (4. if pair == 0 else 0.) if special else logfc
            for treated in (False, True):
                depth = depth_ratio if pair == 0 and treated else 1.
                mu = pair_mean * depth * 2 ** (effect * sign * treated)
                values.append(poisson(rng.gammavariate(22., mu / 22.), rng))
        counts.append([feature, *values])
    write_tsv(folder / "counts.tsv", ["gene_id", *[s[0] for s in samples]], counts)
    write_tsv(folder / "samples.tsv", ["sample_id", "subject_id", "condition"], samples)
    write_tsv(folder / "truth.tsv", ["gene_id", "planted_direction"], truth.items())
    return truth


def run(destination, rscript):
    destination.mkdir(parents=True, exist_ok=False)
    observations = []
    for scenario in SCENARIOS:
        name, seed, effect, subject_sd, depth_ratio, special = scenario
        folder = destination / name
        truth = generate(folder, scenario)
        command = [sys.executable, str(ROOT / "scripts/run_local.py"), "--counts", str(folder / "counts.tsv"),
                   "--samples", str(folder / "samples.tsv"), "--reference", "ref", "--target", "test",
                   "--outdir", str(folder / "run"), "--rscript", rscript]
        with (folder / "run.log").open("xb") as log:
            exitcode = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False).returncode
        row = {"case": name, "seed": seed, "pairs": 4, "features": len(truth), "log2_effect": effect,
               "subject_log2_sd": subject_sd, "first_target_depth_factor": depth_ratio,
               "pair_specific_log2_effect": 4 if special else 0, "fit_exit": exitcode,
               "truth_sha256": sha256((folder / "truth.tsv").read_bytes()).hexdigest()}
        if exitcode == 0:
            data = folder / "run/fit/de_results.tsv"
            with data.open(encoding="utf-8", newline="") as stream:
                result = {g["gene_id"]: g for g in csv.DictReader(stream, delimiter="\t")}
            missing = {"log2FoldChange": "NA", "padj": "NA"}
            rows = [result.get(g, missing) for g in truth]
            row.update(results_sha256=sha256(data.read_bytes()).hexdigest(), retained=len(result),
                       scores=score_truth(list(truth.values()), [number(r["log2FoldChange"]) for r in rows],
                                          [number(r["padj"]) for r in rows]))
        observations.append(row)
        write_json(destination / f"{name}-score.json", row)
    write_json(destination / "benchmark.json", {"schema_version": 1, "data_kind": "seeded_benchmark",
               "model": "paired DESeq2", "scenarios": observations,
               "estimand": "Planted effect signs. Pair-specific signs occur in S1 only.",
               "scope": "One fixed seed for each setting. Observed scores are specific to these fixtures."})
    return int(any(row["fit_exit"] != 0 for row in observations))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    raise SystemExit(run(args.out, args.rscript))
