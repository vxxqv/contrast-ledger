"""Generate a fixed-seed paired-count fixture and two controlled input failures."""

import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
from random import Random


DEFAULT_SEED = 4107
REFERENCE = "control"
TARGET = "treated"
SUBJECTS = ("pair-01", "pair-02", "pair-03", "pair-04")


def write_tsv(path, heading, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(heading)
        writer.writerows(rows)


def poisson(rate, random):
    # Sum independent small-rate draws so the Knuth threshold stays representable.
    parts = max(1, math.ceil(rate / 24))
    threshold = math.exp(-rate / parts)
    counts = 0
    for _ in range(parts):
        product = random.random()
        while product > threshold:
            counts += 1
            product *= random.random()
    return counts


def make_fixture(out, seed):
    rng = Random(seed)
    out.mkdir(parents=True, exist_ok=False)
    samples = [
        (f"{subject}-{condition}", subject, condition)
        for subject in SUBJECTS
        for condition in (REFERENCE, TARGET)
    ]
    depth = (0.91, 1.09, 1.27, 0.96, 1.00, 1.20, 1.10, 0.82)
    subject_scale = (0.72, 1.36, 0.92, 1.22)
    matrix = []
    truth = []
    for index in range(240):
        gene = f"fixture-{index + 1:03d}"
        if index < 24:
            direction, fold = "up", 4.8
        elif index < 48:
            direction, fold = "down", 1.0 / 4.8
        elif index < 216:
            direction, fold = "stable", 1.0
        else:
            direction, fold = "low", 1.0
        baseline = rng.uniform(35, 210) if direction != "low" else rng.uniform(0.05, 2)
        pairing = [scale * rng.uniform(0.70, 1.42) for scale in subject_scale]
        variability = rng.uniform(14, 48)
        counts = []
        for sample_index, (_, _, condition) in enumerate(samples):
            mean = baseline * pairing[sample_index // 2] * depth[sample_index]
            if condition == TARGET:
                mean *= fold
            abundance = rng.gammavariate(variability, mean / variability)
            counts.append(poisson(abundance, rng))
        matrix.append([gene, *counts])
        truth.append((gene, direction, f"{math.log2(fold):.8f}"))

    count_header = ["gene_id", *(sample[0] for sample in samples)]
    sample_header = ["sample_id", "subject_id", "condition"]
    write_tsv(out / "counts.tsv", count_header, matrix)
    write_tsv(out / "samples.tsv", sample_header, samples)
    write_tsv(out / "truth.tsv", ["gene_id", "planted_direction", "planted_log2_fold_change"], truth)
    # Remove one treatment from both tables. This isolates the incomplete pairing defect.
    write_tsv(out / "missing_pair_counts.tsv", count_header[:-1], (row[:-1] for row in matrix))
    write_tsv(out / "missing_pair_samples.tsv", sample_header, samples[:-1])
    mismatched = samples[:-1] + [("unmatched-treated", SUBJECTS[-1], TARGET)]
    write_tsv(out / "mismatched_samples.tsv", sample_header, mismatched)
    receipt = {
        "schema_version": 1,
        "kind": "fixture",
        "title": "Fixed-seed synthetic paired counts",
        "seed": seed,
        "generator_python": platform.python_version(),
        "reference": REFERENCE,
        "target": TARGET,
        "subjects": len(SUBJECTS),
        "genes": len(matrix),
        "planted_directions": {"up": 24, "down": 24, "stable": 168, "low": 24},
        "files_sha256": {
            name: sha256((out / name).read_bytes()).hexdigest()
            for name in ("counts.tsv", "samples.tsv", "truth.tsv")
        },
    }
    (out / "source_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()
    try:
        make_fixture(args.out, args.seed)
    except OSError as error:
        parser.exit(2, f"could not write the fixture: {error}\n")
    print(f"Generated {len(SUBJECTS)} pairs (seed {args.seed}) in {args.out}")


if __name__ == "__main__":
    main()
