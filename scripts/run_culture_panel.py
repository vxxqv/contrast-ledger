"""Fit six signed time-specific contrasts from the registered parathyroid integer assay."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def build(archive, out, rscript):
    out.mkdir(parents=True, exist_ok=False)
    inputs = out / "inputs"
    subprocess.run([rscript, ROOT / "scripts/export_culture_panel.R", archive, inputs], check=True)
    panel = json.loads((inputs / "contrasts.json").read_bytes())
    for key, case in panel["contrasts"].items():
        folder = inputs / key
        for name in ("counts", "samples"):
            if digest(folder / (name + ".tsv")) != case[name + "_sha256"]:
                raise ValueError("Input digest changed before fitting " + key)
        subprocess.run(
            [
                sys.executable,
                ROOT / "scripts/run_local.py",
                "--counts",
                folder / "counts.tsv",
                "--samples",
                folder / "samples.tsv",
                "--target",
                case["target"],
                "--reference",
                case["reference"],
                "--rscript",
                rscript,
                "--outdir",
                out / "fits" / key,
            ],
            check=True,
        )
        receipt = json.loads((out / "fits" / key / "report/run_manifest.json").read_bytes())
        if receipt["status"] != "fitted" or receipt["execution"]["fit_exit"] != 0:
            raise ValueError("An expected fitted receipt is missing for " + key)
        case["scientific_fingerprint"] = receipt["scientific_fingerprint_sha256"]
        case["results_sha256"] = receipt["results"]["de_results.tsv"]["sha256"]
    (out / "panel_manifest.json").write_text(
        json.dumps(panel, indent=2) + "\n", encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--rscript", default="Rscript")
    args = p.parse_args()
    try:
        build(args.archive.resolve(), args.out.resolve(), args.rscript)
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        p.exit(2, f"Culture panel stopped: {error}\n")
