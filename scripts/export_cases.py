"""Assemble verified design examples, run comparisons and seeded benchmark results for the browser."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from analysis_tools import compare_definitions
from compare_runs import compare, read_manifest


def build(cases, fixture, benchmark, patch, out, pair_signal=None):
    contrasts = []
    for right, label in (("repeat", "Repeat fit"), ("reordered", "Reversed input order"), ("reverse", "Reversed contrast")):
        left_dir, right_dir = fixture / "first", fixture / right
        delta = compare_definitions(read_manifest(left_dir), read_manifest(right_dir))
        result = compare(left_dir, right_dir) if delta["comparable"] else None
        contrasts.append({"id": right, "label": label, "definition": delta, "analysis": result})
    # This is a recorded cross-runtime sensitivity observation. Keep its original non-equivalence result.
    patch_run = json.loads(patch.read_bytes())
    if patch_run["status"] != "different":
        raise ValueError("expected the recorded cross-patch comparison")
    contrasts.append({"id": "patch", "label": "R patch versions", "definition": None, "analysis": patch_run})
    design = json.loads(cases.read_bytes())
    experiments = json.loads(benchmark.read_bytes())
    if len(design["cases"]) != 12 or experiments["data_kind"] != "seeded_benchmark":
        raise ValueError("invalid example or benchmark registry")
    payload = {"cases": design["cases"], "benchmark": experiments, "comparisons": contrasts}
    if pair_signal:
        signal = json.loads(pair_signal.read_bytes())
        scenario = next(row for row in experiments["scenarios"] if row["case"] == "pair-specific")
        if (signal["truth_sha256"] != scenario["truth_sha256"] or signal["seed"] != scenario["seed"] or
                len(signal["fits"]) != 4 or signal["data_kind"] != "seeded_benchmark"):
            raise ValueError("The pair-specific verification differs from the registered benchmark.")
        payload["pair_signal"] = signal
    value = json.dumps(payload, separators=(",", ":"), ensure_ascii=True, allow_nan=False).replace("<", "\\u003c")
    with out.open("x", encoding="utf-8", newline="\n") as sink:
        sink.write("globalThis.CL_EXAMPLES=" + value + ";\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("cases", "fixture", "benchmark", "patch", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--pair-signal", type=Path, help="Measured planted-pair deletion receipt")
    args = parser.parse_args()
    build(args.cases, args.fixture, args.benchmark, args.patch, args.out, args.pair_signal)
