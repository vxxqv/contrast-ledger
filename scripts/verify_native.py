"""Reproduce the fixture through direct Python and R runs in a fresh directory."""

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic


ROOT = Path(__file__).resolve().parents[1]


def tables_in_reverse_order(source, target):
    target.mkdir()
    with (source / "counts.tsv").open(newline="", encoding="utf-8") as stream:
        counts = list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))
    columns = [0, *range(len(counts[0]) - 1, 0, -1)]
    with (target / "counts.tsv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerows([row[index] for index in columns] for row in (counts[0], *reversed(counts[1:])))
    with (source / "samples.tsv").open(newline="", encoding="utf-8") as stream:
        samples = list(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))
    with (target / "samples.tsv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerows((samples[0], *reversed(samples[1:])))


def signed_effects(path):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        return {row["gene_id"]: float(row["log2FoldChange"]) for row in rows if row["log2FoldChange"] != "NA"}


def verify(out, rscript):
    out.mkdir(parents=True, exist_ok=False)
    started = datetime.now(timezone.utc).isoformat()
    checks = []
    status = "failed"
    fixture = out / "fixture"

    def run(name, command, *, expect=0):
        log = out / f"{name}.log"
        start = monotonic()
        with log.open("xb") as sink:
            try:
                completed = subprocess.run(
                    [str(arg) for arg in command], cwd=ROOT, stdout=sink, stderr=subprocess.STDOUT,
                    timeout=360, check=False,
                )
                exit_code = completed.returncode
            except subprocess.TimeoutExpired:
                exit_code = 124
        checks.append({"check": name, "actual_exit": exit_code, "expected_exit": expect,
                       "elapsed_seconds": round(monotonic() - start, 3), "log": log.name})
        if exit_code != expect:
            raise RuntimeError(f"{name} exited {exit_code}, expected {expect}. See {log}")

    def local(name, folder, *, reference="control", target="treated", source=None, rejection=False):
        counts = folder / ("missing_pair_counts.tsv" if rejection else "counts.tsv")
        samples = folder / ("missing_pair_samples.tsv" if rejection else "samples.tsv")
        command = [sys.executable, ROOT / "scripts/run_local.py", "--counts", counts,
                   "--samples", samples, "--reference", reference, "--target", target,
                   "--outdir", out / name, "--rscript", rscript]
        if source:
            command += ["--source", source]
        if not rejection:
            command += ["--comparison-audit", out / "broken/design/design_audit.json"]
        run(name, command, expect=2 if rejection else 0)

    try:
        run("generate", [sys.executable, ROOT / "scripts/make_fixture.py", "--out", fixture])
        local("broken", fixture, rejection=True)
        if (out / "broken/fit.log").exists() or (out / "broken/fit").exists():
            raise RuntimeError("the rejected design reached the R stage")
        local("first", fixture, source=fixture / "source_receipt.json")
        local("repeat", fixture, source=fixture / "source_receipt.json")
        reordered = out / "reordered-input"
        tables_in_reverse_order(fixture, reordered)
        local("reordered", reordered)
        compare = [sys.executable, ROOT / "scripts/compare_runs.py", out / "first"]
        run("repeat-parity", [*compare, out / "repeat"])
        run("reordered-parity", [*compare, out / "reordered"])
        run("direct-baseline", [rscript, "--vanilla", ROOT / "tests/check_fit.R", fixture / "counts.tsv",
                                fixture / "samples.tsv", out / "first/fit/de_results.tsv",
                                "control", "treated", fixture / "truth.tsv"])
        local("reverse", fixture, reference="treated", target="control", source=fixture / "source_receipt.json")
        run("opposite-estimand", [*compare, out / "reverse"], expect=2)
        normal = signed_effects(out / "first/fit/de_results.tsv")
        reverse = signed_effects(out / "reverse/fit/de_results.tsv")
        if any(normal[name] * reverse[name] >= 0 for name in (f"fixture-{i:03d}" for i in range(1, 49))):
            raise RuntimeError("a planted effect did not change sign when the contrast was reversed")

        label_case = out / "label-roundtrip-input"
        label_case.mkdir()
        old_sample, new_sample = "pair-03-control", '"échantillon-β"'
        old_gene, new_gene = "fixture-001", '"gène-α"'
        counts_text = (fixture / "counts.tsv").read_text(encoding="utf-8")
        (label_case / "counts.tsv").write_text(
            counts_text.replace(old_sample, new_sample).replace(old_gene, new_gene),
            encoding="utf-8", newline="\n",
        )
        original_samples = (fixture / "samples.tsv").read_text(encoding="utf-8")
        changed_samples = original_samples.replace("\tpair-01\t", "\tvisit.A\t").replace("\tpair-02\t", "\tvisit-A\t")
        changed_samples = changed_samples.replace("\tcontrol\n", "\tphase.A\n").replace("\ttreated\n", "\tphase-A\n")
        changed_samples = changed_samples.replace(old_sample, new_sample).replace("\tpair-03\t", "\tسلسلة-α\t")
        (label_case / "samples.tsv").write_text(changed_samples, encoding="utf-8", newline="\n")
        local("label-roundtrip", label_case, reference="phase.A", target="phase-A")
        updated = signed_effects(out / "label-roundtrip/fit/de_results.tsv")
        updated[old_gene] = updated.pop(new_gene)
        if updated.keys() != normal.keys() or any(not math.isclose(updated[key], normal[key], rel_tol=1e-5, abs_tol=1e-6)
                                                  for key in normal):
            raise RuntimeError("renaming input labels changed the fitted effects")
        qc = (out / "label-roundtrip/fit/sample_qc.tsv").read_text(encoding="utf-8")
        if not all(label in qc for label in ("visit.A", "visit-A", new_sample, "سلسلة-α", "phase.A", "phase-A")):
            raise RuntimeError("sample QC did not preserve the original labels")

        tampered = out / "tampered-design"
        shutil.copytree(out / "first/design", tampered)
        path = tampered / "counts.tsv"
        rows = path.read_text(encoding="utf-8").splitlines()
        cells = rows[1].split("\t")
        cells[1] = str(int(cells[1]) + 1)
        rows[1] = "\t".join(cells)
        path.write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
        run("tampered-canonical", [rscript, "--vanilla", ROOT / "src/fit_deseq2.R",
                                   tampered, out / "tampered-fit"], expect=1)
        if (out / "tampered-fit").exists() or "failed SHA-256 verification" not in (
            out / "tampered-canonical.log"
        ).read_text(encoding="utf-8"):
            raise RuntimeError("the fitter did not reject the modified count bytes before fitting")
        status = "passed"
    finally:
        receipt = {"schema_version": 1, "execution": "native Python and R", "status": status,
                   "started_at_utc": started, "checks": checks}
        (out / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Verified native clean, repeated, reversed-input and direct fits. Evidence: {out / 'verification.json'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    rscript = shutil.which(args.rscript)
    if not rscript:
        parser.error("Rscript is unavailable. Install R 4.6 and DESeq2 1.54.0 or supply --rscript.")
    try:
        verify(args.out.resolve(), rscript)
    except (OSError, RuntimeError) as error:
        parser.exit(1, f"native verification failed: {error}\n")


if __name__ == "__main__":
    main()
