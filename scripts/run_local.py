"""Run the design, DESeq2 and report stages directly with Python and R."""

import argparse
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from report import WORKFLOW_FILES, project_revision, verify_canonical, write_report  # noqa: E402
from validate import validate  # noqa: E402


def run_fit(args, design_dir, fit_dir):
    executable = shutil.which(args.rscript)
    if executable is None:
        return 127, "Rscript is unavailable. Install R 4.6 and DESeq2 1.54.0 or specify --rscript."
    command = [executable, "--vanilla", str(ROOT / "src/fit_deseq2.R"), str(design_dir), str(fit_dir)]
    log_path = args.outdir / "fit.log"
    try:
        with log_path.open("xb") as log:
            completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                       timeout=args.fit_timeout, check=False)
    except subprocess.TimeoutExpired:
        return 124, f"The fit exceeded the {args.fit_timeout}-second limit. See fit.log."
    except OSError as error:
        return 127, str(error)
    if completed.returncode:
        return completed.returncode, f"Rscript exited with status {completed.returncode}. See fit.log."
    return 0, None


def run(args):
    args.outdir.mkdir(parents=True, exist_ok=False)
    design_dir = args.outdir / "design"
    fit_dir = args.outdir / "fit"
    audit = validate(args.counts, args.samples, args.reference, args.target, design_dir, args.source)
    fit_exit, fit_error = None, None
    if audit["status"] == "accepted" and not args.validate_only:
        verify_canonical(audit, design_dir)
        fit_exit, fit_error = run_fit(args, design_dir, fit_dir)
    manifest = write_report(
        design_dir / "design_audit.json", args.outdir / "report",
        fit_dir=fit_dir if fit_exit == 0 else None, comparison_audit=args.comparison_audit,
        revision=project_revision(ROOT), workflow_paths=[ROOT / item for item in WORKFLOW_FILES],
        fit_exit=fit_exit, fit_error=fit_error,
    )
    print(f"{manifest['status']}: {args.outdir / 'report/report.html'}")
    if fit_error:
        print(fit_error, file=sys.stderr)
    if audit["status"] == "rejected":
        return 2
    return 3 if fit_exit else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--comparison-audit", type=Path)
    parser.add_argument("--rscript", default="Rscript", help="Path to Rscript or its name on PATH.")
    parser.add_argument("--fit-timeout", type=int, default=300, help="Maximum seconds allowed for R.")
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    if args.fit_timeout <= 0:
        parser.error("--fit-timeout must be positive")
    try:
        return run(args)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(3, f"could not complete the run: {error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
