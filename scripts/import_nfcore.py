"""Import original counts from the tested nf-core/differentialabundance 2.0.0 DESeqDataSet layout."""

import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from validate import validate


def convert(object_path, digest, mapping, out, reference, target, rscript):
    if out.exists():
        raise ValueError("Choose a fresh output directory.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".ledger-import-") as folder:
        stage = Path(folder) / "stage"
        command = [rscript, "--vanilla", str(ROOT / "src/adapters/export_nfcore.R"),
                   str(object_path.resolve()), digest, str(mapping.resolve()), str(stage)]
        completed = subprocess.run(command, check=False, timeout=240)
        if completed.returncode:
            raise ValueError("The object or identity mapping failed the adapter checks.")
        audit = validate(stage / "counts.tsv", stage / "samples.tsv", reference, target, stage / "design",
                         stage / "source_receipt.json")
        if out.exists():
            raise ValueError("The destination was created during import.")
        stage.rename(out)
    print(f"{audit['status']}: {out / 'design/design_audit.json'}")
    return 0 if audit["status"] == "accepted" else 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", required=True, choices=["2.0.0"], help="Upstream pipeline version")
    parser.add_argument("--r-object", type=Path, required=True)
    parser.add_argument("--sha256", required=True, help="Verified digest of the original object")
    parser.add_argument("--map", type=Path, required=True, help="Explicit sample, subject and condition mapping")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    try:
        raise SystemExit(convert(args.r_object, args.sha256, args.map, args.out, args.reference, args.target, args.rscript))
    except (OSError, ValueError, subprocess.TimeoutExpired) as err:
        parser.exit(2, f"Import stopped: {err}\n")
