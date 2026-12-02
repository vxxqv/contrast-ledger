"""Download and verify the pinned Bioconductor airway source archive."""

import argparse
from hashlib import md5, sha256
import json
from pathlib import Path
import tempfile
from urllib.request import Request, urlopen


SOURCE = Path(__file__).resolve().parents[1] / "data/airway/source.json"


def verify_archive(data, lock):
    if len(data) != lock["bytes"]:
        raise ValueError(f"expected {lock['bytes']} bytes for {lock['filename']}")
    if md5(data, usedforsecurity=False).hexdigest() != lock["md5"]:
        raise ValueError(f"Bioconductor MD5 mismatch for {lock['filename']}")
    if sha256(data).hexdigest() != lock["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {lock['filename']}")


def fetch(out, source=SOURCE):
    lock = json.loads(source.read_text(encoding="utf-8"))["archive"]
    out.mkdir(parents=True, exist_ok=True)
    target = out / lock["filename"]
    if target.exists():
        if not target.is_file() or target.stat().st_size != lock["bytes"]:
            raise ValueError(f"existing archive has an unexpected size or type: {target}")
        verify_archive(target.read_bytes(), lock)
        return target

    request = Request(lock["url"], headers={"User-Agent": "Contrast-Ledger/0.1.1"})
    with urlopen(request, timeout=45) as response:
        if not response.geturl().startswith("https://"):
            raise ValueError("archive download requires HTTPS")
        data = response.read(lock["bytes"] + 1)
    verify_archive(data, lock)
    with tempfile.NamedTemporaryFile(dir=out, prefix=".assay-", delete=False) as stream:
        staged = Path(stream.name)
        stream.write(data)
    try:
        staged.replace(target)
    finally:
        staged.unlink(missing_ok=True)
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=["airway", "parathyroid"], default="airway")
    parser.add_argument("--out", type=Path, help="defaults to .cache/<case>")
    args = parser.parse_args()
    try:
        target = fetch(args.out or Path(".cache") / args.case, SOURCE.parents[1] / args.case / "source.json")
    except (OSError, ValueError) as error:
        parser.exit(2, f"{args.case} archive unavailable or invalid: {error}\n")
    print(f"Verified {args.case} archive: {target}")


if __name__ == "__main__":
    main()
