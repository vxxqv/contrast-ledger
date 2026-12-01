"""Compare the released nf-core object with its original featureCounts input, including its study design."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import Request, urlopen

from import_nfcore import ROOT, convert
from validate import write_json, write_tsv


def verified_asset(lock, root):
    path = root / lock["name"]
    if path.exists():
        raw = path.read_bytes()
    else:
        request = Request(lock["url"], headers={"User-Agent": "Contrast-Ledger/0.1 source-verification"})
        with urlopen(request, timeout=90) as stream:
            raw = stream.read(lock["bytes"] + 1)
    if len(raw) != lock["bytes"] or sha256(raw).hexdigest() != lock["sha256"]:
        raise ValueError("The upstream asset differs from its registered size or SHA-256: " + path.name)
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(raw)
    return path


def verify(cache, out, rscript):
    lock = json.loads((ROOT / "data/nfcore/source.json").read_bytes())
    cache.mkdir(exist_ok=True, parents=True)
    obj, original, samples = [verified_asset(f, cache) for f in lock["files"]]
    out.mkdir(exist_ok=False, parents=True)
    with samples.open(encoding="utf-8", newline="") as stream:
        metadata = list(csv.DictReader(stream, delimiter="\t"))
    mapping = out / "actual-source-map.tsv"
    write_tsv(mapping, ["upstream_sample", "sample_id", "subject_id", "condition"],
              ([r["Secondary Name"], r["Lab ID"], r["Source"], r["Condition treatment"]] for r in metadata))
    export = out / "import"
    status = convert(obj, lock["files"][0]["sha256"], mapping, export, "Control", "Treated", rscript)
    audit = json.loads((export / "design/design_audit.json").read_bytes())
    issue_codes = sorted({r["code"] for r in audit["issues"]})
    if status != 2 or "INCOMPLETE_PAIR" not in issue_codes or "SOURCE_RECEIPT_MISMATCH" in issue_codes:
        raise ValueError("Expected a valid count export and a rejected paired design for distinct animals.")
    with original.open(encoding="utf-8", newline="") as stream:
        native = csv.reader(stream, delimiter="\t")
        header = next(native)
        upstream = {r[0]: r[2:] for r in native}
    new_to_old = {r["Lab ID"]: r["Secondary Name"] for r in metadata}
    genes = fields = 0
    with (export / "counts.tsv").open(encoding="utf-8", newline="") as stream:
        emitted = csv.reader(stream, delimiter="\t")
        new_header = next(emitted)
        order = [header[2:].index(new_to_old[s]) for s in new_header[1:]]
        for gene, *counts in emitted:
            reference = upstream[gene]
            if counts != [reference[j] for j in order]:
                raise ValueError("Integer counts differ from the source for " + gene)
            genes += 1
            fields += len(counts)
    if genes != 31317 or len(order) != 24 or len(upstream) != 52636:
        raise ValueError("Unexpected dimensions for the registered upstream run.")
    result = {"schema_version": 1, "upstream_version": lock["version"], "revision": lock["revision"],
              "input_rows": len(upstream), "object_rows": genes, "samples": len(order),
              "integer_values_compared": fields, "integer_mismatches": 0, "distinct_source_animals": len(set(r["Source"] for r in metadata)),
              "paired_design_exit": status, "issue_codes": issue_codes, "fitted": False,
              "inputs_sha256": {f["name"]: f["sha256"] for f in lock["files"]}}
    write_json(out / "verification.json", result)
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(".cache/nfcore-2.0.0"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    verify(args.cache, args.out, args.rscript)
