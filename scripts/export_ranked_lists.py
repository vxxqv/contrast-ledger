"""Export signed DESeq2 Wald statistics as traceable two-column lists for GSEA Preranked."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import re

from export_workbench import archive_files, keyed


def ranked(data):
    rows = keyed(data, "gene_id")
    values = []
    absent = 0
    for gene, row in rows.items():
        if not gene or any(ch.isspace() for ch in gene):
            raise ValueError("Ranked features require nonempty identifiers without whitespace.")
        value = row["stat"]
        if value in ("NA", "NaN", ""):
            absent += 1
            continue
        score = float(value)
        if not math.isfinite(score):
            raise ValueError("Unexpected nonfinite Wald statistic.")
        values.append((gene, score, value))
    if not values:
        raise ValueError("No genes have a finite statistic.")
    values.sort(key=lambda v: (-v[1], v[0]))
    freq = Counter(score for _, score, _ in values)
    output = "".join(f"{gene}\t{text}\n" for gene, _, text in values).encode()
    return output, {
        "rows": len(rows),
        "finite_scores": len(values),
        "missing_statistics": absent,
        "tie_groups": sum(x > 1 for x in freq.values()),
        "features_in_ties": sum(x for x in freq.values() if x > 1),
    }


def export(cases, out):
    files = {}
    receipts = {}
    for case, run in cases:
        if not re.fullmatch(r"[a-z0-9-]+", case) or case in receipts:
            raise ValueError("Choose a unique lowercase case name.")
        root = Path(run)
        manifest = json.loads((root / "report/run_manifest.json").read_bytes())
        path = root / "fit/de_results.tsv"
        data = path.read_bytes()
        checksum = sha256(data).hexdigest()
        if manifest["status"] != "fitted" or checksum != manifest["results"]["de_results.tsv"]["sha256"]:
            raise ValueError("Fit table differs from its scientific receipt.")
        definition = manifest["scientific_definition"]["contrast"]
        payload, details = ranked(data)
        files[case + ".rnk"] = payload
        receipts[case] = {
            **details,
            "contrast": definition,
            "statistic": "signed DESeq2 Wald statistic",
            "scientific_fingerprint": manifest["scientific_fingerprint_sha256"],
            "fit_table_sha256": checksum,
            "rnk_sha256": sha256(payload).hexdigest(),
        }
    files["manifest.json"] = (json.dumps(receipts, indent=2) + "\n").encode()
    files["README.txt"] = (
        "Tab-delimited native gene IDs and signed Wald statistics, highest first. No header. Stable gene ID resolves exact-score ties. "
        "The archive omits only missing statistics; a missing adjusted p-value does not remove a finite statistic. "
        "Choose a gene-set collection using the same identifier system. The seeded fixture contains generated feature IDs. "
        "No enrichment analysis is performed by this export.\nhttps://docs.gsea-msigdb.org/GSEA/Data_Formats/\n"
    ).encode()
    out.mkdir(parents=True, exist_ok=False)
    for name, body in files.items():
        (out / name).write_bytes(body)
    archive_files(out / "ranked-enrichment-inputs.zip", files)
    print(json.dumps({case: r["finite_scores"] for case, r in receipts.items()}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", action="append", nargs=2, required=True, metavar=("NAME", "FITTED_RUN"))
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        export(args.case, args.out)
    except (OSError, KeyError, ValueError) as err:
        p.exit(2, f"Rank export stopped: {err}\n")
