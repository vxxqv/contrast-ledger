"""Join exact, unique approved HGNC identifiers to a table of original Ensembl IDs."""

import argparse
from collections import defaultdict
import csv
from hashlib import md5, sha256
import io
import json
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]


def mapping(data):
    by_id = defaultdict(list)
    for row in csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"):
        key = row["ensembl_gene_id"]
        if key and row["status"] == "Approved":
            by_id[key].append((row["symbol"], row["hgnc_id"], row["name"]))
    return {key: matches[0] for key, matches in by_id.items() if len(matches) == 1}


def locked_mapping(path, fetch=False):
    source = json.loads((ROOT / "data/annotations/source.json").read_bytes())
    if path.exists():
        data = path.read_bytes()
    elif fetch:
        with urlopen(source["download"], timeout=60) as response:
            data = response.read(source["bytes"] + 1)
    else:
        raise ValueError("Supply the registered HGNC file or use --fetch.")
    if (len(data) != source["bytes"] or sha256(data).hexdigest() != source["sha256"] or
            md5(data, usedforsecurity=False).hexdigest() != source["md5"]):
        raise ValueError("HGNC file does not match the registered version.")
    if fetch and not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(data)
    return mapping(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genes", type=Path, help="TSV with gene_id")
    parser.add_argument("--hgnc", type=Path, default=Path(".cache/hgnc-complete-set.tsv"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    mapped = locked_mapping(args.hgnc, args.fetch)
    with args.genes.open(encoding="utf-8", newline="") as src, args.out.open("x", encoding="utf-8", newline="") as sink:
        reader = csv.DictReader(src, delimiter="\t", quoting=csv.QUOTE_NONE)
        writer = csv.writer(sink, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "symbol", "hgnc_id", "name"])
        for row in reader:
            gene = row["gene_id"]
            writer.writerow([gene, *mapped.get(gene, ("", "", ""))])
