"""Test over-representation in an explicit measured-gene universe using one-sided hypergeometric tails."""

import argparse
import csv
from collections import defaultdict
import math
from pathlib import Path
from analysis_tools import number


def hypergeom_tail(n, successes, size, hits):
    if not (0 <= successes <= n and 0 <= size <= n and 0 <= hits <= min(successes, size)):
        raise ValueError("Invalid urn counts.")
    low, high = max(0, size - n + successes), min(size, successes)
    if hits <= low:
        return 1.0
    def choose(a, b):
        return math.lgamma(a + 1) - math.lgamma(b + 1) - math.lgamma(a - b + 1)
    log_term = choose(successes, hits) + choose(n - successes, size - hits) - choose(n, size)
    logs = [log_term]
    for k in range(hits, high):
        log_term += math.log(successes - k) + math.log(size - k) - math.log(k + 1) - math.log(n - successes - size + k + 1)
        logs.append(log_term)
    peak = max(logs)
    return min(1., math.exp(peak) * math.fsum(math.exp(v - peak) for v in logs))


def bh(values):
    if any(not math.isfinite(v) or not 0 <= v <= 1 for v in values):
        raise ValueError("Expected finite p-values between zero and one.")
    order = sorted(range(len(values)), key=values.__getitem__)
    result, prev = [1.] * len(values), 1.
    for rank in range(len(order), 0, -1):
        i = order[rank-1]
        prev = min(prev, len(values) * values[i] / rank)
        result[i] = prev
    return result


def analyze(universe, selected, groups, minimum=1, maximum=None):
    if not universe or not selected <= universe or minimum < 1 or (maximum is not None and maximum < minimum):
        raise ValueError("Invalid tested background, selected genes or size range.")
    n, k, output = len(universe), len(selected), []
    for name, ids in groups.items():
        matched = ids & universe
        if not minimum <= len(matched) <= (n if maximum is None else maximum):
            continue
        common = matched & selected
        expected = len(matched) * k / n
        output.append({"set": name, "universe": n, "all_selected": k, "supplied": len(ids), "in_universe": len(matched),
                       "unmatched": len(ids) - len(matched), "hits": len(common), "expected": expected,
                       "fold_enrichment": len(common)/expected if expected else None,
                       "pvalue": hypergeom_tail(n, k, len(matched), len(common)), "members": sorted(common)})
    for row, q in zip(output, bh([r["pvalue"] for r in output])):
        row["adjusted_p"] = q
    return sorted(output, key=lambda row: (row["adjusted_p"], row["pvalue"], row["set"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True, type=Path, help="native DESeq2 de_results.tsv")
    parser.add_argument("--sets", required=True, type=Path, help="TSV with columns set and gene_id")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--alpha", type=float, default=.05)
    parser.add_argument("--min-effect", type=float, default=0.)
    parser.add_argument("--direction", choices=["any", "up", "down"], default="any")
    parser.add_argument("--minimum-size", type=int, default=1)
    args = parser.parse_args()
    if not 0 <= args.alpha <= 1 or not math.isfinite(args.min_effect) or args.min_effect < 0:
        parser.error("Invalid discovery thresholds.")
    universe, selected, seen, groups = set(), set(), set(), defaultdict(set)
    with args.results.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t", quoting=csv.QUOTE_NONE):
            gene = row["gene_id"]
            if not gene or gene in seen:
                parser.error("Duplicate or empty feature identifier.")
            seen.add(gene)
            effect, q = number(row["log2FoldChange"]), number(row["padj"])
            if q is None or effect is None:
                continue
            if not 0 <= q <= 1:
                parser.error("Invalid adjusted p-value.")
            universe.add(gene)
            if q <= args.alpha and abs(effect) >= args.min_effect and (args.direction == "any" or
                    (args.direction == "up" and effect > 0) or (args.direction == "down" and effect < 0)):
                selected.add(gene)
    with args.sets.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t", quoting=csv.QUOTE_NONE):
            if not row["set"] or not row["gene_id"]:
                parser.error("Empty set or gene identifier.")
            groups[row["set"]].add(row["gene_id"])
    results = analyze(universe, selected, groups, args.minimum_size)
    fields = ["set", "universe", "all_selected", "supplied", "in_universe", "unmatched", "hits", "expected",
              "fold_enrichment", "pvalue", "adjusted_p", "members"]
    with args.out.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in results:
            writer.writerow({**row, "members": "|".join(row["members"])})


if __name__ == "__main__":
    main()
