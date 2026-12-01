"""Build an offline gene explorer and a full-precision ZIP from one verified run and its sensitivity fits."""

import argparse
import csv
from hashlib import sha256
import io
from itertools import combinations
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from analysis_tools import checked_bytes, disagreement, filter_sweep, hist_p, number, sample_relationships, score_truth
from annotate_genes import locked_mapping
from design_summary import summarize


FIELDS = ["gene", "symbol", "hgnc", "name", "mean", "lfc", "se", "p", "q", "edge", "edge_p", "edge_q",
          "voom", "voom_p", "voom_q", "counts", "omit", "truth"]


def data_rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE))


def keyed(data, key):
    rows = data_rows(data)
    result = {row[key]: row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Nonunique {key} in a verified table")
    return result


def readjson(path):
    return json.loads(path.read_bytes())


def archive_files(destination, files):
    with ZipFile(destination, "x") as archive:
        for name, data in sorted(files.items()):
            item = ZipInfo(name)
            item.compress_type = ZIP_DEFLATED
            item.create_system = 3
            item.external_attr = 0o100644 << 16
            archive.writestr(item, data)


def build(case, run, methods, influence, out, truth_path=None, hgnc_path=None):
    report = run / "report/run_manifest.json"
    manifest = readjson(report)
    if manifest["status"] != "fitted" or manifest["data_kind"] != case:
        raise ValueError("Choose the fitted case matching the supplied run.")
    method = readjson(methods / "method_manifest.json")
    dropped = readjson(influence / "influence_manifest.json")
    design = manifest["scientific_definition"]
    if (method["canonical_sha256"] != design["canonical_sha256"] or dropped["canonical_sha256"] != design["canonical_sha256"]
            or dropped["scientific_fingerprint_sha256"] != manifest["scientific_fingerprint_sha256"]
            or any(method["contrast"][k] != design["contrast"][k] for k in ("reference", "target"))
            or dropped["contrast"] != design["contrast"]):
        raise ValueError("Selected analyses have incompatible inputs, contrast or scientific fingerprint.")
    files = {"run_manifest.json": report.read_bytes(),
             "method_manifest.json": (methods / "method_manifest.json").read_bytes(),
             "influence_manifest.json": (influence / "influence_manifest.json").read_bytes()}
    for name in ("de_results.tsv", "pca_scores.tsv", "sample_qc.tsv", "fit_summary.json"):
        files[name] = checked_bytes(run / "fit" / name, manifest["results"][name]["sha256"])
    for directory, meta in ((methods, method), (influence, dropped)):
        for name, expected in meta["results_sha256"].items():
            files[name] = checked_bytes(directory / name, expected)
    files["design_audit.json"] = checked_bytes(run / "design/design_audit.json", manifest["design_audit"]["sha256"])
    files["samples.tsv"] = checked_bytes(run / "design/samples.tsv", design["canonical_sha256"]["samples"])
    raw = keyed(checked_bytes(run / "design/counts.tsv", design["canonical_sha256"]["counts"]), "gene_id")
    labels = locked_mapping(hgnc_path) if hgnc_path else {}
    truths = {}
    if truth_path is not None:
        expected = manifest["source_receipt"]["files_sha256"]["truth.tsv"]
        files["truth.tsv"] = checked_bytes(truth_path, expected)
        truths = {key: value["planted_direction"] for key, value in keyed(files["truth.tsv"], "gene_id").items()}
    ds, other, omissions = (keyed(files[name], "gene_id") for name in
                            ("de_results.tsv", "method_results.tsv", "refit_effects.tsv"))
    if set(ds) != set(other) or set(ds) != set(omissions) or not ds.keys() <= raw.keys():
        raise ValueError("Common feature mapping failed across methods or refits.")
    samples = data_rows(files["sample_qc.tsv"])
    pca, normalization = (keyed(files[name], "sample_id") for name in ("pca_scores.tsv", "normalization.tsv"))
    subject_order = [fit["omitted"] for fit in dropped["fits"]]
    for s in samples:
        sid = s["sample_id"]
        s.update(raw_library_size=int(s["raw_library_size"]), retained_library_size=int(s["retained_library_size"]),
                 size_factor=float(s["size_factor"]), pc1=number(pca[sid]["PC1"]), pc2=number(pca[sid]["PC2"]),
                 tmm_factor=float(normalization[sid]["tmm_factor"]),
                 effective_tmm_library_size=float(normalization[sid]["effective_library_size"]))
    sids = [s["sample_id"] for s in samples]
    if sids != [x["sample_id"] for x in data_rows(files["samples.tsv"])]:
        raise ValueError("Sample QC and registered canonical column order disagree.")
    raw_counts = {gene: [int(row[s]) for s in sids] for gene, row in raw.items()}
    correlations, pairs = sample_relationships([raw_counts[g] for g in ds], samples)
    genes, effects, pvalues, qvalues = [], [[], [], []], [[], [], []], [[], [], []]
    for gene, d in ds.items():
        e, o = other[gene], omissions[gene]
        columns = [number(d[k]) for k in ("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
        columns += [number(e[k]) for k in ("edger_log2fc", "edger_pvalue", "edger_fdr",
                                            "voom_log2fc", "voom_pvalue", "voom_fdr")]
        for idx, (fx, p, q) in enumerate(((columns[1], columns[3], columns[4]), columns[5:8], columns[8:11])):
            effects[idx].append(fx)
            pvalues[idx].append(p)
            qvalues[idx].append(q)
        genes.append([gene, *labels.get(gene, ("", "", "")), *columns, raw_counts[gene],
                      [number(o[k]) for k in subject_order], truths.get(gene)])
    method_names = ("DESeq2", "edgeR", "limma-voom")
    agreement = []
    for a, b in combinations(range(3), 2):
        agreement.append({"left": method_names[a], "right": method_names[b],
                          **disagreement(effects[a], effects[b], qvalues[a], qvalues[b])})
    summary = json.loads(files["fit_summary.json"])
    pack = {"schema_version": 1, "case": case, "fields": FIELDS, "genes": genes, "samples": samples,
            "subjects": subject_order, "fit": summary, "design": summarize(json.loads(files["design_audit.json"])),
            "audit": json.loads(files["design_audit.json"]),
            "pairs": pairs, "correlations": correlations, "filters": filter_sweep(raw_counts.values()),
            "agreement": agreement, "histograms": dict(zip(method_names, map(hist_p, pvalues))),
            "truth": {name: score_truth([truths[g] for g in ds], effects[i], qvalues[i])
                      for i, name in enumerate(method_names)} if truths else {},
            "method_receipt": method, "influence_receipt": dropped,
            "annotation": readjson(ROOT / "data/annotations/source.json") if hgnc_path else None,
            "annotated": sum(bool(labels.get(g)) for g in ds), "manifest": manifest,
            "precision": "Plots round labels for readability. Filtering uses the stored numerical values. The ZIP retains the original tables."}
    if hgnc_path:
        annotation_table = io.StringIO(newline="")
        writer = csv.writer(annotation_table, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "symbol", "hgnc_id", "name"])
        writer.writerows([g, *labels.get(g, ("", "", ""))] for g in ds)
        files["annotations.tsv"] = annotation_table.getvalue().encode("utf-8")
        files["annotation_source.json"] = (ROOT / "data/annotations/source.json").read_bytes()
    out.mkdir(exist_ok=True, parents=True)
    text = json.dumps(pack, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    with (out / f"data-{case}.js").open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(f'globalThis.CL_DATA ??= {{}};\nglobalThis.CL_DATA["{case}"]={text};\n')
    archive_files(out / f"{case}-tables.zip", files)
    print(f"Exported {len(genes)} measured features, {pack['annotated']} unique gene symbols and {len(files)} evidence files.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", choices=["airway", "parathyroid", "fixture"], required=True)
    for name in ("run", "methods", "influence", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--truth", type=Path)
    p.add_argument("--hgnc", type=Path)
    args = p.parse_args()
    try:
        build(args.case, args.run, args.methods, args.influence, args.out, args.truth, args.hgnc)
    except (OSError, ValueError, KeyError) as error:
        p.exit(2, f"Workbench export blocked: {error}\n")
