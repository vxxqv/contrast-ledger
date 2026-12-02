"""Render a standalone paired-design report and an auditable run manifest."""

import argparse
from base64 import b64encode
import csv
from datetime import datetime, timezone
from decimal import Decimal
from hashlib import md5, sha256
from html import escape
import json
import math
from pathlib import Path
import platform
import re
import subprocess

from validate import file_record, write_json


VERSION = "0.1.1"
RESULT_FILES = ("de_results.tsv", "pca_scores.tsv", "sample_qc.tsv", "fit_summary.json", "session_info.txt")
WORKFLOW_FILES = ("main.nf", "nextflow.config", "modules/validate.nf", "modules/fit.nf", "modules/report.nf",
                  "containers/Dockerfile", "src/validate.py", "src/fit_deseq2.R", "src/report.py",
                  "scripts/run_local.py", "data/airway/source.json", "scripts/export_airway.R",
                  "scripts/export_parathyroid.R")

STYLE = """
:root{color-scheme:light;--page:#f3f5ef;--surface:#fff;--ink:#182b2a;--muted:#48605b;
--line:#d7e2da;--teal:#0b6f53;--mint:#dbeee1;--red:#a13923;--blush:#fff0e9;--night:#112f2f}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:16px/1.55 "Segoe UI",system-ui,sans-serif}
a{color:var(--teal);text-underline-offset:.18em}
a:focus-visible,summary:focus-visible{outline:3px solid #168264;outline-offset:4px}
.wrap{width:min(1120px,100% - 40px);margin-inline:auto}
header{background:var(--night);color:#fffdf4;padding:48px 0 35px}
header p{max-width:720px;margin:10px 0;color:#d0e4dc}
header p a{color:#c9fae2}
.kicker{font-size:.86rem;font-weight:700;letter-spacing:.09em;text-transform:uppercase;color:#bce9d6}
h1{font-weight:760;letter-spacing:-.048em;font-size:clamp(2.5rem,7vw,4.55rem);line-height:1.05;margin:8px 0}
nav{display:flex;flex-wrap:wrap;gap:10px 22px;margin-top:22px}
nav a{color:#c9fae2;font-weight:650}
.metrics{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:1px;padding:1px;background:var(--line);
border-radius:14px;overflow:hidden;margin:25px 0 34px}
.metrics>div{background:var(--surface);padding:15px 18px}
.metrics dt{font-size:.86rem;color:var(--muted);font-weight:660}
.metrics dd{margin:2px 0 0;font-weight:740;font-size:clamp(1.25rem,3.5vw,2rem);overflow-wrap:anywhere}
section{margin:33px 0}
h2{font-size:clamp(1.45rem,3vw,2.2rem);letter-spacing:-.025em;margin:0 0 8px;line-height:1.25}
h3{font-size:1.1rem;margin:0 0 4px}
p{margin:.5em 0 1em}
.lede{max-width:76ch;color:var(--muted)}
.grids{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%, 460px),1fr));gap:16px}
.card{padding:18px;background:var(--surface);border:1px solid var(--line);border-radius:14px;min-width:0}
.stamp{display:inline-block;border-radius:4px;padding:2px 7px;font-size:.8rem;font-weight:720;background:var(--mint);color:var(--teal)}
.bad{background:var(--blush);color:var(--red)}
.tabular{max-width:100%;overflow-x:auto}
.tabular:focus-visible{outline:3px solid #168264;outline-offset:2px}
table{width:100%;border-collapse:collapse;font-size:.92rem}
caption{text-align:left;padding:.3em 0 .6em;color:var(--muted);font-size:.9rem}
th,td{padding:8px 8px;text-align:left;border-bottom:1px solid var(--line);vertical-align:top;overflow-wrap:anywhere}
thead th{background:#ecf2ec;color:var(--ink);font-weight:700}
.num{font-variant-numeric:tabular-nums;text-align:right;white-space:nowrap}
.failure{background:#fff5f0}
.pair-table th:first-child,.pair-table td:last-child,.pair-table th:last-child{white-space:nowrap;overflow-wrap:normal}
.pair-table th:first-child{width:15%}
.pca{margin:0 0 17px;max-width:800px}
.pca img{display:block;width:100%;height:auto}
.pca figcaption{font-size:.9rem;color:var(--muted);margin-top:.35rem}
code{font: .88em Consolas,"Courier New",monospace;overflow-wrap:anywhere}
.note{font-size:.91rem;color:var(--muted)}
details{margin:12px 0}summary{cursor:pointer;font-weight:650}
pre{margin:12px 0;max-height:29rem;white-space:pre-wrap;overflow-wrap:anywhere;overflow:auto;background:#f0f4ef;padding:14px}
ul{padding-left:20px}
footer{border-top:1px solid var(--line);padding:21px 0 35px;margin-top:35px;color:var(--muted);font-size:.88rem}
@media(max-width:540px){.wrap{width:calc(100% - 24px)}header{padding:32px 0 22px}
.card{padding:12px}.metrics>div{padding:9px}.metrics dt{font-size:.75rem}.metrics dd{font-size:1.22rem}
th,td{padding:7px 5px}.grids{gap:10px}}
@media print{body{background:white}header{background:white;color:var(--ink);padding:12px 0}
header p,header a,.kicker{color:var(--ink)}.wrap{width:100%}.card{break-inside:avoid}nav{display:none}}
"""


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def hash_value(data):
    payload = json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return sha256(payload.encode("utf-8")).hexdigest()


def project_revision(root):
    if not (root / ".git").exists():
        return None
    try:
        reply = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], text=True, check=True,
                               capture_output=True, timeout=4)
        return reply.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None


def verify_canonical(audit, root):
    canonical = audit["canonical_inputs"]
    if audit["status"] == "accepted":
        for name in ("counts", "samples"):
            if file_record(root / f"{name}.tsv") != canonical[name]:
                raise ValueError(f"canonical {name} changed after design validation")
    elif canonical is not None:
        raise ValueError("a rejected audit cannot carry canonical result inputs")


def manifest_for(audit, audit_path, fit_dir, runner, revision, workflow_paths,
                 image, nextflow_version, fit_exit, fit_error, companion_path):
    if revision and not re.fullmatch(r"[0-9a-f]{40}(?:[0-9a-f]{24})?", revision):
        raise ValueError("workflow revision must be a complete Git commit ID")
    verify_canonical(audit, audit_path.parent)
    source = audit["source"] or {}
    fit = None
    results = {}
    if fit_dir:
        if audit["status"] != "accepted" or fit_exit not in (None, 0):
            raise ValueError("the report requires an accepted design and a successful fit to present results")
        fit = load_json(fit_dir / "fit_summary.json")
        contrast = audit["contrast"]
        if (fit["status"] != "fitted" or
                fit["contrast"] != ["condition", contrast["target"], contrast["reference"]] or
                fit["feature_counts"]["raw"] != audit["dimensions"]["features_in_counts"]):
            raise ValueError("fit summary disagrees with the design audit")
        for table in ("counts", "samples"):
            if "canonical_sha256" in fit:
                observed = fit["canonical_sha256"][table]
                expected = audit["canonical_inputs"][table]["sha256"]
            else:
                observed = fit["canonical_md5"][table]
                canonical = audit_path.parent / f"{table}.tsv"
                expected = md5(canonical.read_bytes(), usedforsecurity=False).hexdigest()
            if observed != expected:
                raise ValueError(f"the fit was produced with different canonical {table}")
        results = {name: file_record(fit_dir / name) for name in RESULT_FILES}
        if fit["pca"].get("image") == "pca_scores.png":
            results["pca_scores.png"] = file_record(fit_dir / "pca_scores.png")

    definition = None
    if audit["status"] == "accepted":
        definition = {
            "canonical_sha256": {table: entry["sha256"] for table, entry in audit["canonical_inputs"].items()},
            "contrast": audit["contrast"],
            "model": fit["model"] if fit else None,
            "settings": fit["settings"] if fit else None,
        }
    workflow_files = {path.name: file_record(path)["sha256"] for path in workflow_paths}
    if len(workflow_files) != len(workflow_paths):
        raise ValueError("workflow snapshot contains duplicate filenames")
    status = ("design_rejected" if audit["status"] == "rejected" else "fitted" if fit
              else "fit_failed" if fit_exit else "validated_only")
    manifest = {
        "schema_version": 1,
        "software": {"name": "Contrast Ledger", "version": VERSION},
        "status": status,
        "data_kind": source.get("kind", "provided"),
        "source_receipt": audit["source"],
        "raw_inputs": audit["inputs"],
        "design_audit": file_record(audit_path),
        "rejected_example_audit": file_record(companion_path) if companion_path else None,
        "scientific_definition": definition,
        "scientific_fingerprint_sha256": hash_value(definition) if definition is not None else None,
        "results": results,
        "execution": {
            "runner": runner, "workflow_revision": revision or None,
            "workflow_source_sha256": hash_value(workflow_files) if workflow_files else None,
            "workflow_files": workflow_files, "image": image or None, "nextflow_version": nextflow_version or None,
            "python": platform.python_version(), "platform": platform.platform(),
            "fit_exit": 0 if fit else fit_exit, "fit_error": fit_error,
            "fit_runtime": fit["runtime"] if fit else None,
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        },
    }
    return manifest, fit


def e(value):
    return escape(str(value), quote=True)


def integer(value):
    return f"{value:,}"


def number(value, spec=".3g"):
    try:
        converted = float(value)
    except (TypeError, ValueError):
        return "NA"
    return format(converted, spec) if math.isfinite(converted) else "NA"


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def pair_card(audit, label, prefix):
    is_rejected = audit["status"] == "rejected"
    heading = audit["contrast"]
    rows = []
    subjects = {}
    for index, item in enumerate(audit["pair_grid"], start=1):
        subject = item["subject_id"]
        row_id = f"{prefix}-{index}"
        subjects[subject] = row_id
        ref = "<br>".join(f"<code>{e(value)}</code>" for value in item["reference_sample_ids"])
        target = "<br>".join(f"<code>{e(value)}</code>" for value in item["target_sample_ids"])
        row_style = ' class="failure"' if item["status"] != "complete" else ""
        rows.append(f'<tr id="{row_id}"{row_style}><th scope="row">{e(subject)}</th>'
                    f'<td>{ref or "Missing"}</td><td>{target or "Missing"}</td><td>{e(item["status"])}</td></tr>')
    diagnoses = []
    for issue in audit["issues"]:
        link = subjects.get(issue.get("subject_id"))
        subject_link = f' <a href="#{link}">View pair</a>' if link else ""
        diagnoses.append(f'<li><code>{e(issue["code"])}</code> {e(issue["message"])}{subject_link}</li>')
    if audit["suppressed_issue_count"]:
        diagnoses.append(f'<li>{integer(audit["suppressed_issue_count"])} additional issues omitted.</li>')
    differences = audit["sample_alignment"]
    only = []
    for key, title in (("counts_only", "Only in counts"), ("sheet_only", "Only in the sample sheet")):
        if differences[key]:
            only.append(f'<p class="note">{e(title)} · {e(", ".join(differences[key]))}</p>')
    issues = "<ul>" + "".join(diagnoses) + "</ul>" if diagnoses else ""
    return (
        f'<article class="card"><h3>{e(label)}</h3><span class="stamp{" bad" if is_rejected else ""}">'
        f'{e(audit["status"].capitalize())}</span><div class="tabular"><table class="pair-table">'
        f'<caption>{integer(audit["dimensions"]["complete_pairs"])} complete pairs</caption>'
        f'<thead><tr><th scope="col">Subject</th><th scope="col">{e(heading["reference"])}</th>'
        f'<th scope="col">{e(heading["target"])}</th><th scope="col">Pair</th></tr></thead>'
        f'<tbody>{"".join(rows)}</tbody></table></div>{"".join(only)}{issues}</article>'
    )


def fit_sections(fit, fit_dir):
    counts = fit["feature_counts"]
    alpha = fit["settings"]["alpha"]
    top = [row for row in read_rows(fit_dir / "de_results.tsv") if row["padj"] != "NA"]
    top.sort(key=lambda row: (float(row["padj"]), float(row["pvalue"]), -abs(float(row["log2FoldChange"])), row["gene_id"]))
    table = "".join(f'<tr><th scope="row"><code>{e(row["gene_id"])}</code></th>'
                    f'<td class="num">{number(row["log2FoldChange"], "+.3f")}</td>'
                    f'<td class="num">{number(row["baseMean"], ",.1f")}</td>'
                    f'<td class="num">{number(row["padj"])}</td></tr>' for row in top[:12])
    if not table:
        table = '<tr><td colspan="4">No retained genes had an adjusted p-value.</td></tr>'
    scores = {row["sample_id"]: row for row in read_rows(fit_dir / "pca_scores.tsv")}
    sample_rows = "".join(
        f'<tr><th scope="row"><code>{e(row["sample_id"])}</code></th><td>{e(row["condition"])}</td>'
        f'<td class="num">{integer(int(Decimal(row["raw_library_size"])))}</td>'
        f'<td class="num">{number(row["size_factor"], ".3f")}</td>'
        f'<td class="num">{number(scores[row["sample_id"]]["PC1"], "+.2f")}</td>'
        f'<td class="num">{number(scores[row["sample_id"]]["PC2"], "+.2f")}</td></tr>'
        for row in read_rows(fit_dir / "sample_qc.tsv")
    )
    rank = fit["model"]
    var = fit["pca"]["variance_percent"]
    count_filter = fit["settings"]["count_filter"]
    figure = ""
    if fit["pca"].get("image") == "pca_scores.png":
        with (fit_dir / "pca_scores.png").open("rb") as plot:
            png = plot.read(1_048_577)
        if not png.startswith(b"\x89PNG\r\n\x1a\n") or len(png) > 1_048_576:
            raise ValueError("invalid or oversized PCA image")
        image = b64encode(png).decode("ascii")
        figure = (
            '<figure class="pca"><img width="950" height="560" alt="PC1 and PC2 sample scores. '
            'A line connects the reference and target samples for each subject." '
            f'src="data:image/png;base64,{image}"><figcaption>Open points show {e(fit["contrast"][2])}. '
            f'Filled points show {e(fit["contrast"][1])}. Lines connect matched samples.</figcaption></figure>'
        )
    return (
        '<section id="fit"><h2>Paired DESeq2 fit</h2>'
        f'<p class="lede">Model <code>{e(rank["formula"])}</code> · matrix rank '
        f'{rank["rank"]}/{rank["matrix_columns"]} · {rank["residual_df"]} residual degrees of freedom.</p>'
        f'<div class="card"><p>{integer(counts["retained"])} of {integer(counts["raw"])} genes had at least '
        f'{count_filter["min_count"]} counts in at least {count_filter["min_samples"]} samples. '
        f'{integer(counts["padj_at_or_below_alpha"])} had BH-adjusted p ≤ {alpha:g}. '
        f'{integer(counts["missing_padj"])} retained genes have an adjusted p-value recorded as NA.</p>'
        '<div class="tabular" role="region" aria-label="Ranked gene effects" tabindex="0"><table>'
        '<caption>First 12 genes by adjusted p-value, p-value and absolute effect</caption>'
        '<thead><tr><th scope="col">Gene ID</th><th class="num" scope="col">log₂ fold change</th>'
        '<th class="num" scope="col">Base mean</th><th class="num" scope="col">Adjusted p</th>'
        f'</tr></thead><tbody>{table}</tbody></table></div></div></section>'
        f'<section id="qc"><h2>Sample QC</h2><div class="card">{figure}'
        '<div class="tabular" role="region" aria-label="Sample QC scores" tabindex="0"><table>'
        f'<caption>Principal component scores from {integer(fit["pca"]["features"])} variable genes. '
        f'PC1 explains {number(var[0], ".1f")}%, PC2 explains {number(var[1], ".1f")}%.'
        '</caption><thead><tr><th scope="col">Sample</th><th scope="col">Condition</th>'
        '<th class="num" scope="col">Raw gene counts</th><th class="num" scope="col">Size factor</th>'
        f'<th class="num" scope="col">PC1</th><th class="num" scope="col">PC2</th></tr></thead>'
        f'<tbody>{sample_rows}</tbody></table></div></div></section>'
    )


def download_json(filename, label, content):
    encoded = b64encode(content).decode("ascii")
    return (f'<a download="{e(filename)}" href="data:application/json;base64,{encoded}">'
            f'{e(label)}</a>')


def render_html(audit, companion, manifest, fit, fit_dir, downloads):
    source = audit["source"] or {}
    kind = source.get("kind", "provided")
    badges = {"fixture": "Synthetic paired-count fixture", "airway": "Public airway RNA-seq · GSE52778",
              "parathyroid": "Public parathyroid RNA-seq · GSE37211",
              "nfcore_differentialabundance": "nf-core/differentialabundance 2.0.0 · original counts",
              "provided": "Paired-count input"}
    brief = {
        "fitted": "The design passed and the paired contrast was fitted.",
        "design_rejected": "The design was rejected before fitting.",
        "validated_only": "The paired design passed structural validation. The fit has yet to run.",
        "fit_failed": "The design passed structural validation. The fit stopped with an error.",
    }[manifest["status"]]
    insight = ("Counts and effects here are simulated." if kind == "fixture" else
               "The experimental unit is the airway smooth-muscle cell line."
               if kind == "airway" else "Each patient contributes one control and one DPN-treated culture at 48 hours."
               if kind == "parathyroid" else "The receipt records the input and execution scope.")
    source_link = (' <a href="https://bioconductor.org/packages/3.24/data/experiment/html/airway.html">'
                   'Bioconductor airway source</a>.' if kind == "airway" else "")
    if kind == "parathyroid":
        source_link = ' <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37211">GEO study GSE37211</a>.'
    cards = pair_card(audit, "Submitted design", "submitted-pair")
    if companion is not None:
        cards += pair_card(companion, "Controlled missing-pair example", "rejected-pair")
    contrast = audit["contrast"]
    runner = manifest["execution"]["runner"]
    runner_label = "Nextflow" if runner == "nextflow" else "Direct Python and R"
    fit_error = manifest["execution"]["fit_error"]
    error_note = f'<p class="note">Fit error · {e(fit_error)}</p>' if fit_error else ""
    links = ('<a href="#design">Design</a>' +
             ('<a href="#fit">DESeq2 fit</a><a href="#qc">Sample QC</a>' if fit else "") +
             '<a href="#receipt">Run receipt</a>')
    receipt = e(json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False))
    return (
        '<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f'<title>Contrast Ledger — {e(badges[kind])}</title><style>{STYLE}</style></head><body>'
        f'<header><div class="wrap"><p class="kicker">{e(badges[kind])}</p><h1>Contrast Ledger</h1>'
        f'<p>{brief} {insight}{source_link}</p><nav aria-label="Report sections">{links}</nav></div></header>'
        '<main class="wrap"><dl class="metrics">'
        f'<div><dt>Complete pairs</dt><dd>{integer(audit["dimensions"]["complete_pairs"])}</dd></div>'
        f'<div><dt>Count-table samples</dt><dd>{integer(audit["dimensions"]["samples_in_counts"])}</dd></div>'
        f'<div><dt>Direction</dt><dd>{e(contrast["target"])} − {e(contrast["reference"])}</dd></div></dl>'
        '<section id="design"><h2>Pairing grid</h2>'
        '<p class="lede">Each subject needs one sample in each condition. The validator aligns the matrix by sample ID.</p>'
        f'<div class="grids">{cards}</div></section>{fit_sections(fit, fit_dir) if fit else ""}'
        f'<section id="receipt"><h2>Run receipt</h2><div class="card"><p>Executed via {runner_label}.</p>{error_note}'
        f'<ul>{"".join(f"<li>{link}</li>" for link in downloads)}</ul>'
        '<details><summary>Sources, settings, digests and runtime</summary>'
        f'<pre>{receipt}</pre></details></div></section></main>'
        f'<footer><div class="wrap">Contrast Ledger v{VERSION} · Counts, paired design and reproducibility</div></footer>'
        '</body></html>\n'
    )


def write_report(audit_path, out, *, fit_dir=None, comparison_audit=None, runner="native",
                 revision=None, workflow_paths=(), image=None, nextflow_version=None,
                 fit_exit=None, fit_error=None):
    audit = load_json(audit_path)
    companion = load_json(comparison_audit) if comparison_audit else None
    if companion is not None and companion["status"] != "rejected":
        raise ValueError("the comparison audit must show a rejected design")
    manifest, fit = manifest_for(audit, audit_path, fit_dir, runner, revision, workflow_paths,
                                 image, nextflow_version, fit_exit, fit_error, comparison_audit)
    receipt_bytes = (json.dumps(manifest, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")
    downloads = [
        download_json("run_manifest.json", "Download run manifest (JSON)", receipt_bytes),
        download_json("design_audit.json", "Download submitted design audit (JSON)", audit_path.read_bytes()),
    ]
    if companion is not None:
        downloads.append(download_json("rejected_design_audit.json", "Download example rejection (JSON)",
                                       comparison_audit.read_bytes()))
    html = render_html(audit, companion, manifest, fit, fit_dir, downloads)
    out.mkdir(parents=True, exist_ok=False)
    (out / "report.html").write_text(html, encoding="utf-8", newline="\n")
    write_json(out / "run_manifest.json", manifest)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--fit-dir", type=Path)
    parser.add_argument("--comparison-audit", type=Path)
    parser.add_argument("--runner", choices=("native", "nextflow"), default="native")
    parser.add_argument("--revision")
    parser.add_argument("--workflow-dir", type=Path)
    parser.add_argument("--image")
    parser.add_argument("--nextflow-version")
    args = parser.parse_args()
    if args.workflow_dir:
        workflow_paths = sorted(path for path in args.workflow_dir.iterdir() if path.is_file())
    else:
        root = Path(__file__).resolve().parents[1]
        workflow_paths = [root / name for name in WORKFLOW_FILES if (root / name).is_file()]
    try:
        manifest = write_report(
            args.audit, args.out, fit_dir=args.fit_dir, comparison_audit=args.comparison_audit,
            runner=args.runner, revision=args.revision, workflow_paths=workflow_paths,
            image=args.image, nextflow_version=args.nextflow_version,
        )
    except (OSError, ValueError, KeyError) as error:
        parser.exit(3, f"could not render the report: {error}\n")
    print(f"Report {manifest['status']}: {args.out / 'report.html'}")


if __name__ == "__main__":
    main()
