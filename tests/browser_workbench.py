"""Exercise the shipped workbench in Chromium with all network access disabled."""

import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[1]
SITE = (ROOT / "web/index.html").as_uri()


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def open_route(page, name, heading):
    page.goto(SITE + "#" + name, wait_until="load")
    expect(page.get_by_role("heading", level=1)).to_have_text(heading)
    check(page.evaluate("document.documentElement.scrollWidth <= innerWidth + 1"), "Page overflow: " + name)


def file_input(name, body):
    return {"name": name, "mimeType": "application/octet-stream", "buffer": body}


def download(page, selector, destination):
    with page.expect_download() as prompt:
        page.locator(selector).click()
    value = prompt.value
    path = destination / value.suggested_filename
    value.save_as(path)
    return path

ROUTES = {
    "overview": "The airway contrast", "design": "Design debugger", "expression": "Gene explorer",
    "diagnostics": "Fit diagnostics", "samples": "Sample structure", "methods": "Method agreement",
    "families": "Gene-set tests", "intersections": "Discovery sets", "intervals": "Effect intervals",
    "influence": "Pair influence", "signs": "Exact sign flips",
    "variation": "Variance components", "relations": "Gene relationships", "compare": "Run comparison",
    "benchmarks": "Benchmarks", "downloads": "Evidence & exports",
    "composition": "Library composition", "heatmap": "Gene panel heatmap", "atlas": "Cross-study atlas",
    "scales": "Normalization sensitivity", "switches": "Signed method changes",
    "matching": "Pairing similarity",
    "stability": "Refit discovery stability",
    "ranks": "Cross-study rank overlap",
    "cultures": "Culture study design", "treatment": "Treatment effect profiles",
    "treatmentpanel": "Treatment gene panels",
}


def exercise(page, tmp):
    open_route(page, "overview", ROUTES["overview"])
    page.locator("#dataset").select_option("fixture")
    expect(page.get_by_role("heading", level=1)).to_have_text("The seeded contrast")
    open_route(page, "design", ROUTES["design"])
    page.locator('[data-setting="designCase"]').select_option("missing")
    expect(page.locator("#workspace")).to_contain_text("INCOMPLETE_PAIR")
    page.locator("[data-compare-repair]").click()
    expect(page.locator('[data-setting="designCase"]')).to_have_value("complete")
    page.locator("#preview-design").click()
    expect(page.locator("#design-output")).to_contain_text("accepted", ignore_case=True)
    text = page.locator("#sheet-input").input_value()
    page.locator("#sheet-input").fill(text + text.splitlines()[1] + "\n")
    page.locator("#preview-design").click()
    expect(page.locator("#design-output")).to_contain_text("DUPLICATE_SAMPLE_ID")
    selected = download(page, '[data-export="audit"]', tmp)
    check(json.loads(selected.read_bytes())["status"] == "accepted", "The selected recorded grid changed after editing")
    open_route(page, "expression", ROUTES["expression"])
    page.locator("#gene-search").fill("fixture-024")
    page.locator("#gene-search").press("Enter")
    exported = download(page, '[data-export="gene"]', tmp).read_text(encoding="utf-8").splitlines()
    check(len(exported) == 2 and exported[1].split("\t")[0] == "fixture-024", "Gene export differs")
    open_route(page, "signs", ROUTES["signs"])
    expect(page.locator("#workspace")).to_contain_text("16")
    open_route(page, "relations", ROUTES["relations"])
    page.locator("#partner-gene").fill("fixture-gene-does-not-exist")
    page.locator("#partner-gene").press("Enter")
    expect(page.locator("#partner-feedback")).to_contain_text("No exact")
    page.locator("#partner-gene").fill("fixture-031")
    page.locator("#partner-gene").press("Enter")
    expect(page.locator("#workspace")).to_contain_text("fixture-031")
    open_route(page, "compare", ROUTES["compare"])
    page.locator('[data-setting="runCompare"]').select_option("reverse")
    expect(page.locator("#workspace")).to_contain_text("Different estimands")
    manifest = ROOT / "examples/fixture/run_manifest.json"
    page.locator("#run-a").set_input_files(manifest)
    page.locator("#run-b").set_input_files(manifest)
    page.locator("#compare-local").click()
    expect(page.locator("#compare-output")).to_contain_text("identical", ignore_case=True)
    open_route(page, "composition", ROUTES["composition"])
    choices = page.locator('[data-setting="compositionSample"] option').all_text_contents()
    check(len(choices) == 8, "Expected eight raw count libraries in the paired fixture")
    page.locator('[data-setting="compositionSample"]').select_option(index=2)
    open_route(page, "heatmap", ROUTES["heatmap"])
    page.locator("#panel-input").fill("fixture-024, fixture-031, INVALID-GENE")
    page.get_by_role("button", name="Draw panel").click()
    expect(page.locator("#workspace")).to_contain_text("INVALID-GENE")
    page.locator('[data-setting="heatScale"]').select_option("paired")
    matrix = download(page, 'a[download="gene-panel.tsv"]', tmp).read_text(encoding="utf-8").splitlines()
    check(len(matrix) == 3 and len(matrix[0].split("\t")) == 6, "Expected two genes by four pairs")
    open_route(page, "scales", ROUTES["scales"])
    with ZipFile(ROOT / "web/downloads/fixture-tables.zip") as package:
        qc = list(csv.DictReader(StringIO(package.read("sample_qc.tsv").decode()), delimiter="\t"))
    geomean = math.exp(sum(math.log(float(row["size_factor"])) for row in qc)/len(qc))
    factor_table = page.get_by_role("table").last
    observed = [float(el.inner_text()) for el in factor_table.locator("tbody tr td:nth-child(2)").all()]
    check(len(observed)==len(qc) and all(math.isclose(x,float(row["size_factor"])/geomean,rel_tol=8e-6)
          for x,row in zip(observed,qc,strict=True)), "Normalized factor differs from native QC")
    open_route(page, "switches", ROUTES["switches"])
    open_route(page, "stability", ROUTES["stability"])
    page.locator('[data-setting="omitTarget"]').select_option("diff")
    package = download(page, 'a[href="downloads/omission-decisions.zip"]', tmp)
    with ZipFile(package) as packed:
        records = list(csv.DictReader(StringIO(packed.read("fixture-decisions.tsv").decode()),delimiter="\t"))
        second = list(records[0])[2]
        count = sum(r["full"] in {"Up", "Down"} and r["full"] != r[second] for r in records)
        expect(page.locator("#workspace")).to_contain_text(f"{count:,} matching features")
    open_route(page, "switches", ROUTES["switches"])
    page.locator('[data-setting="switchB"]').select_option("0")
    rows = list(csv.DictReader(StringIO(download(page, "#transitions-download", tmp).read_text(encoding="utf-8")),delimiter="\t"))
    check(len(rows)==216 and all(r["from_call"]==r["to_call"] and float(r["delta"])==0
                                for r in rows), "Identical methods changed a signed call or estimate")
    page.locator('[data-setting="switchB"]').select_option("2")
    page.locator('[data-setting="switchFrom"]').select_option("Up")
    changed = list(csv.DictReader(StringIO(download(page,"#transitions-download",tmp).read_text(encoding="utf-8")),delimiter="\t"))
    check(changed and all(r["from_call"]=="Up" for r in changed), "Direction filtering differed from the exported rows")
    page.locator("#dataset").select_option("parathyroid")
    open_route(page, "atlas", ROUTES["atlas"])
    page.locator('[data-setting="atlasGroup"]').select_option("both")
    expect(page.locator("#workspace")).to_contain_text("86")
    open_route(page, "ranks", ROUTES["ranks"])
    page.locator('[data-setting="rankB"]').select_option("low")
    page.locator('[data-rank-cell="5,10"]').click()
    ranked = list(csv.DictReader(StringIO(download(page,'a[download="ranked-overlap.tsv"]',tmp)
                                .read_text(encoding="utf-8")),delimiter="\t"))
    with ZipFile(ROOT/"web/downloads/study-tools.zip") as packed:
        rows = [r for r in json.loads(packed.read("cross-study.json"))["rows"] if r[2] is not None and r[3] is not None]
    a = sorted(rows,key=lambda r:(-r[2],r[0]))[:len(rows)*5//100]
    b = {r[0] for r in sorted(rows,key=lambda r:(r[3],r[0]))[:len(rows)*10//100]}
    check([r["Gene ID"] for r in ranked] == [r[0] for r in a if r[0] in b],
          "The set of selected genes differs from the independent ranking of the exported effects")
    open_route(page, "cultures", ROUTES["cultures"])
    expect(page.locator("#fixed-dataset")).to_have_text("Parathyroid culture study")
    expect(page.locator("#dataset")).to_be_hidden()
    page.locator('[data-setting="cultureCase"]').select_option("24h-dpn-vs-control")
    expect(page.get_by_role("table").first.locator("tbody tr").last).to_contain_text("Incomplete pair")
    page.locator('[data-setting="cultureCase"]').select_option("24h-oht-vs-dpn")
    expect(page.get_by_role("table").first.locator("tbody tr").last).to_contain_text("Included")
    open_route(page, "treatment", ROUTES["treatment"])
    page.locator("#culture-query").fill("not-a-gene")
    page.locator("#culture-apply").click()
    expect(page.locator("#culture-message")).to_contain_text("No exact")
    page.locator("#culture-query").fill("ENSG00000000003")
    page.locator("#culture-apply").click()
    data = list(csv.DictReader(StringIO(download(page,'a[download="culture-gene-profile.tsv"]',tmp)
                              .read_text(encoding="utf-8")), delimiter="\t"))
    with ZipFile(ROOT/"web/downloads/culture-comparisons.zip") as packed:
        native = list(csv.DictReader(StringIO(packed.read("48h-dpn-vs-control-de.tsv").decode()),delimiter="\t"))
    fit = next(v for v in native if v["gene_id"]=="ENSG00000000003")
    chosen = next(v for v in data if v["Time"]=="48h" and v["Target − reference"]=="DPN − Control")
    check(len(data)==6 and math.isclose(float(chosen["Log₂ effect"]),float(fit["log2FoldChange"]),rel_tol=1e-7),
          "Culture profile differs from the native 48-hour fit")
    open_route(page, "treatmentpanel", ROUTES["treatmentpanel"])
    page.locator("#culture-panel-input").fill("ENSG00000000003, ENSG00000152266 ENSG00000000003 UNKNOWN999")
    page.get_by_role("button", name="Compare gene panel").click()
    expect(page.get_by_role("status")).to_contain_text("UNKNOWN999")
    with download(page, 'a[download="culture-panel.tsv"]', tmp).open(encoding="utf-8") as stream:
        panel_rows = list(csv.DictReader(stream, delimiter="\t"))
    check(len(panel_rows) == 12, "Repeated or unresolved genes changed the six-contrast panel")
    with ZipFile(ROOT/"web/downloads/culture-comparisons.zip") as packed:
        for row in panel_rows:
            member = (row["Time"]+"-"+row["Target"]+"-vs-"+row["Reference"]).lower()+"-de.tsv"
            native_rows = csv.DictReader(StringIO(packed.read(member).decode()), delimiter="\t")
            source_row = next((r for r in native_rows if r["gene_id"] == row["Gene ID"]), None)
            for field, column in (("Log2 fold change","log2FoldChange"),("Standard error","lfcSE"),("Adjusted p","padj")):
                expected = source_row[column] if source_row is not None else "NA"
                if expected == "NA":
                    check(row[field] == "NA", "Missing native result became a number")
                else:
                    check(math.isclose(float(row[field]),float(expected),rel_tol=1e-7), "Panel entry differs from "+member)
    page.locator("#culture-panel-input").fill(" ".join(["invalid"]*33))
    page.get_by_role("button", name="Compare gene panel").click()
    expect(page.get_by_role("status")).to_contain_text("up to 32")
    open_route(page, "composition", ROUTES["composition"])
    expect(page.locator("#workspace")).to_contain_text("GSM913893")
    open_route(page, "matching", ROUTES["matching"])
    page.locator('[data-setting="matchingPanel"]').select_option("1")
    with ZipFile(ROOT/"web/downloads/study-tools.zip") as bundle:
        profile = json.loads(bundle.read("parathyroid-pair-matching.json"))["profiles"][1]
    check(profile["possible"] == 24 and profile["features"] == 500, "Unexpected exact assignment design")
    expect(page.locator("#workspace")).to_contain_text("500")
    expect(page.locator("#workspace")).to_contain_text(" / 24")
    page.locator("#dataset").select_option("airway")
    open_route(page, "families", ROUTES["families"])
    family = download(page, "#family-download", tmp)
    check(len(family.read_text(encoding="utf-8").splitlines()) == 468, "Expected 467 HGNC families")
    open_route(page, "downloads", ROUTES["downloads"])
    package = download(page, 'a[href="downloads/airway-tables.zip"]', tmp)
    check(package.read_bytes() == (ROOT / "web/downloads/airway-tables.zip").read_bytes(), "ZIP differs")
    with ZipFile(package) as archive:
        body = archive.read("de_results.tsv")
    page.locator("#hash-file").set_input_files(file_input("de_results.tsv", body))
    expect(page.locator("#hash-output")).to_contain_text(sha256(body).hexdigest())
    return ["switch between deposited and seeded data", "diagnose and repair a pair", "reject duplicate sample IDs",
            "export the selected design and gene", "enumerate label assignments", "resolve a second gene",
            "compare signed contrasts and uploaded receipts", "export all 467 gene sets", "download and hash the results",
            "compare whole-library concentration", "export two genes by four paired differences",
            "switch to the parathyroid case", "filter the joint two-study call set",
            "verify normalized factors against native output", "reconcile every signed method transition",
            "inspect all 24 possible target-library assignments", "count changed calls against all omitted-pair TSVs",
            "rebuild the selected asymmetric rank overlap", "compare missing patient cells across treatments",
            "check the six-fit gene profile against native estimates", "verify every exported treatment panel field against its fitted table"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--browser", help="Optional path to a system Chromium executable")
    parser.add_argument("--out", type=Path, help="Write the observed browser evidence to this new JSON file")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp, sync_playwright() as system:
        browser = system.chromium.launch(executable_path=args.browser, headless=True)
        context = browser.new_context(viewport={"width": 1440, "height": 940}, reduced_motion="reduce",
                                      accept_downloads=True, offline=True)
        page = context.new_page()
        errors, network = [], []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("request", lambda request: network.append(request.url) if request.url.startswith(("http:", "https:")) else None)
        receipt = exercise(page, Path(tmp))
        for width in (390, 768, 1024, 1440):
            page.set_viewport_size({"width": width, "height": 860})
            for route, heading in ROUTES.items():
                open_route(page, route, heading)
        check(not errors, "Browser errors: " + str(errors))
        check(not network, "External requests: " + str(network))
        result = {"browser": browser.version, "routes": len(ROUTES), "viewport_widths": [390, 768, 1024, 1440],
                  "javascript_errors": errors, "external_requests": network, "checks": receipt}
        browser.close()
    if args.out:
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
