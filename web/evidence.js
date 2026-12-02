"use strict";
globalThis.LedgerEvidence = (() => {
  const C = LedgerCharts,
    e = C.escape,
    f = C.fmt,
    V = LedgerExpression;
  const { table, panel, opts, tag, control, facts } = V;
  function grid(summary, contrast) {
    return table(
      ["Subject", contrast.reference, contrast.target, "Pair"],
      summary.grid.map((row) => [
        e(row.subject_id),
        row.reference_sample_ids.length ? row.reference_sample_ids.map(e).join(", ") : tag("Missing", true),
        row.target_sample_ids.length ? row.target_sample_ids.map(e).join(", ") : tag("Missing", true),
        tag(row.status, row.status !== "complete"),
      ]),
      "Subject and condition pair grid",
    );
  }
  function currentDesign(ctx) {
    if (ctx.state.designCase === "active") {
      const d = ctx.d;
      return {
        title: "Current dataset",
        summary: d.design,
        sample_sheet:
          "sample_id\tsubject_id\tcondition\n" +
          d.samples.map((s) => [s.sample_id, s.subject_id, s.condition].join("\t")).join("\n") +
          "\n",
        audit: d.audit,
        id: "active",
      };
    }
    return CL_EXAMPLES.cases.find((item) => item.id === ctx.state.designCase);
  }
  function design(ctx) {
    const selected = currentDesign(ctx),
      s = selected.summary,
      list = [["active", "Current dataset"], ...CL_EXAMPLES.cases.map((d) => [d.id, d.title])];
    const issues = s.issues
      .map(
        (item) =>
          '<div class="banner bad"><strong>' +
          e(item.code) +
          "</strong><p>" +
          e(item.message || "") +
          "</p><p>" +
          e(item.repair) +
          "</p></div>",
      )
      .join("");
    const repair =
      selected.id === "missing"
        ? '<button type="button" data-compare-repair>Show the complete example</button>'
        : "";
    return (
      panel(
        "Paired-design debugger",
        '<div class="toolbar">' +
          control("Example", "designCase", list, ctx.state.designCase) +
          tag(s.status, s.status !== "accepted") +
          "</div>" +
          "<p>" +
          e(s.dimensions.samples_in_counts) +
          " count columns · " +
          e(s.dimensions.samples_in_sheet) +
          " sample records · " +
          e(s.dimensions.complete_pairs) +
          " complete pairs.</p>" +
          grid(s, s.contrast) +
          issues +
          repair +
          '<div class="toolbar"><button type="button" data-export="audit">Download example receipt (JSON)</button></div>',
      ) +
      '<div class="grid2 spacer">' +
      panel(
        "Try a sample-sheet edit",
        "<p>Change a sample ID or condition, then check it against the selected count columns. You can also choose your own local TSV counts.</p>" +
          '<label for="sheet-input" class="field">Tab-separated sample sheet</label><textarea id="sheet-input" spellcheck="false">' +
          e(selected.sample_sheet) +
          "</textarea>" +
          '<div class="control-grid"><label>Reference <input id="level-ref" value="' +
          e(s.contrast.reference) +
          '"></label><label>Target <input id="level-target" value="' +
          e(s.contrast.target) +
          '"></label></div>' +
          '<label class="field">Optional count matrix <input id="count-file" type="file" accept=".tsv,.txt"></label><div class="toolbar"><button id="preview-design" class="action" type="button">Check edited design</button></div><div id="design-output" aria-live="polite"></div>',
      ) +
      panel(
        "Sample order and identities",
        s.order.length
          ? table(
              ["Sample", "Original column", "Canonical column"],
              s.order.map((r) => [e(r.sample_id), r.input_column, r.canonical_column]),
              "Canonical alignment",
            )
          : '<div class="banner bad"><strong>Canonical order unavailable</strong><p>Resolve the design issues before fitting.</p></div>' +
              "<p>Count file only: " +
              e(s.counts_only.join(", ") || "none") +
              "</p><p>Sample sheet only: " +
              e(s.sheet_only.join(", ") || "none") +
              "</p>",
      ) +
      "</div>"
    );
  }
  async function preview(ctx) {
    const el = document.getElementById("design-output"),
      file = document.getElementById("count-file").files[0],
      active = currentDesign(ctx);
    try {
      let ids = active.audit.sample_alignment.counts_order;
      let errors = active.audit.issues
        .filter((issue) =>
          [
            "DUPLICATE_GENE_ID",
            "NON_INTEGER_COUNT",
            "NEGATIVE_COUNT",
            "ZERO_LIBRARY",
            "DUPLICATE_COUNT_HEADER",
          ].includes(issue.code),
        )
        .map((issue) => issue.code);
      if (file) {
        if (file.size > 32 * 1024 * 1024)
          throw Error("Browser preview accepts up to 32 MiB. Larger inputs can use the CLI.");
        const parsed = LedgerDesign.inspectCounts(await file.text());
        ids = parsed.ids;
        errors = parsed.issues;
      }
      const v = LedgerDesign.preview(
        document.getElementById("sheet-input").value,
        ids,
        document.getElementById("level-ref").value,
        document.getElementById("level-target").value,
        errors,
      );
      el.innerHTML =
        '<div class="banner' +
        (v.codes.length ? " bad" : "") +
        '"><strong>Browser preview · ' +
        e(v.status) +
        "</strong><p>" +
        e(v.codes.join(" · ") || "All sample IDs and pair cells passed the preview.") +
        "</p></div>" +
        grid(v, { reference: v.reference, target: v.target }) +
        '<p class="note">A new model fit requires the native R workflow.</p>';
    } catch (err) {
      el.textContent = err.message;
    }
  }
  function stable(o) {
    if (o === null || typeof o !== "object") return JSON.stringify(o);
    return Array.isArray(o)
      ? "[" + o.map(stable).join(",") + "]"
      : "{" +
          Object.keys(o)
            .sort()
            .map((k) => JSON.stringify(k) + ":" + stable(o[k]))
            .join(",") +
          "}";
  }
  function inspectReceipts(a, b) {
    const keys = ["contrast", "canonical_sha256", "model", "settings"];
    for (const m of [a, b]) {
      if (
        m?.schema_version !== 1 ||
        m.status !== "fitted" ||
        !m.scientific_definition ||
        !m.scientific_fingerprint_sha256
      )
        throw Error("Choose two completed Contrast Ledger run manifests.");
      if (keys.some((key) => !Object.hasOwn(m.scientific_definition, key)))
        throw Error("A scientific definition is incomplete.");
    }
    const fields = keys.filter(
      (key) => stable(a.scientific_definition[key]) !== stable(b.scientific_definition[key]),
    );
    const same = a.scientific_fingerprint_sha256 === b.scientific_fingerprint_sha256;
    const names = [...new Set([...Object.keys(a.results), ...Object.keys(b.results)])].sort();
    return {
      comparable: !fields.length && same,
      fields,
      same,
      outputs: names.map((k) => [
        k,
        a.results[k]?.sha256 === b.results[k]?.sha256 ? "Identical bytes" : "Different or absent",
      ]),
      raw: stable(a.raw_inputs) === stable(b.raw_inputs),
    };
  }
  function comparison(ctx) {
    const item = CL_EXAMPLES.comparisons.find((c) => c.id === ctx.state.runCompare),
      v = item.analysis,
      d = item.definition;
    let info = "";
    if (!v) {
      info =
        '<div class="banner bad"><strong>Different estimands</strong><p>The direction or design differs. Numeric parity has no interpretation for these runs.</p></div>' +
        table(
          ["Changed field", "Left", "Right"],
          Object.entries(d.structural_differences).map(([k, p]) => [
            e(k),
            "<code>" + e(JSON.stringify(p.left)) + "</code>",
            "<code>" + e(JSON.stringify(p.right)) + "</code>",
          ]),
          "Differences before numerical comparison",
        );
    } else {
      info =
        '<div class="banner' +
        (v.status === "equivalent" ? "" : " bad") +
        '"><strong>' +
        e(v.status === "equivalent" ? "Numerically equivalent" : "Numerical differences observed") +
        "</strong><p>" +
        (item.id === "patch"
          ? "The same airway input was fitted with R 4.6.1 and 4.6.2."
          : "The deterministic fixture used the same paired estimand in both runs.") +
        "</p></div>" +
        table(
          ["Table", "Rows", "Numeric fields", "Outside tolerance", "Maximum absolute change"],
          Object.entries(v.tables).map(([name, t]) => [
            e(name),
            t.rows.toLocaleString(),
            t.numeric_fields_compared.toLocaleString(),
            t.differing_fields,
            sci(t.max_absolute_delta),
          ]),
          "Verified table comparisons",
        ) +
        '<p class="note">Relative tolerance ' +
        sci(v.tolerance.relative) +
        ", absolute tolerance " +
        sci(v.tolerance.absolute) +
        ". Raw library counts require exact equality.</p>";
    }
    return (
      panel(
        "Recorded comparisons",
        '<div class="toolbar">' +
          control(
            "Runs",
            "runCompare",
            CL_EXAMPLES.comparisons.map((r) => [r.id, r.label]),
            item.id,
          ) +
          "</div>" +
          info +
          '<button type="button" data-export="comparison">Download comparison (JSON)</button>',
      ) +
      '<div class="spacer">' +
      panel(
        "Compare your own run receipts",
        "<p>Select two local run manifests to compare the recorded input identities, scientific definition and result hashes.</p>" +
          '<div class="control-grid"><label>First manifest<input type="file" id="run-a" accept=".json"></label><label>Second manifest<input type="file" id="run-b" accept=".json"></label></div>' +
          '<div class="toolbar"><button type="button" id="compare-local">Compare manifests</button></div><div id="compare-output" aria-live="polite"></div>',
      ) +
      "</div>"
    );
  }
  const sci = C.scientific;
  async function localCompare() {
    const out = document.getElementById("compare-output");
    try {
      const files = ["run-a", "run-b"].map((id) => document.getElementById(id).files[0]);
      if (files.some((x) => !x || x.size > 4 * 1024 * 1024))
        throw Error("Choose two JSON manifests, each under 4 MiB.");
      const [a, b] = await Promise.all(files.map(async (f) => JSON.parse(await f.text()))),
        r = inspectReceipts(a, b);
      out.innerHTML =
        '<div class="banner' +
        (r.comparable ? "" : " bad") +
        '"><strong>' +
        e(r.comparable ? "Comparable scientific definitions" : "Different scientific definitions") +
        "</strong><p>" +
        e(
          r.fields.join(", ") ||
            (!r.same ? "Scientific fingerprint differs." : "The recorded fingerprints match."),
        ) +
        "</p></div>" +
        table(
          ["Recorded output", "SHA-256 comparison"],
          r.outputs.map((x) => x.map(e)),
          "Local manifest differences",
        );
    } catch (err) {
      out.textContent = err.message;
    }
  }
  function benchmarks() {
    const rows = CL_EXAMPLES.benchmark.scenarios;
    return (
      panel(
        "Six fixed-seed experiments",
        "<p>Each scenario fits 160 genes across four pairs. The stress tests change one part of the data-generating model at a time. The table includes false discoveries and missing p-values.</p>" +
          table(
            [
              "Scenario",
              "Seed",
              "Expected signals",
              "Correct signs",
              "True discoveries",
              "False discoveries",
              "Missing adjusted p",
              "Fit exit",
            ],
            rows.map((r) => [
              e(r.case),
              r.seed,
              r.scores?.planted ?? "—",
              r.scores?.signed_correct ?? 0,
              r.scores?.true_discoveries ?? 0,
              r.scores?.false_discoveries ?? 0,
              r.scores?.missing_adjusted_p ?? 0,
              r.fit_exit,
            ]),
            "Observed seeded benchmark scores",
          ) +
          '<div class="toolbar"><button type="button" data-export="benchmark">Download benchmark (JSON)</button></div>',
      ) +
      '<div class="grid2 spacer">' +
      panel(
        "Experimental settings",
        table(
          ["Scenario", "Planted log₂ FC", "Subject SD¹", "First treated depth"],
          rows.map((r) => [
            e(r.case),
            r.pair_specific_log2_effect ? "4 in S1 only" : r.log2_effect,
            r.subject_log2_sd,
            r.first_target_depth_factor,
          ]),
          "Benchmark parameters",
        ) +
          '<p class="note">¹ Subject standard deviation on the log₂ abundance scale. Shared shifts apply to both conditions.</p>',
      ) +
      panel(
        "Recovering the planted effects",
        "<p>The primary seeded example has 48 strong signals. Compare its planted sign to the estimates from DESeq2, edgeR and limma-voom.</p>" +
          table(
            ["Method", "Planted", "Signs recovered", "False discoveries"],
            Object.entries(CL_DATA.fixture.truth).map(([n, v]) => [
              e(n),
              v.planted,
              v.signed_correct,
              v.false_discoveries ?? 0,
            ]),
            "Three-method ground-truth comparison",
          ) +
          '<p class="note">Each scenario uses one recorded seed. These observations describe these generated datasets.</p>',
      ) +
      "</div>" +
      (CL_EXAMPLES.pair_signal
        ? panel(
            "Removing the planted responder",
            "<p>Only S1 received the planted shift for 40 genes. Each row comes from a complete DESeq2 refit after removing one pair.</p>" +
              table(
                ["Omitted pair", "Measured planted genes", "Median |log₂ FC|"],
                CL_EXAMPLES.pair_signal.fits.map((r) => [
                  e(r.omitted_pair),
                  r.measured_features,
                  C.fmt(r.median_abs_log2fc, 3),
                ]),
                "Influence in the single-responder fixture",
              ) +
              '<a download href="../release/planted-pair.json">Download deletion evidence</a>',
          )
        : "")
    );
  }
  function downloads(ctx) {
    const { d, caseId } = ctx;
    return (
      '<div class="grid2">' +
      panel(
        "Result tables",
        "<p>Download the full-precision tables from the selected run, both sensitivity models and the four pair-deletion refits. The ZIP includes their manifests.</p>" +
          '<a class="action" download href="downloads/' +
          e(caseId) +
          '-tables.zip">Download ' +
          e(caseId) +
          ' tables ↓</a><div class="download-list"><a download href="../examples/' +
          e(caseId) +
          '/run_manifest.json">Run manifest (JSON)</a><a href="../examples/' +
          e(caseId) +
          '/report.html">Standalone fitted report</a><a href="../examples/missing-pair/report.html">Rejected design report</a><a download href="downloads/ranked-enrichment-inputs.zip">GSEA-compatible signed Wald rankings and manifests</a><a download href="downloads/culture-comparisons.zip">All six time-specific culture fits</a></div>',
      ) +
      panel(
        "Run definition",
        "<p><b>" +
          e(d.fit.contrast[1]) +
          "</b> relative to <b>" +
          e(d.fit.contrast[2]) +
          "</b>, adjusted for " +
          e(d.subjects.length) +
          " subjects.</p><p><code>~ subject_id + condition</code></p>" +
          '<p class="note">Scientific fingerprint (SHA-256)</p><p class="digest">' +
          e(d.manifest.scientific_fingerprint_sha256) +
          "</p><p>R " +
          e(d.fit.runtime.r) +
          " · DESeq2 " +
          e(d.fit.runtime.deseq2) +
          " · edgeR " +
          e(d.method_receipt.software.edgeR) +
          " · limma " +
          e(d.method_receipt.software.limma) +
          "</p>",
      ) +
      "</div>" +
      '<div class="grid2 spacer">' +
      panel(
        "Verify a result file",
        "<p>Select an extracted result file. The browser computes SHA-256 locally and checks it against the selected run.</p>" +
          '<label class="field">Result file <input type="file" id="hash-file"></label><p id="hash-output" aria-live="polite" class="digest"></p>',
      ) +
      panel(
        "Data and methods",
        "<p>" +
          (caseId === "airway"
            ? "Himes et al. measured the dexamethasone response in primary airway smooth-muscle cells. The original Bioconductor airway integer assay supplies the counts. HGNC provides gene symbols for " +
              d.annotated.toLocaleString() +
              " uniquely matched retained features."
            : caseId === "parathyroid"
              ? "Haglund et al. measured primary parathyroid cultures. This comparison uses DPN and Control at 48 hours. Each of the four patients contributes one pair. The source record identifies each run and its GEO biological sample."
              : "The seeded gamma–Poisson fixture includes independently generated library sizes and subject effects, plus planted upregulated, downregulated and null genes.") +
          '</p><div class="download-list"><a href="../docs/methods.md">Analysis methods</a><a href="../docs/reproduce.md">Reproduce the fits</a><a href="../DATA_SOURCES.md">Data terms and citations</a></div>',
      ) +
      "</div>"
    );
  }
  async function hashLocal(ctx) {
    const f = document.getElementById("hash-file").files[0],
      out = document.getElementById("hash-output");
    if (!f) return;
    try {
      if (f.size > 64 * 1024 * 1024) throw Error("Choose a result file under 64 MiB.");
      const records = Object.fromEntries(
        Object.entries(ctx.d.manifest.results).map(([k, v]) => [k, v.sha256]),
      );
      Object.assign(records, ctx.d.method_receipt.results_sha256, ctx.d.influence_receipt.results_sha256);
      const actual = [...new Uint8Array(await crypto.subtle.digest("SHA-256", await f.arrayBuffer()))]
        .map((n) => n.toString(16).padStart(2, "0"))
        .join("");
      const matching = Object.keys(records).filter((name) => records[name] === actual);
      out.textContent =
        (matching.length
          ? "Verified match for " + matching.join(", ")
          : "No matching result digest in this run") +
        ". SHA-256 " +
        actual;
    } catch (err) {
      out.textContent = err.message;
    }
  }
  return {
    design,
    currentDesign,
    preview,
    inspectReceipts,
    comparison,
    localCompare,
    benchmarks,
    downloads,
    hashLocal,
  };
})();
