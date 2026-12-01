"use strict";
globalThis.LedgerStudies = (() => {
  const V = LedgerExpression,
    C = LedgerCharts,
    { panel, facts, table, control } = V,
    { escape: e, fmt: f } = C;
  const colors = [
    "#193c41",
    "#23575a",
    "#428077",
    "#84b19c",
    "#d3dbbc",
    "#efe9d3",
    "#efd2a6",
    "#dcac75",
    "#c4804b",
    "#a65737",
    "#753c2d",
  ];
  function libraryView(ctx) {
    const p = CL_STUDIES.composition[ctx.caseId],
      keys = Object.keys(p.samples),
      key = keys.includes(ctx.state.compositionSample) ? ctx.state.compositionSample : keys[0],
      val = p.samples[key];
    const lines = keys
      .map(
        (k) =>
          '<polyline fill="none" stroke="' +
          (k === key ? "#a2522f" : "#99b4aa") +
          '" stroke-width="' +
          (k === key ? 3 : 1) +
          '" points="' +
          p.samples[k].lorenz.map((y, i) => 48 + 5 * i + "," + (239 - 206 * y)).join(" ") +
          '"><title>' +
          e(k) +
          "</title></polyline>",
      )
      .join("");
    return (
      panel(
        "Library concentration",
        '<div class="toolbar">' +
          control(
            "Highlight a library",
            "compositionSample",
            keys.map((k) => [k, k]),
            key,
          ) +
          "</div>" +
          C.svg(
            600,
            285,
            C.line(48, 239, 548, 33, "#929b8a", 1, 'stroke-dasharray="4 5"') +
              lines +
              C.text(48, 263, "0%") +
              C.text(548, 263, "100%", "end") +
              C.text(300, 282, "Features, ordered from lowest to highest count", "middle"),
            "Cumulative proportion of raw counts over the complete feature list",
          ) +
          facts([
            [f(100 * val.top_100_fraction, 4) + "%", "Counts in top 100"],
            [f(val.gini, 4), "Gini coefficient"],
            [f(val.shannon_effective_features, 5), "Effective features"],
            [val.nonzero.toLocaleString(), "Detected features"],
          ]) +
          '<p class="note">The diagonal is an equal-count library. A steeper rise near the right edge means a smaller share of features carries more of the reads.</p>',
      ) +
      panel(
        "All original libraries",
        table(
          ["Sample", "All counts", "Detected", "At least 10 counts", "Top 10 share", "Gini"],
          keys.map((k) => {
            const r = p.samples[k];
            return [
              e(k),
              r.library_counts.toLocaleString(),
              r.nonzero.toLocaleString(),
              r.at_least_10.toLocaleString(),
              f(100 * r.top_10_fraction, 4) + "%",
              f(r.gini, 5),
            ];
          }),
          "Complete count libraries",
        ) +
          '<p class="note">Calculated before count filtering. Shannon effective features equals exp(Shannon entropy). Library concentration can reflect tissue biology, sequencing depth or a few highly expressed genes.</p>',
      )
    );
  }
  function atlas(ctx) {
    const data = CL_STUDIES.atlas;
    const which = ctx.state.atlasGroup || "all",
      alpha = Number(ctx.state.atlasAlpha || 0.05);
    function group(r) {
      if (r[4] === null || r[5] === null) return "na";
      return r[4] <= alpha ? (r[5] <= alpha ? "both" : "left") : r[5] <= alpha ? "right" : "neither";
    }
    const rows = data.rows.filter(
      (r) => r[2] !== null && r[3] !== null && (which === "all" || group(r) === which),
    );
    const lim = Number(ctx.state.atlasLimit || 3),
      x = (v) => 48 + ((Math.max(-lim, Math.min(lim, v)) + lim) * 488) / (2 * lim),
      y = (v) => 257 - ((Math.max(-lim, Math.min(lim, v)) + lim) * 225) / (2 * lim);
    const bins = new Map();
    let clipped = 0;
    for (const r of rows) {
      const col = Math.min(60, Math.floor((x(r[2]) - 48) / 8)),
        line = Math.min(28, Math.floor((y(r[3]) - 32) / 8));
      const key = col + "," + line;
      bins.set(key, (bins.get(key) || 0) + 1);
      if (Math.abs(r[2]) > lim || Math.abs(r[3]) > lim) clipped++;
    }
    const peak = Math.max(1, ...bins.values());
    let mark = "";
    for (const [key, count] of bins) {
      const [cx, cy] = key.split(",").map(Number);
      let op = 0.18 + (0.82 * Math.log1p(count)) / Math.log1p(peak);
      mark +=
        '<rect x="' +
        (48 + 8 * cx) +
        '" y="' +
        (32 + 8 * cy) +
        '" width="8" height="8" fill="#206356" opacity="' +
        op +
        '"><title>' +
        count +
        " shared features</title></rect>";
    }
    const chosen = data.rows.find((r) => r[0] === ctx.g.gene);
    if (chosen && chosen[2] !== null && chosen[3] !== null)
      mark +=
        '<circle cx="' +
        x(chosen[2]) +
        '" cy="' +
        y(chosen[3]) +
        '" r="6" fill="none" stroke="#ae4d33" stroke-width="2"><title>' +
        e(chosen[1] || chosen[0]) +
        "</title></circle>";
    const plot = C.svg(
      590,
      298,
      mark +
        C.line(x(0), 32, x(0), 257, "#7c8575", 1) +
        C.line(48, y(0), 536, y(0), "#7c8575", 1) +
        C.text(48, 280, "−" + lim) +
        C.text(536, 280, "+" + lim, "end") +
        C.text(290, 297, "Airway · dexamethasone log₂ FC", "middle") +
        C.text(45, 20, "Parathyroid · DPN log₂ FC"),
      "Two independent treatment contrasts on the same stable feature identifiers",
    );
    return (
      panel(
        "Two experiments, one feature space",
        '<div class="toolbar">' +
          control(
            "Filter discovery calls",
            "atlasGroup",
            [
              ["all", "All shared features"],
              ["both", "Called in both"],
              ["left", "Airway only"],
              ["right", "Parathyroid only"],
              ["neither", "Neither"],
              ["na", "Missing adjusted p"],
            ],
            which,
          ) +
          control(
            "Adjusted p at most",
            "atlasAlpha",
            [
              [0.01, "0.01"],
              [0.05, "0.05"],
              [0.1, "0.10"],
            ],
            alpha,
          ) +
          control(
            "Axis limit",
            "atlasLimit",
            [
              [1, "±1"],
              [3, "±3"],
              [6, "±6"],
            ],
            lim,
          ) +
          "</div>" +
          plot +
          facts([
            [rows.length.toLocaleString(), "Displayed features"],
            [clipped.toLocaleString(), "At plotting boundary"],
            [f(data.effect_spearman, 4), "Spearman · all shared"],
            [data.features.shared.toLocaleString(), "Exact shared IDs"],
          ]) +
          '<p class="note">Darker cells contain more genes. Values beyond the chosen extent appear in the boundary bins. The studies have different treatments and tissues. This view compares their estimates descriptively.</p>',
      ) +
      panel(
        "Inspect a shared feature",
        (ctx.caseId === "fixture"
          ? "<p>Select either public study to search a measured gene.</p>"
          : V.genePicker(ctx)) +
          (chosen
            ? table(
                [
                  "Gene",
                  "Airway log₂ FC",
                  "Parathyroid log₂ FC",
                  "Airway adjusted p",
                  "Parathyroid adjusted p",
                ],
                [
                  [
                    e(chosen[1] || chosen[0]),
                    f(chosen[2], 5),
                    f(chosen[3], 5),
                    C.scientific(chosen[4]),
                    C.scientific(chosen[5]),
                  ],
                ],
                "Selected feature across both studies",
              )
            : "<p>The selected feature is outside the shared list.</p>") +
          '<a download href="downloads/study-tools.zip">Download full cross-study results and library profiles</a>',
      )
    );
  }
  function panelMatrix(ctx, requested, scale) {
    const defaults =
      ctx.caseId === "fixture"
        ? ["fixture-001", "fixture-002", "fixture-024", "fixture-025", "fixture-030", "fixture-049"]
        : ctx.caseId === "airway"
          ? ["FKBP5", "DUSP1", "CRISPLD2", "KLF9", "PER1", "GAPDH"]
          : ["PTH", "CASR", "VDR", "ESR1", "GAPDH", "ACTB"];
    const tokens = [...new Set((requested || defaults.join(" ")).split(/[\s,;]+/).filter(Boolean))],
      missing = [],
      rows = [];
    const ids = new Map(),
      symbols = new Map();
    for (const g of ctx.genes) {
      ids.set(g.gene, g);
      if (g.symbol) {
        const name = g.symbol.toUpperCase();
        symbols.set(name, symbols.has(name) ? null : g);
      }
    }
    for (const token of tokens.slice(0, 32)) {
      const g = ids.get(token) || symbols.get(token.toUpperCase());
      if (!g) {
        missing.push(token);
        continue;
      }
      if (rows.some((r) => r.gene === g.gene)) continue;
      let values = g.counts.map((n, i) => Math.log2(1 + n / ctx.d.samples[i].size_factor));
      if (scale === "scaled") {
        const mean = values.reduce((a, b) => a + b, 0) / values.length;
        const sd = Math.sqrt(values.reduce((a, v) => a + (v - mean) ** 2, 0) / values.length);
        values = values.map((v) => (sd > 1e-12 ? (v - mean) / sd : 0));
      }
      if (scale === "paired") {
        values = ctx.d.subjects.map((subject) => {
          const find = (condition) =>
            ctx.d.samples.findIndex((v) => v.subject_id === subject && v.condition === condition);
          return values[find(ctx.d.design.contrast.target)] - values[find(ctx.d.design.contrast.reference)];
        });
      }
      rows.push({ gene: g.gene, symbol: g.symbol || g.gene, values });
    }
    return {
      rows,
      missing,
      requested: tokens,
      omitted: Math.max(0, tokens.length - 32),
      columns: scale === "paired" ? ctx.d.subjects : ctx.d.samples.map((x) => x.sample_id),
    };
  }
  function heatmap(ctx) {
    const mode = ctx.state.heatScale || "scaled",
      req = ctx.state.heatText?.[ctx.caseId] || "",
      m = panelMatrix(ctx, req, mode);
    const max =
      mode === "log"
        ? Math.max(1, ...m.rows.flatMap((r) => r.values))
        : Math.max(1, ...m.rows.flatMap((r) => r.values.map(Math.abs)));
    let body = "";
    const cw = 56,
      rh = 32,
      height = 105 + m.rows.length * rh;
    for (let j = 0; j < m.columns.length; j++)
      body += C.text(150 + (j + 0.5) * cw, 32, mode === "paired" ? m.columns[j] : String(j + 1), "middle");
    m.rows.forEach((r, i) => {
      const yy = 52 + i * rh;
      body += C.text(140, yy + 18, r.symbol, "end");
      r.values.forEach((v, j) => {
        const t = mode === "log" ? v / max : (v / max + 1) / 2;
        body +=
          '<rect x="' +
          (150 + j * cw) +
          '" y="' +
          yy +
          '" width="' +
          (cw - 3) +
          '" height="' +
          (rh - 3) +
          '" fill="' +
          colors[Math.round(10 * Math.max(0, Math.min(1, t)))] +
          '"><title>' +
          e(r.symbol + " · " + m.columns[j] + " · " + f(v, 5)) +
          "</title></rect>";
      });
    });
    const tsv =
      [["gene_id", "symbol", ...m.columns], ...m.rows.map((r) => [r.gene, r.symbol, ...r.values])]
        .map((r) => r.join("\t"))
        .join("\n") + "\n";
    return (
      panel(
        "Choose a gene panel",
        '<form id="panel-form"><label for="panel-input">Gene symbols or exact feature IDs, up to 32</label><textarea id="panel-input" rows="2" maxlength="4096">' +
          e(req || m.requested.join(", ")) +
          '</textarea><div class="actions"><button type="submit">Draw panel</button></div></form>' +
          '<div class="toolbar">' +
          control(
            "Values",
            "heatScale",
            [
              ["scaled", "Row z-scores"],
              ["log", "Log₂ normalized counts + 1"],
              ["paired", "Within-pair log₂ difference"],
            ],
            mode,
          ) +
          "</div>" +
          (m.missing.length
            ? '<p class="status-line">Unresolved or ambiguous: ' + e(m.missing.join(", ")) + "</p>"
            : "") +
          (m.omitted ? "<p>Additional requested IDs beyond the first 32: " + m.omitted + "</p>" : ""),
      ) +
      panel(
        "Expression heatmap",
        C.svg(
          645,
          height,
          body,
          "Expression by selected gene and " + (mode === "paired" ? "biological pair" : "sample"),
        ) +
          '<p class="note">' +
          e(
            mode === "log"
              ? "Colors run from low to high absolute log expression."
              : "Teal indicates lower values, ivory zero and ochre higher values.",
          ) +
          " Hover a cell for its value. Column order: " +
          e(m.columns.map((x, i) => (mode === "paired" ? x : i + 1 + " = " + x)).join(" · ")) +
          ".</p>" +
          '<a download="gene-panel.tsv" href="data:text/tab-separated-values;charset=utf-8,' +
          encodeURIComponent(tsv) +
          '">Download the displayed matrix</a>',
      )
    );
  }
  return { libraryView, atlas, heatmap, panelMatrix };
})();
