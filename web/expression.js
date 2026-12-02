"use strict";
globalThis.LedgerExpression = (() => {
  const C = LedgerCharts,
    e = C.escape,
    f = C.fmt,
    sci = C.scientific;
  const table = (heads, rows, caption) =>
    '<div class="scroll" tabindex="0" role="region" aria-label="' +
    e(caption) +
    '"><table><thead><tr>' +
    heads.map((h) => '<th scope="col">' + e(h) + "</th>").join("") +
    "</tr></thead><tbody>" +
    rows.map((cells) => "<tr>" + cells.map((cell) => "<td>" + cell + "</td>").join("") + "</tr>").join("") +
    "</tbody></table></div>";
  const panel = (title, content) =>
    '<section class="panel"><div class="panel-head"><h2>' + e(title) + "</h2></div>" + content + "</section>";
  const tag = (s, bad = false) => '<span class="flag' + (bad ? " bad" : "") + '">' + e(s) + "</span>";
  const opts = (items, chosen) =>
    items
      .map(
        ([value, label]) =>
          '<option value="' +
          e(value) +
          '"' +
          (String(value) === String(chosen) ? " selected" : "") +
          ">" +
          e(label) +
          "</option>",
      )
      .join("");
  const control = (label, id, items, chosen) =>
    "<label>" +
    e(label) +
    ' <select data-setting="' +
    e(id) +
    '">' +
    opts(items, chosen) +
    "</select></label>";
  const facts = (list) =>
    '<div class="factbar">' +
    list
      .map(([value, label]) => "<div><b>" + e(value) + "</b><small>" + e(label) + "</small></div>")
      .join("") +
    "</div>";
  const link = (route, label) => '<a class="small-link" href="#' + e(route) + '">' + e(label) + "</a>";
  function geneButton(g) {
    return (
      '<button class="table-button" data-gene="' +
      e(g.gene) +
      '" type="button">' +
      e(g.symbol || g.gene) +
      "</button>"
    );
  }
  function genePicker(ctx) {
    return (
      '<form id="gene-form" class="toolbar"><label for="gene-search">Find a gene</label><input type="search" id="gene-search" placeholder="Gene symbol or feature ID" autocomplete="off" maxlength="160">' +
      '<button type="submit">Select gene</button></form><div id="gene-suggestions" class="actions" aria-live="polite"></div><p class="note">' +
      (ctx.caseId !== "fixture"
        ? "Search all " + ctx.genes.length.toLocaleString() + " fitted feature IDs or their available HGNC symbols."
        : "Search the 216 fitted synthetic features, including fixture-001 and fixture-025.") +
      "</p>"
    );
  }
  function pairTable(ctx) {
    const { g, d } = ctx,
      contrast = d.design.contrast;
    return (
      table(
        [
          "Subject",
          "Reference count",
          "Target count",
          "Normalized reference",
          "Normalized target",
          "Log₂ ratio¹",
        ],
        d.subjects.map((subject) => {
          const i = d.samples.findIndex(
            (s) => s.subject_id === subject && s.condition === contrast.reference,
          );
          const j = d.samples.findIndex((s) => s.subject_id === subject && s.condition === contrast.target);
          const a = g.counts[i] / d.samples[i].size_factor,
            b = g.counts[j] / d.samples[j].size_factor;
          return [e(subject), g.counts[i], g.counts[j], f(a, 5), f(b, 5), f(Math.log2((b + 1) / (a + 1)), 4)];
        }),
        "Counts for each biological pair",
      ) + '<p class="note">¹ Descriptive ratio uses one normalized count as a pseudocount.</p>'
    );
  }
  function pairedFigure(ctx) {
    const { g, d, state } = ctx;
    return (
      '<section class="figure-dark"><div class="eyebrow">Paired expression</div><div class="gene-heading"><h2>' +
      e(g.symbol || g.gene) +
      '</h2><small style="color:#c5dbca">' +
      e(g.symbol ? g.gene : "") +
      "</small></div>" +
      '<div class="plot">' +
      C.paired(d, g, state.norm) +
      '</div><div class="toolbar">' +
      control(
        "Scale",
        "norm",
        [
          ["normalized", "Normalized counts"],
          ["raw", "Raw counts"],
          ["log", "Log₂ normalized + 1"],
        ],
        state.norm,
      ) +
      '<span class="note">One line per biological pair</span></div></section>'
    );
  }
  function overview(ctx) {
    const { d, g, caseId } = ctx,
      cc = d.fit.feature_counts;
    const evidence =
      caseId === "airway"
        ? "These are four human cell lines from the original airway count assay."
        : caseId === "parathyroid" ? "The paired cultures come from four patients at 48 hours. Two technical runs of one DPN sample were summed before fitting."
        : "This fixed-seed experiment contains 24 upregulated and 24 downregulated features by construction.";
    const featured =
      caseId === "airway" ? ["FKBP5", "DUSP1", "CRISPLD2"] :
      caseId === "parathyroid" ? ["PTH", "CASR", "VDR"] : ["fixture-001", "fixture-025", "fixture-049"];
    return (
      facts([
        [cc.raw.toLocaleString(), "Input features"],
        [cc.retained.toLocaleString(), "Fitted features"],
        [d.subjects.length, "Biological pairs"],
        ["3", "Fitted methods"],
      ]) +
      '<div class="hero-grid">' +
      pairedFigure(ctx) +
      '<section class="panel"><div class="eyebrow">Feature estimate</div><h2>' +
      e(g.symbol || g.gene) +
      '</h2><div class="big-num">' +
      (g.lfc > 0 ? "+" : "") +
      f(g.lfc, 4) +
      '</div><p class="dim">DESeq2 log₂ fold change</p><div class="hero-notes"><div><span>Contrast</span><strong>' +
      e(d.design.contrast.target + " / " + d.design.contrast.reference) +
      "</strong></div>" +
      "<div><span>Wald standard error</span><strong>" +
      f(g.se, 4) +
      "</strong></div><div><span>Adjusted p-value</span><strong>" +
      sci(g.q) +
      '</strong></div></div><div class="toolbar">' +
      link("expression", "Inspect gene") +
      "</div></section></div>" +
      '<div class="section-head"><h2>Follow a feature through the fit</h2></div><div class="grid2">' +
      panel(
        "Select a measured gene",
        genePicker(ctx) +
          '<div class="actions">' +
          featured
            .map((x) => {
              const a = ctx.genes.find((q) => (q.symbol || q.gene) === x);
              return a ? geneButton(a) : "";
            })
            .join("") +
          "</div>",
      ) +
      panel(
        "Study design",
        "<p>" +
          e(evidence) +
          "</p><p>Each subject contributes both conditions. The paired model estimates a common treatment effect after accounting for subject differences.</p>" +
          '<div class="actions">' +
          link("design", "Inspect the pair grid") +
          link("compare", "Compare recorded runs") +
          "</div>",
      ) +
      "</div>"
    );
  }
  function expression(ctx) {
    const { d, g } = ctx;
    const estimates = [
      ["DESeq2", g.lfc, g.p, g.q],
      ["edgeR QL", g.edge, g.edge_p, g.edge_q],
      ["limma-voom", g.voom, g.voom_p, g.voom_q],
    ];
    return (
      panel(
        "Gene lookup",
        genePicker(ctx) +
          '<div class="gene-heading"><h2>' +
          e(g.symbol || g.gene) +
          '</h2><span class="mono">' +
          e(g.gene) +
          "</span></div><p>" +
          e(g.name || "Seeded feature") +
          (g.hgnc ? " · " + e(g.hgnc) : "") +
          "</p>",
      ) +
      '<div class="hero-grid spacer">' +
      pairedFigure(ctx) +
      panel(
        "Estimated effects",
        table(
          ["Method", "Log₂ FC", "Raw p", "Adjusted p"],
          estimates.map((x) => [x[0], f(x[1], 5), sci(x[2]), sci(x[3])]),
          "Three estimates for the selected gene",
        ) +
          '<p class="note">DESeq2 normal-approximation 95% interval: ' +
          f(g.lfc - 1.96 * g.se, 4) +
          " to " +
          f(g.lfc + 1.96 * g.se, 4) +
          ".</p>" +
          '<div class="actions">' +
          link("influence", "Omit a pair") +
          link("methods", "Compare all genes") +
          "</div>",
      ) +
      "</div>" +
      '<div class="spacer">' +
      panel(
        "Counts behind the estimate",
        pairTable(ctx) + '<button type="button" data-export="gene">Download this gene (TSV)</button>',
      ) +
      "</div>"
    );
  }
  const methods = [
    ["lfc", "q", "p", "DESeq2"],
    ["edge", "edge_q", "edge_p", "edgeR"],
    ["voom", "voom_q", "voom_p", "limma-voom"],
  ];
  function ranked(ctx, field, order, limit = 15) {
    return [...ctx.genes]
      .filter((g) => g[field] != null)
      .sort((a, b) => order * (a[field] - b[field]) || a.gene.localeCompare(b.gene))
      .slice(0, limit);
  }
  function diagnostics(ctx) {
    const { d, g, state, genes } = ctx,
      method = methods[state.method],
      [effect, q, p, name] = method,
      volcano = state.axes === "volcano";
    const threshold = Number(state.alpha),
      minimum = Number(state.effectMin);
    const called = (v) => v[q] != null && v[q] <= threshold && Math.abs(v[effect]) >= minimum;
    const points = genes
      .filter((v) => v[effect] != null && (!volcano || v[p] != null))
      .map((v) => ({
        x: volcano ? v[effect] : Math.log2(v.mean + 1),
        y: volcano ? -Math.log10(Math.max(v[p], 1e-300)) : v[effect],
        gene: v.gene,
        color: called(v) ? (v[effect] >= 0 ? "#a55632" : "#18694c") : "#a5b6a6",
      }));
    const chosen = genes.filter(called).sort((a, b) => a[q] - b[q] || a.gene.localeCompare(b.gene));
    const filters = d.filters.filter((row) => row.min_count === Number(state.minCount));
    const hist = d.histograms[name],
      plot = C.cartesian("gene-scatter", points, g.gene, {
        x: volcano ? "Log₂ fold change" : "Log₂(DESeq2 base mean + 1)",
        y: volcano ? "−log₁₀(raw p-value)" : "Log₂ fold change",
      });
    return (
      panel(
        "Effect and significance",
        '<div class="toolbar">' +
          control(
            "Plot",
            "axes",
            [
              ["volcano", "Volcano"],
              ["ma", "Mean versus effect"],
            ],
            state.axes,
          ) +
          control(
            "Method",
            "method",
            methods.map((m, i) => [i, m[3]]),
            state.method,
          ) +
          control(
            "Adjusted p ≤",
            "alpha",
            [
              [0.01, "0.01"],
              [0.05, "0.05"],
              [0.1, "0.10"],
            ],
            state.alpha,
          ) +
          control(
            "|Log₂ FC| ≥",
            "effectMin",
            [
              [0, "0"],
              [0.5, "0.5"],
              [1, "1"],
              [2, "2"],
            ],
            state.effectMin,
          ) +
          '</div><div class="plot">' +
          plot +
          "</div>" +
          '<div class="legend"><span><i class="key" style="--tone:#a55632"></i>Up</span><span><i class="key"></i>Down</span><span><i class="key" style="--tone:#a5b6a6"></i>Outside thresholds</span></div>' +
          '<p class="note">Click a point to select its gene. ' +
          points.length.toLocaleString() +
          " measured points. " +
          chosen.length.toLocaleString() +
          " satisfy the current thresholds.</p>" +
          '<div class="actions">' +
          link("expression", "Open selected gene") +
          '<button type="button" data-export="filtered">Download filtered genes (TSV)</button></div>',
      ) +
      '<div class="grid2 spacer">' +
      panel(
        "Raw p-value distribution",
        '<div class="plot">' +
          C.histogram(hist.bins, "Raw p-value bins", "#368068") +
          '</div><p class="note">' +
          hist.observed.toLocaleString() +
          " observed · " +
          hist.missing +
          " missing · 20 equal bins.</p>",
      ) +
      panel(
        "Count filter sensitivity",
        '<div class="toolbar">' +
          control(
            "Read count ≥",
            "minCount",
            [
              [1, "1"],
              [5, "5"],
              [10, "10"],
              [20, "20"],
              [50, "50"],
            ],
            state.minCount,
          ) +
          "</div>" +
          table(
            ["Required samples", "Retained genes"],
            filters.map((v) => [v.min_samples, v.retained.toLocaleString()]),
            "Retained gene counts at alternative filters",
          ) +
          '<p class="note">The registered fit requires at least 10 reads in two samples. Alternative thresholds count eligible features without refitting.</p>',
      ) +
      "</div>" +
      '<div class="spacer">' +
      panel(
        "Genes passing the current thresholds",
        table(
          ["Gene", "Log₂ FC", "Adjusted p"],
          chosen.slice(0, 15).map((x) => [geneButton(x), f(x[effect], 5), sci(x[q])]),
          "Top passing genes",
        ) +
          '<p class="note">Showing ' +
          Math.min(15, chosen.length) +
          " of " +
          chosen.length.toLocaleString() +
          " in adjusted p-value order.</p>",
      ) +
      "</div>"
    );
  }
  function correlationCell(value) {
    if (value == null) return "—";
    const intensity = Math.pow(Math.max(0, value), 10);
    const rgb = [228 - 173 * intensity, 239 - 111 * intensity, 220 - 119 * intensity].map(Math.round);
    const linear = rgb.map((v) => {
      const channel = v / 255;
      return channel <= 0.04045 ? channel / 12.92 : Math.pow((channel + 0.055) / 1.055, 2.4);
    });
    const light = 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2];
    const ink = light > 0.179 ? "#000" : "#fff";
    return '<span class="matrix-cell" style="background:rgb(' + rgb.join(",") + ');color:' + ink + '">' + value.toFixed(3) + "</span>";
  }
  function samples(ctx) {
    const { d } = ctx,
      ids = d.samples.map((x) => x.sample_id);
    const heat = d.correlations.map((r, i) => [
      e(ids[i]),
      ...r.map(correlationCell),
    ]);
    return (
      '<div class="grid2">' +
      panel(
        "Principal components",
        '<div class="plot">' +
          C.pca(d) +
          '</div><p class="note">' +
          d.fit.pca.features +
          " variable features, log₂(normalized counts + 1). Lines join the two samples from each subject.</p>",
      ) +
      panel(
        "Paired library balance",
        table(
          ["Subject", "Target / reference depth", "Pearson r"],
          d.pairs.map((p) => [e(p.subject), f(p.ratio_raw_library, 4), f(p.pearson_log_normalized, 5)]),
          "Paired library ratios and correlation",
        ) +
          '<p class="note">Correlation uses every retained feature after size-factor normalization and a log₂(x + 1) transform.</p>',
      ) +
      "</div>" +
      '<div class="spacer">' +
      panel(
        "Sample correlation matrix",
        table(["Sample", ...ids], heat, "Sample Pearson correlation matrix"),
      ) +
      "</div>" +
      '<div class="spacer">' +
      panel(
        "Normalization ledger",
        table(
          [
            "Sample",
            "Subject",
            "Condition",
            "Raw reads",
            "Retained reads",
            "DESeq2 size factor",
            "TMM factor",
            "PC1",
            "PC2",
          ],
          d.samples.map((s) => [
            e(s.sample_id),
            e(s.subject_id),
            e(s.condition),
            s.raw_library_size.toLocaleString(),
            s.retained_library_size.toLocaleString(),
            f(s.size_factor, 5),
            f(s.tmm_factor, 5),
            f(s.pc1, 4),
            f(s.pc2, 4),
          ]),
          "Sample-level normalization and component scores",
        ),
      ) +
      "</div>"
    );
  }
  function methodView(ctx) {
    const { d, g, genes, state } = ctx,
      i = Number(state.pairMethod),
      combo = [
        [0, 1],
        [0, 2],
        [1, 2],
      ][i],
      left = methods[combo[0]],
      right = methods[combo[1]],
      a = d.agreement[i];
    const points = genes
      .filter((x) => x[left[0]] != null && x[right[0]] != null)
      .map((x) => ({
        x: x[left[0]],
        y: x[right[0]],
        gene: x.gene,
        color: x[left[0]] * x[right[0]] < 0 ? "#b4643e" : "#538c75",
      }));
    const diffs = genes
      .filter((x) => x[left[0]] != null && x[right[0]] != null)
      .sort((x, y) => Math.abs(y[left[0]] - y[right[0]]) - Math.abs(x[left[0]] - x[right[0]]));
    return (
      panel(
        "Method agreement",
        '<div class="toolbar">' +
          control(
            "Methods",
            "pairMethod",
            [
              [0, "DESeq2 × edgeR"],
              [1, "DESeq2 × limma-voom"],
              [2, "edgeR × limma-voom"],
            ],
            i,
          ) +
          "</div>" +
          facts([
            [f(a.effect_spearman, 5), "Spearman correlation"],
            [a.opposed_nonzero.toLocaleString(), "Opposite effect signs"],
            [a.called_both.toLocaleString(), "Called by both at 5%"],
            [f(a.jaccard_called, 3), "Discovery Jaccard"],
          ]) +
          '<div class="plot">' +
          C.cartesian("method-scatter", points, g.gene, {
            x: left[3] + " log₂ fold change",
            y: right[3] + " log₂ fold change",
            diagonal: true,
          }) +
          "</div>" +
          '<p class="note">Orange points have opposite effect signs. The dashed diagonal marks identical estimates. Click a gene to follow its counts.</p>',
      ) +
      '<div class="grid2 spacer">' +
      panel(
        "Calls at adjusted p ≤ 0.05",
        table(
          ["Set", "Features"],
          [
            [e(left[3]) + " only", a.left_only],
            [e(right[3]) + " only", a.right_only],
            ["Both", a.called_both],
            ["Neither", a.neither],
          ],
          "Call overlap",
        ) +
          '<p class="note">' +
          a.comparable_adjusted_p.toLocaleString() +
          " features have an adjusted p-value in both methods.</p>",
      ) +
      panel(
        "Largest absolute effect differences",
        table(
          ["Gene", left[3], right[3], "Difference"],
          diffs
            .slice(0, 8)
            .map((v) => [
              geneButton(v),
              f(v[left[0]], 4),
              f(v[right[0]], 4),
              f(Math.abs(v[left[0]] - v[right[0]]), 4),
            ]),
          "Largest disagreements",
        ),
      ) +
      "</div>"
    );
  }
  function influence(ctx) {
    const { d, g, genes, state } = ctx,
      ends = g.omit.filter(Number.isFinite);
    const ranking = genes
      .map((v) => ({
        v,
        maximum: Math.max(0, ...v.omit.filter(Number.isFinite).map((x) => Math.abs(x - v.lfc))),
        flipped: v.omit.some((x) => x != null && x * v.lfc < 0),
      }))
      .filter((x) => !state.flipsOnly || x.flipped)
      .sort((a, b) => b.maximum - a.maximum);
    const vals = g.omit.map((v, i) => [
      e(d.subjects[i]),
      v == null ? "Absent" : f(v, 6),
      v == null ? "—" : f(v - g.lfc, 4),
      v == null ? "—" : v * g.lfc < 0 ? tag("Reversed", true) : "Same",
    ]);
    return (
      panel(
        "Leave one pair out",
        genePicker(ctx) +
          '<div class="gene-heading"><h2>' +
          e(g.symbol || g.gene) +
          '</h2><span class="mono">' +
          e(g.gene) +
          "</span></div>" +
          "<p>Each refit omits one whole subject. The original fit uses " +
          d.subjects.length +
          " pairs. Remaining fits overlap.</p>" +
          facts([
            [f(g.lfc, 5), "Full fit log₂ FC"],
            [ends.length + "/" + d.subjects.length, "Available refits"],
            [ends.length ? f(Math.min(...ends), 5) : "—", "Lowest refit"],
            [ends.length ? f(Math.max(...ends), 5) : "—", "Highest refit"],
          ]) +
          table(
            ["Pair omitted", "Log₂ FC", "Change from full fit", "Sign"],
            vals,
            "Effects across paired omissions",
          ) +
          '<p class="note">The observed range describes sensitivity to these subjects. Each refit reapplies the original count filter.</p>',
      ) +
      '<div class="spacer">' +
      panel(
        "Most sensitive features",
        '<label><input type="checkbox" id="flips-only" ' +
          (state.flipsOnly ? "checked" : "") +
          "> Show features with an opposite-sign refit</label>" +
          table(
            ["Gene", "Full effect", "Largest absolute change", "Sign reversal"],
            ranking
              .slice(0, 15)
              .map((x) => [
                geneButton(x.v),
                f(x.v.lfc, 4),
                f(x.maximum, 4),
                x.flipped ? tag("Yes", true) : "No",
              ]),
            "Pair influence ranking",
          ) +
          '<p class="note">' +
          ranking.length.toLocaleString() +
          " matching features. Ranking uses the measured refits.</p>",
      ) +
      "</div>"
    );
  }
  return {
    table,
    panel,
    tag,
    opts,
    control,
    facts,
    link,
    geneButton,
    genePicker,
    overview,
    expression,
    diagnostics,
    samples,
    methodView,
    influence,
    methods,
  };
})();
