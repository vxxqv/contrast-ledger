"use strict";
globalThis.LedgerSensitivity = (() => {
  const V = LedgerExpression,
    C = LedgerCharts,
    { panel, facts, table, control } = V,
    { escape: e, fmt: f } = C;
  const names = ["DESeq2 median ratio", "TMM effective library", "Total library"],
    keys = ["size_factor", "effective_tmm_library_size", "raw_library_size"],
    colors = ["#244e50", "#ae603c", "#889d6d"];
  function factors(samples, key) {
    const vals = samples.map((x) => x[key]);
    const center = Math.exp(vals.reduce((s, v) => s + Math.log(v), 0) / vals.length);
    return vals.map((x) => x / center);
  }
  function normalization(ctx) {
    const { d, g } = ctx,
      subject = d.subjects,
      scale = keys.map((key) => factors(d.samples, key));
    const byMethod = scale.map((factors) =>
      subject.map((s) => {
        const i = d.samples.findIndex(
            (x) => x.subject_id === s && x.condition === d.design.contrast.reference,
          ),
          j = d.samples.findIndex((x) => x.subject_id === s && x.condition === d.design.contrast.target);
        return Math.log2(1 + g.counts[j] / factors[j]) - Math.log2(1 + g.counts[i] / factors[i]);
      }),
    );
    const max = Math.max(0.1, ...byMethod.flat().map(Math.abs)),
      xx = (i) => 90 + 110 * i,
      yy = (v) => 123 - (93 * v) / max;
    let mark = C.line(50, yy(0), 508, yy(0), "#9daba0", 1);
    for (let j = 0; j < 3; j++) {
      mark +=
        '<polyline points="' +
        byMethod[j].map((v, i) => xx(i) + "," + yy(v)).join(" ") +
        '" fill="none" stroke="' +
        colors[j] +
        '" stroke-width="2"/>';
      mark += byMethod[j]
        .map(
          (v, i) =>
            '<circle cx="' +
            xx(i) +
            '" cy="' +
            yy(v) +
            '" r="4" fill="' +
            colors[j] +
            '"><title>' +
            e(names[j] + ", " + subject[i] + ": " + f(v, 4)) +
            "</title></circle>",
        )
        .join("");
    }
    mark +=
      C.text(14, 32, "+" + f(max, 2)) +
      C.text(14, yy(0) + 4, "0") +
      C.text(14, 219, "−" + f(max, 2)) +
      subject.map((s, i) => C.text(xx(i), 244, s, "middle")).join("");
    return (
      V.genePicker(ctx) +
      panel(
        "Within-pair expression under three normalizations",
        C.svg(546, 257, mark, "Target-minus-reference log₂ normalized expression by subject and method") +
          table(
            ["Biological pair", ...names],
            subject.map((s, i) => [e(s), ...byMethod.map((row) => f(row[i], 5))]),
          ) +
          '<p class="note">Each library factor is divided by its geometric mean across samples. Differences are log₂(1 + count / factor) in target minus reference. These are descriptive paired changes. The fitted model estimate is available in Gene explorer.</p>',
      ) +
      panel(
        "Normalization factors",
        table(
          ["Sample", ...names],
          d.samples.map((s, i) => [e(s.sample_id), ...scale.map((row) => f(row[i], 6))]),
        ) +
          '<p class="note">TMM uses edgeR’s measured effective library size for the retained genes. Total library uses all raw features. Centring puts the three factor sets on a common scale.</p>',
      )
    );
  }
  const methods = [
    ["DESeq2", "lfc", "q"],
    ["edgeR QL", "edge", "edge_q"],
    ["limma-voom", "voom", "voom_q"],
  ];
  function decide(a, q, alpha) {
    return !Number.isFinite(q) || !Number.isFinite(a)
      ? "Missing"
      : q > alpha
        ? "Uncalled"
        : a > 0
          ? "Up"
          : a < 0
            ? "Down"
            : "Zero";
  }
  const statuses = ["Up", "Down", "Uncalled", "Missing", "Zero"];
  let selectedRows = [];
  function transitionTSV() {
    return selectedRows.map((row) => row.map((x) => x ?? "NA").join("\t")).join("\n") + "\n";
  }
  function switches(ctx) {
    const a = Number(ctx.state.switchA || 0),
      b = Number(ctx.state.switchB ?? 1),
      alpha = Number(ctx.state.switchAlpha || 0.05),
      left = methods[a],
      right = methods[b];
    const from = ctx.state.switchFrom || "All",
      to = ctx.state.switchTo || "All";
    const full = ctx.genes.map((g) => ({
      g,
      x: decide(g[left[1]], g[left[2]], alpha),
      y: decide(g[right[1]], g[right[2]], alpha),
    }));
    const tally = Object.fromEntries(
      statuses.map((x) => [x, Object.fromEntries(statuses.map((y) => [y, 0]))]),
    );
    full.forEach((o) => tally[o.x][o.y]++);
    const transitions = full.filter((r) => (from === "All" || r.x === from) && (to === "All" || r.y === to));
    const diff = (r) =>
      Number.isFinite(r.g[left[1]]) && Number.isFinite(r.g[right[1]]) ? r.g[right[1]] - r.g[left[1]] : null;
    transitions.sort(
      (a, b) => Math.abs(diff(b) ?? 0) - Math.abs(diff(a) ?? 0) || a.g.gene.localeCompare(b.g.gene),
    );
    const opts = methods.map((x, i) => [i, x[0]]),
      states = ["All", ...statuses].map((x) => [x, x]);
    let grid = C.text(45, 24, e(left[0]) + " ↓") + C.text(300, 24, e(right[0]) + " →", "middle");
    const mx = Math.max(1, ...Object.values(tally).flatMap(Object.values));
    statuses.forEach((x, i) => {
      grid += C.text(74, 67 + i * 38, x, "end") + C.text(123 + i * 71, 44, x, "middle");
      statuses.forEach((y, j) => {
        const count = tally[x][y],
          tone = y === "Missing" || x === "Missing" ? "#97745e" : x === y ? "#236351" : "#ad643d";
        grid +=
          '<rect x="' +
          (88 + 71 * j) +
          '" y="' +
          (50 + i * 38) +
          '" width="68" height="34" rx="2" fill="' +
          tone +
          '" opacity="' +
          (0.08 + (0.84 * Math.log1p(count)) / Math.log1p(mx)) +
          '"><title>' +
          e(x + " to " + y + ": " + count) +
          '</title></rect><text x="' +
          (123 + 71 * j) +
          '" y="' +
          (72 + i * 38) +
          '" text-anchor="middle" style="fill:' +
          (count > Math.sqrt(mx) ? "white" : "#182b25") +
          '">' +
          count.toLocaleString() +
          "</text>";
      });
    });
    selectedRows = [
      ["gene_id", "symbol", "from_call", "to_call", "from_effect", "to_effect", "delta"],
      ...transitions.map((r) => [r.g.gene, r.g.symbol, r.x, r.y, r.g[left[1]], r.g[right[1]], diff(r)]),
    ];
    return (
      panel(
        "Signed decision changes",
        '<div class="toolbar">' +
          control("From method", "switchA", opts, a) +
          control("To method", "switchB", opts, b) +
          control(
            "Maximum adjusted p",
            "switchAlpha",
            [
              [0.01, "0.01"],
              [0.05, "0.05"],
              [0.1, "0.10"],
            ],
            alpha,
          ) +
          "</div>" +
          C.svg(478, 256, grid, "Signed discovery transitions across two methods") +
          facts([
            [full.length.toLocaleString(), "Retained features"],
            [full.filter((r) => r.x !== r.y).length.toLocaleString(), "Changed category"],
            [tally.Up.Down + tally.Down.Up, "Opposite significant directions"],
          ]) +
          '<p class="note">Up and down require a signed finite effect and an adjusted p at or below the selected threshold. Every retained feature appears in exactly one cell.</p>',
      ) +
      panel(
        "Inspect a transition",
        '<div class="toolbar">' +
          control("From category", "switchFrom", states, from) +
          control("To category", "switchTo", states, to) +
          "</div>" +
          "<p>" +
          transitions.length.toLocaleString() +
          " matching features. The table shows up to 30, ordered by absolute change in log₂ fold change.</p>" +
          table(
            ["Feature", "From", "To", "From effect", "To effect", "Difference"],
            transitions
              .slice(0, 30)
              .map((r) => [
                e(r.g.symbol || r.g.gene),
                r.x,
                r.y,
                f(r.g[left[1]], 4),
                f(r.g[right[1]], 4),
                f(diff(r), 4),
              ]),
          ) +
          '<button id="transitions-download">Download all matching features</button>',
      )
    );
  }
  return { normalization, switches, factors, decide, transitionTSV };
})();
