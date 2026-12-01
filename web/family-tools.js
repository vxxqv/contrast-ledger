"use strict";
globalThis.LedgerFamilies = (() => {
  const V = LedgerExpression,
    C = LedgerCharts,
    e = C.escape;
  const logs = [0];
  function tail(n, k, m, x) {
    for (let i = logs.length; i <= n; i++) logs.push(logs[i - 1] + Math.log(i));
    if (x <= Math.max(0, m - n + k)) return 1;
    const choose = (a, b) => logs[a] - logs[b] - logs[a - b];
    let v = choose(k, x) + choose(n - k, m - x) - choose(n, m),
      peak = v,
      terms = [v];
    for (let i = x; i < Math.min(k, m); i++) {
      v += Math.log(k - i) + Math.log(m - i) - Math.log(i + 1) - Math.log(n - k - m + i + 1);
      terms.push(v);
      peak = Math.max(peak, v);
    }
    return Math.min(1, Math.exp(peak) * terms.reduce((sum, value) => sum + Math.exp(value - peak), 0));
  }
  function adjust(rows) {
    let running = 1;
    const sorted = [...rows].sort((a, b) => a.p - b.p);
    for (let i = sorted.length - 1; i >= 0; i--) {
      running = Math.min(running, (sorted[i].p * sorted.length) / (i + 1));
      sorted[i].q = running;
    }
    return sorted;
  }
  function compute(ctx, groups, minimum) {
    const method = V.methods[Number(ctx.state.familyMethod)],
      [fx, q] = method,
      threshold = Number(ctx.state.familyAlpha),
      direction = ctx.state.familyDirection;
    const universe = new Set(),
      selected = new Set();
    ctx.genes.forEach((g, i) => {
      if (g[q] == null || g[fx] == null) return;
      universe.add(i);
      if (
        g[q] <= threshold &&
        (direction === "any" || (direction === "up" && g[fx] > 0) || (direction === "down" && g[fx] < 0))
      )
        selected.add(i);
    });
    const rows = [];
    for (const group of groups) {
      const members = group.members.filter((i) => universe.has(i));
      if (members.length < minimum || (minimum === 8 && members.length > 400)) continue;
      const hits = members.filter((i) => selected.has(i)),
        expected = (members.length * selected.size) / universe.size;
      rows.push({
        name: group.name,
        source: group.source_size,
        tested: members.length,
        hits,
        expected,
        fold: expected ? hits.length / expected : null,
        p: tail(universe.size, selected.size, members.length, hits.length),
        q: null,
      });
    }
    return { rows: adjust(rows), universe: universe.size, selected: selected.size };
  }
  function parseCustom(ctx, value) {
    const mapped = new Map();
    ctx.genes.forEach((g, i) => {
      mapped.set(g.gene.toUpperCase(), i);
      if (g.symbol) mapped.set(g.symbol.toUpperCase(), i);
    });
    const groups = [],
      unmatched = [],
      names = new Set();
    for (const text of value.split(/\r?\n/).filter((x) => x.trim())) {
      const fields = text.split("\t");
      if (fields.length !== 2 || !fields[0].trim() || !fields[1].trim())
        throw Error("Use one set name, a tab and a list of IDs on each line.");
      const name = fields[0].trim();
      if (names.has(name)) throw Error("Each set name must be unique.");
      names.add(name);
      const ids = [
          ...new Set(
            fields[1]
              .split(/[\s,;]+/)
              .filter(Boolean)
              .map((id) => id.toUpperCase()),
          ),
        ],
        found = new Set();
      for (const id of ids) {
        if (mapped.has(id)) found.add(mapped.get(id));
        else unmatched.push(id);
      }
      groups.push({
        name,
        members: [...found],
        source_size: ids.filter((id) => !mapped.has(id)).length + found.size,
      });
    }
    if (!groups.length) throw Error("Enter at least one gene set.");
    return { groups, unmatched: [...new Set(unmatched)] };
  }
  let last = null;
  function view(ctx) {
    const builtins = CL_FAMILIES[ctx.caseId],
      custom = ctx.state.familyCustom?.[ctx.caseId],
      result = compute(ctx, custom ? custom.groups : builtins.families, custom ? 1 : 8);
    last = result;
    const limit = 30,
      focus = result.rows.find((r) => r.name === ctx.state.familyFocus) || result.rows[0];
    const rows = result.rows
      .slice(0, limit)
      .map((r) => [
        '<button type="button" class="table-button" data-family="' +
          e(r.name) +
          '">' +
          e(r.name) +
          "</button>",
        r.tested,
        r.hits.length,
        C.fmt(r.expected, 4),
        C.fmt(r.fold, 4),
        C.scientific(r.p),
        C.scientific(r.q),
      ]);
    const label = ctx.caseId === "fixture" ? "Known synthetic sets" : "HGNC gene families";
    const controls =
      V.control(
        "Method",
        "familyMethod",
        V.methods.map((r, i) => [i, r[3]]),
        ctx.state.familyMethod,
      ) +
      V.control(
        "Adjusted gene p ≤",
        "familyAlpha",
        [
          [0.01, "0.01"],
          [0.05, "0.05"],
          [0.1, "0.10"],
        ],
        ctx.state.familyAlpha,
      ) +
      V.control(
        "Selected effects",
        "familyDirection",
        [
          ["any", "Both directions"],
          ["up", "Upregulated"],
          ["down", "Downregulated"],
        ],
        ctx.state.familyDirection,
      );
    let members = focus
      ? "<h3>" +
        e(focus.name) +
        "</h3><p>" +
        focus.hits.length +
        " selected genes among " +
        focus.tested +
        " measured members. " +
        (focus.source - focus.tested) +
        ' source IDs are outside this background.</p><div class="actions">' +
        focus.hits
          .slice(0, 28)
          .map((i) => V.geneButton(ctx.genes[i]))
          .join(" ") +
        '</div><p class="note">The export includes all member hits.</p>'
      : "<p>No sets meet the current inclusion criteria.</p>";
    return (
      V.panel(
        custom ? "Your gene sets" : label,
        '<p>Test whether a family contains more selected genes than expected among features with a measured effect and adjusted p-value. All eligible sets enter the multiple-testing correction.</p><div class="toolbar">' +
          controls +
          "</div>" +
          V.facts([
            [result.universe.toLocaleString(), "Measured background"],
            [result.selected.toLocaleString(), "Selected genes"],
            [result.rows.length, "Sets tested"],
            [result.rows.filter((r) => r.q <= 0.05).length, "Sets at BH ≤ 0.05"],
          ]) +
          V.table(
            ["Family", "Tested", "Hits", "Expected", "Fold enrichment", "Upper-tail p", "BH adjusted p"],
            rows,
            "Gene-set over-representation",
          ) +
          '<div class="toolbar"><button id="family-download" type="button">Download all sets (TSV)</button></div><p class="note">Showing up to ' +
          limit +
          " sets. " +
          (custom
            ? "Custom sets require at least one measured member."
            : "Reference sets contain 8–400 measured members.") +
          " The hypergeometric test assumes exchangeable genes. Shared regulation can violate that assumption.</p>",
      ) +
      '<div class="grid2 spacer">' +
      V.panel("Inspect the selected family", members) +
      V.panel(
        "Test your own gene sets",
        '<p>Use one line per set. Separate its name from its gene list with a tab. IDs and matched gene symbols are accepted.</p><label for="family-input">Named gene sets</label>' +
          '<textarea id="family-input" spellcheck="false">' +
          e(
            custom?.text ||
              (ctx.caseId !== "fixture"
                ? "Response panel\tFKBP5 DUSP1 CRISPLD2"
                : "Planted subset\tfixture-001 fixture-002 fixture-003"),
          ) +
          "</textarea>" +
          '<div class="toolbar"><button type="button" id="family-apply">Test custom sets</button><button type="button" id="family-reset">Use reference sets</button></div><p id="family-feedback" role="status">' +
          (custom && custom.unmatched.length ? e("Unmatched: " + custom.unmatched.join(", ")) : "") +
          "</p>",
      ) +
      "</div>"
    );
  }
  function download() {
    const heading = ["set", "tested", "hits", "expected", "fold_enrichment", "p", "bh", "gene_ids"];
    return (
      [
        heading.join("\t"),
        ...last.rows.map((r) =>
          [
            r.name,
            r.tested,
            r.hits.length,
            r.expected,
            r.fold ?? "NA",
            r.p,
            r.q,
            r.hits
              .map((i) => globalThis.CL_DATA[document.getElementById("dataset").value].genes[i][0])
              .join("|"),
          ].join("\t"),
        ),
      ].join("\n") + "\n"
    );
  }
  return { view, parseCustom, tail, adjust, compute, download };
})();
