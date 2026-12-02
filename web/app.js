"use strict";
(() => {
  const V = LedgerExpression,
    E = LedgerEvidence,
    C = LedgerCharts,
    e = C.escape;
  const pages = {
    overview: ["Study overview", "M3 4h7v7H3z M14 4h7v7h-7z M3 15h7v5H3z M14 15h7v5h-7z", V.overview],
    design: ["Design debugger", "M3 5h18v14H3z M3 10h18 M9 5v14 M15 5v14", E.design],
    expression: ["Gene explorer", "M3 17l5-5 4 2 7-8 M3 5v15h18 M8 9v6 M16 5v6", V.expression],
    diagnostics: ["Fit diagnostics", "M3 19h18 M4 17l4-9 4 5 3-9 5 13", V.diagnostics],
    samples: ["Sample structure", "M4 17l6-10 8 8 M4 17l14-2 M3 17h2 M9 7h2 M17 15h2", V.samples],
    composition: ["Library composition", "M3 5v15h18 M4 19c8 0 12-4 16-14", LedgerStudies.libraryView],
    matching: ["Pairing similarity", "M5 5l14 14 M5 12l14-7 M5 19l14-7", LedgerMatching.view],
    heatmap: [
      "Gene panel heatmap",
      "M3 4h18v15H3z M3 9h18 M3 14h18 M9 4v15 M15 4v15",
      LedgerStudies.heatmap,
    ],
    atlas: ["Cross-study atlas", "M3 4v15h18 M7 14l4-6 4 5 5-8", LedgerStudies.atlas],
    ranks: ["Cross-study rank overlap", "M3 4h17v15H3z M3 10h17 M10 4v15", LedgerRankOverlap.view],
    cultures: ["Culture study design", "M3 4h18v15H3z M3 9h18 M8 4v15 M15 4v15", LedgerCultures.design],
    treatment: [
      "Treatment effect profiles",
      "M3 6h15 M7 3v6 M6 13h15 M16 10v6 M3 19h15",
      LedgerCultures.profiles,
    ],
    treatmentpanel: ["Treatment gene panels", "M3 4h18v15H3z M3 9h18 M9 4v15 M15 4v15", LedgerCulturePanel.view],
    methods: [
      "Method agreement",
      "M3 4v16h18 M6 16l12-10 M7 12h1 M12 9h1 M16 13h1 M19 7h1",
      V.methodView,
    ],
    scales: [
      "Normalization sensitivity",
      "M3 6h18 M3 12h18 M3 18h18 M8 3v6 M15 9v6 M10 15v6",
      LedgerSensitivity.normalization,
    ],
    switches: ["Signed method changes", "M4 4h15v15H4z M4 9h15 M9 4v15", LedgerSensitivity.switches],
    intersections: [
      "Discovery sets",
      "M3 5h7v6H3z M8 9h8v6H8z M14 13h7v6h-7z",
      LedgerDiscovery.intersections,
    ],
    intervals: [
      "Effect intervals",
      "M3 7h17 M3 4v6 M20 4v6 M10 5v4 M5 17h13 M9 14v6",
      LedgerDiscovery.intervals,
    ],
    families: [
      "Gene-set tests",
      "M5 6h4v4H5z M15 4h4v4h-4z M12 15h5v5h-5z M9 8l6-2 M8 10l5 5 M17 8l-2 7",
      LedgerFamilies.view,
    ],
    influence: ["Pair influence", "M4 6h16 M4 12h16 M4 18h16 M8 4v4 M16 10v4 M11 16v4", V.influence],
    stability: ["Refit discovery stability", "M4 5h16 M4 11h12 M4 17h8", LedgerRefits.view],
    signs: ["Exact sign flips", "M3 18l6-9 5 5 7-10 M3 20h18", LedgerPaired.sign],
    variation: ["Variance components", "M4 6h15 M4 12h9 M4 18h12", LedgerPaired.variance],
    relations: [
      "Gene relationships",
      "M3 4v16h18 M7 15h2 M11 12h2 M15 8h2 M18 6h2",
      LedgerPaired.relations,
    ],
    compare: ["Run comparison", "M3 7h14l-3-3 M21 17H7l3 3 M17 7l-3 3 M7 17l3-3", E.comparison],
    benchmarks: ["Benchmarks", "M4 20h16 M6 16v-4h3v4 M11 16V7h3v9 M16 16V3h3v13", E.benchmarks],
    downloads: ["Evidence & exports", "M12 3v12l-5-5 M12 15l5-5 M4 16v4h16v-4", E.downloads],
  };
  const state = {
    norm: "normalized",
    axes: "volcano",
    alpha: 0.05,
    effectMin: 0,
    minCount: 10,
    method: 0,
    pairMethod: 0,
    designCase: "active",
    runCompare: "repeat",
    flipsOnly: false,
    familyMethod: 0,
    familyAlpha: 0.05,
    familyDirection: "any",
    familyCustom: {},
    familyFocus: "",
  };
  const records = {},
    lookups = {};
  const studies = {
    airway: {
      title: "The airway contrast",
      citation: "GSE52778 · Airway smooth muscle",
      description:
        "Paired RNA-seq measurements from four human airway smooth-muscle cell lines cultured with and without dexamethasone.",
      gene: "ENSG00000096060",
    },
    parathyroid: {
      title: "The parathyroid contrast",
      citation: "GSE37211 · Parathyroid cultures",
      description:
        "The 48-hour DPN response in primary parathyroid cultures from four patients. Nine sequencing runs represent eight biological samples.",
      gene: "ENSG00000152266",
    },
    fixture: {
      title: "The seeded contrast",
      citation: "Seed 4107 · Synthetic counts",
      description:
        "A controlled RNA-seq experiment with known effects, matched subjects and reproducible counts.",
      gene: "fixture-001",
    },
  };
  let caseId = "airway",
    active = "overview",
    geneId = "";
  function selectCase(id, requested) {
    caseId = Object.hasOwn(CL_DATA, id) ? id : "airway";
    const d = CL_DATA[caseId];
    if (!records[caseId]) {
      records[caseId] = d.genes.map((row) =>
        Object.fromEntries(d.fields.map((key, i) => [key, row[i]])),
      );
      lookups[caseId] = new Map(records[caseId].map((r) => [r.gene, r]));
    }
    const defaultId = studies[caseId].gene;
    geneId = lookups[caseId].has(requested) ? requested : defaultId;
    if (!lookups[caseId].has(geneId)) geneId = records[caseId][0].gene;
    document.getElementById("dataset").value = caseId;
  }
  function ctx() {
    return { caseId, d: CL_DATA[caseId], g: lookups[caseId].get(geneId), genes: records[caseId], state };
  }
  const descriptions = {
    stability:
      "Trace each signed discovery across four refits, each leaving out one matched biological pair.",
    matching:
      "Compare the declared subjects with every one-to-one reference and target pairing across expression profiles.",
    scales: "Inspect how estimated library scale changes one gene’s within-pair response.",
    switches: "Trace changes in signed discovery calls to the genes and method estimates behind them.",
    composition:
      "Trace library size and abundance concentration across all original features before filtering.",
    heatmap: "Compare a custom panel across samples or matched treatment differences.",
    atlas: "Explore exact shared gene identities across the airway and parathyroid studies.",
    ranks:
      "Compare the highest and lowest gene effects across two different treatments and inspect every member of an overlap.",
    cultures:
      "Inspect the patient and sequencing-run evidence behind six time-specific treatment comparisons.",
    treatment:
      "Compare signed estimates and their uncertainty for one gene across the original culture study.",
    treatmentpanel: "Compare a chosen set of genes across six patient-adjusted treatment and time contrasts.",
    design: "Locate missing samples, inspect canonical order, and test an edited sample sheet.",
    expression:
      "Inspect the count in each biological pair and trace the fitted effect back to the measured samples.",
    diagnostics:
      "Explore effect size, significance and the set of features that survives a chosen count filter.",
    samples:
      "Compare sequencing depth, paired library balance, principal components and sample correlations.",
    methods: "Three fitted methods use the same features, explicit contrast and paired design.",
    intersections: "Find features called by just one method or by a specific combination of methods.",
    intervals:
      "Read the uncertainty on an individual estimate and compare it with a chosen effect-size margin.",
    families: "Measure enrichment for a registered gene family or a gene set you supply.",
    influence: "Inspect how an estimated effect changes when one complete biological pair is removed.",
    signs: "Enumerate every within-subject label assignment for a selected gene.",
    variation:
      "Partition observed expression variation into subject, condition and residual sums of squares.",
    relations: "Compare two genes across pooled samples, subject means and within-subject responses.",
    compare: "Check the scientific definition before measuring changes between two fitted runs.",
    benchmarks:
      "Known effects provide a check on direction, false discoveries and sensitivity to study design.",
    downloads:
      "Trace the selected results to their inputs, software versions and full-precision output files.",
  };
  function render() {
    const c = ctx(),
      name = active === "overview" ? studies[caseId].title : pages[active][0];
    const desc = active === "overview" ? studies[caseId].description : descriptions[active];
    const culture = ["cultures", "treatment", "treatmentpanel"].includes(active);
    const joint = active === "ranks" || active === "atlas";
    const fixed = document.getElementById("fixed-dataset");
    fixed.hidden = !(culture || joint);
    fixed.textContent = culture ? "Parathyroid culture study" : joint ? "Airway and parathyroid" : "";
    document.getElementById("dataset").closest("label").hidden = culture || joint;
    const link = document.querySelector(".mast-link");
    link.href = culture ? "downloads/culture-comparisons.zip" : joint ? "downloads/study-tools.zip" : "#downloads";
    link.toggleAttribute("download", culture || joint);
    const eyebrow = culture ? "GSE37211 · Primary parathyroid cultures" : joint ? "GSE52778 / GSE37211 · Across studies" : studies[caseId].citation;
    document.getElementById("workspace").innerHTML =
      '<div class="page-head"><div class="eyebrow">' +
      e(eyebrow) +
      '</div><h1 id="page-title">' +
      e(name) +
      '</h1><p class="subtitle">' +
      e(desc) +
      "</p></div>" +
      pages[active][2](c);
    document.querySelectorAll("#nav a").forEach((a) => {
      if (a.dataset.page === active) a.setAttribute("aria-current", "page");
      else a.removeAttribute("aria-current");
    });
    document.getElementById("tool-select").value = active;
    document.title = name + " · Contrast Ledger";
    for (const plot of document.querySelectorAll("[data-plot-hits]")) {
      const foot = document.createElement("p");
      foot.className = "status-line";
      foot.textContent = "Selected feature: " + (c.g.symbol || c.g.gene) + " · " + c.g.gene;
      plot.parentElement.append(foot);
    }
  }
  function locationState() {
    const [path, query = ""] = location.hash.slice(1).split("?");
    active = Object.hasOwn(pages, path) ? path : "overview";
    const args = new URLSearchParams(query);
    selectCase(args.get("case") || caseId, args.get("gene") || geneId);
    render();
  }
  function permalink() {
    const search = new URLSearchParams({ case: caseId, gene: geneId });
    try {
      history.replaceState(null, "", "#" + active + "?" + search.toString());
    } catch {
      /* Local browser history may be read-only. */
    }
  }
  function setGene(id) {
    if (!lookups[caseId].has(id)) return;
    geneId = id;
    permalink();
    render();
    document.getElementById("announcer").textContent = "Selected " + (ctx().g.symbol || id);
  }
  function matches(query) {
    const q = query.trim().toLowerCase();
    if (!q) return [];
    const values = records[caseId],
      exact = values.filter((g) => g.gene.toLowerCase() === q || g.symbol.toLowerCase() === q);
    const begins = values.filter(
      (g) =>
        !exact.includes(g) &&
        (g.gene.toLowerCase().startsWith(q) || g.symbol.toLowerCase().startsWith(q)),
    );
    return [...exact, ...begins].slice(0, 8);
  }
  function download(name, body, type) {
    const link = document.createElement("a"),
      url = URL.createObjectURL(new Blob([body], { type }));
    link.href = url;
    link.download = name;
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  function exportView(kind) {
    const c = ctx(),
      g = c.g,
      d = c.d;
    if (kind === "gene" || kind === "filtered") {
      const rows =
        kind === "gene"
          ? [g]
          : c.genes.filter((x) => {
              const [effect, q] = V.methods[Number(state.method)];
              return (
                x[q] != null &&
                x[q] <= Number(state.alpha) &&
                x[effect] != null &&
                Math.abs(x[effect]) >= Number(state.effectMin)
              );
            });
      const columns = [
        "gene",
        "symbol",
        "hgnc",
        "mean",
        "lfc",
        "se",
        "p",
        "q",
        "edge",
        "edge_p",
        "edge_q",
        "voom",
        "voom_p",
        "voom_q",
      ];
      const heading = [
        ...columns,
        ...d.samples.map((x) => "count_" + x.sample_id),
        ...d.subjects.map((x) => "omit_" + x),
      ];
      const lines = rows.map((x) =>
        [...columns.map((k) => x[k]), ...x.counts, ...x.omit]
          .map((v) => (v == null ? "NA" : String(v)))
          .join("\t"),
      );
      download(
        caseId + "-" + (kind === "gene" ? g.gene : "filtered") + "-results.tsv",
        [heading.join("\t"), ...lines].join("\n") + "\n",
        "text/tab-separated-values",
      );
    } else {
      let value =
        kind === "audit"
          ? E.currentDesign(c).audit
          : kind === "benchmark"
            ? CL_EXAMPLES.benchmark
            : CL_EXAMPLES.comparisons.find((x) => x.id === state.runCompare);
      download(kind + ".json", JSON.stringify(value, null, 2) + "\n", "application/json");
    }
  }
  document.addEventListener("submit", (ev) => {
    if (ev.target.id === "culture-panel-form") {
      ev.preventDefault();
      state.culturePanel = document.getElementById("culture-panel-input").value.trim();
      render();
      document.getElementById("culture-panel-input").focus();
      return;
    }
    if (ev.target.id === "culture-form") {
      ev.preventDefault();
      const result = LedgerCultures.resolve(document.getElementById("culture-query").value);
      if (result.error) document.getElementById("culture-message").textContent = result.error;
      else {
        state.cultureGene = result.gene;
        render();
      }
      return;
    }
    if (ev.target.id !== "panel-form") return;
    ev.preventDefault();
    state.heatText ??= {};
    state.heatText[caseId] = document.getElementById("panel-input").value.trim();
    render();
  });
  document.getElementById("nav").innerHTML = Object.entries(pages)
    .map(
      ([key, [name, icon]]) =>
        '<a href="#' +
        key +
        '" data-page="' +
        key +
        '"><svg class="nav-icon" viewBox="0 0 24 24" aria-hidden="true"><path d="' +
        icon +
        '"/></svg>' +
        e(name) +
        "</a>",
    )
    .join("");
  document.getElementById("tool-select").innerHTML = V.opts(
    Object.entries(pages).map(([key, [name]]) => [key, name]),
    active,
  );
  document.addEventListener("change", (ev) => {
    const t = ev.target;
    if (t.id === "dataset") {
      selectCase(t.value, null);
      state.designCase = "active";
      permalink();
      render();
    } else if (t.id === "tool-select") {
      location.hash = t.value;
    } else if (t.dataset.setting) {
      state[t.dataset.setting] = t.value;
      render();
    } else if (t.id === "flips-only") {
      state.flipsOnly = t.checked;
      render();
    } else if (t.id === "hash-file") {
      E.hashLocal(ctx());
    }
  });
  document.addEventListener("input", (ev) => {
    if (ev.target.id !== "gene-search") return;
    const result = matches(ev.target.value),
      target = document.getElementById("gene-suggestions");
    target.innerHTML = result.length
      ? result.map(V.geneButton).join(" ")
      : ev.target.value
        ? "No matching feature."
        : "";
  });
  document.addEventListener("submit", (ev) => {
    if (ev.target.id === "partner-form") {
      ev.preventDefault();
      const value = document.getElementById("partner-gene").value.trim().toUpperCase();
      const found = ctx().genes.find(
        (g) => g.gene.toUpperCase() === value || (g.symbol && g.symbol.toUpperCase() === value),
      );
      if (!found) {
        document.getElementById("partner-feedback").textContent =
          "No exact symbol or feature ID matched.";
        return;
      }
      (state.partnerByCase ||= {})[caseId] = found.gene;
      render();
      return;
    }
    if (ev.target.id !== "gene-form") return;
    ev.preventDefault();
    const results = matches(document.getElementById("gene-search").value);
    if (results.length) setGene(results[0].gene);
  });
  document.addEventListener("click", (ev) => {
    const t = ev.target.closest("button,[data-plot-hits]");
    if (!t) return;
    if (t.dataset.rankCell) {
      [state.rankPctA, state.rankPctB] = t.dataset.rankCell.split(",").map(Number);
      render();
      return;
    }
    if (t.dataset.gene) {
      if (active === "families" || active === "intersections") active = "expression";
      setGene(t.dataset.gene);
      return;
    }
    if (t.dataset.family) {
      state.familyFocus = t.dataset.family;
      render();
      return;
    }
    if (t.id === "family-apply") {
      try {
        const value = document.getElementById("family-input").value;
        state.familyCustom[caseId] = { ...LedgerFamilies.parseCustom(ctx(), value), text: value };
        state.familyFocus = "";
        render();
      } catch (err) {
        document.getElementById("family-feedback").textContent = err.message;
      }
      return;
    }
    if (t.id === "family-reset") {
      delete state.familyCustom[caseId];
      state.familyFocus = "";
      render();
      return;
    }
    if (t.id === "family-download") {
      download(caseId + "-gene-sets.tsv", LedgerFamilies.download(), "text/tab-separated-values");
      return;
    }
    if (t.id === "transitions-download") {
      download(
        caseId + "-decision-transitions.tsv",
        LedgerSensitivity.transitionTSV(),
        "text/tab-separated-values",
      );
      return;
    }
    if (t.dataset.export) {
      exportView(t.dataset.export);
      return;
    }
    if (t.id === "preview-design") {
      E.preview(ctx());
      return;
    }
    if (t.id === "compare-local") {
      E.localCompare();
      return;
    }
    if (t.hasAttribute("data-compare-repair")) {
      state.designCase = "complete";
      render();
      return;
    }
    if (t.hasAttribute("data-plot-hits")) {
      const point = new DOMPoint(ev.clientX, ev.clientY).matrixTransform(t.getScreenCTM().inverse());
      let distance = 18 ** 2,
        found = null;
      for (const hit of window.LedgerPlotHits[t.id]) {
        const delta = (hit.x - point.x) ** 2 + (hit.y - point.y) ** 2;
        if (delta < distance) {
          distance = delta;
          found = hit.gene;
        }
      }
      if (found) setGene(found);
    }
  });
  window.addEventListener("hashchange", () => {
    locationState();
    window.scrollTo(0, 0);
  });
  locationState();
})();


// Load visit measurement only for the published GitHub Pages site.
if (window.location.origin === "https://vxxqv.github.io") {
  const analytics = document.createElement("script");
  analytics.src = "/assets/web-analytics.js";
  document.head.append(analytics);
}
