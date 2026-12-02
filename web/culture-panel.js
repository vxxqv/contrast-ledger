"use strict";

globalThis.LedgerCulturePanel = (() => {
  const { panel, table, facts } = LedgerExpression;
  const { escape: e, fmt } = LedgerCharts;
  const source = CL_CULTURES;
  const contrasts = Object.values(source.contrasts);
  const title = (c) => c.time + " " + c.target + " − " + c.reference;
  const defaultGenes = "ENSG00000000003\nENSG00000152266\nENSG00000096060";

  function selectGenes(input) {
    const tokens = input.trim().split(/[\s,;]+/).filter(Boolean);
    const seen = new Set(), messages = [];
    if (tokens.length > 32) return { genes: [], messages: ["Enter up to 32 names or identifiers."] };
    for (const token of tokens) {
      const item = LedgerCultures.resolve(token);
      if (item.error) {
        messages.push(token + " — " + item.error);
      } else if (!seen.has(item.gene)) {
        seen.add(item.gene);
      }
    }
    if (!tokens.length) messages.push("Enter a gene identifier or mapped symbol.");
    return { genes: Array.from(seen), messages };
  }

  function view(ctx) {
    const input = ctx.state.culturePanel ?? defaultGenes;
    const { genes, messages } = selectGenes(input);
    const headers = ["Gene ID", "Time", "Target", "Reference", "Patients", "Log2 fold change", "Standard error", "Adjusted p", "Fit status"];
    const long = [headers];
    let estimated = 0, assessed = 0;
    const matrix = genes.map((id) => {
      const cells = contrasts.map((c, index) => {
        const r = source.genes[id][index];
        const effect = r?.[0], error = r?.[1], q = r?.[2];
        const measured = Number.isFinite(effect), tested = Number.isFinite(q);
        estimated += Number(measured);
        assessed += Number(tested);
        const status = !measured ? "No finite estimate" : !tested ? "Adjusted p unavailable" : "Assessed";
        long.push([id, c.time, c.target, c.reference, c.patients.length, effect ?? "NA", error ?? "NA", q ?? "NA", status]);
        if (!measured) return '<span title="No finite estimate">NA</span>';
        const direction = effect > 0 ? "↑ " : effect < 0 ? "↓ " : "";
        const text = direction + fmt(Math.abs(effect), 2);
        const description = title(c) + ", log2 fold change " + effect + ", adjusted p " + (q ?? "unavailable");
        return '<span title="' + e(description) + '">' + (tested && q <= 0.05 ? "<strong>" + text + "</strong>" : text) + "</span>";
      });
      return [e(id), ...cells];
    });
    const tsv = long.map((row) => row.join("\t")).join("\n") + "\n";
    const notices = messages.length ? "<ul>" + messages.map((m) => "<li>" + e(m) + "</li>").join("") + "</ul>" : "";
    return panel("Choose genes across the six treatment fits",
      '<form id="culture-panel-form"><label for="culture-panel-input">Stable IDs or mapped symbols, up to 32 entries</label><textarea rows="3" id="culture-panel-input" spellcheck="false">' +
      e(input) + '</textarea><button type="submit">Compare gene panel</button></form><div role="status">' +
      notices + "</div>") +
      panel("Signed effects by patient-adjusted comparison",
        facts([[genes.length, "Resolved genes"], [estimated, "Finite estimates"], [assessed, "Finite adjusted p-values"]]) +
        table(["Gene ID", ...contrasts.map(title)], matrix) +
        '<p>Arrows show the direction of the fitted log₂ fold change. Bold values have a within-contrast adjusted p-value at or below 0.05. The six fits share patients. An empty estimate or adjusted p-value stays missing in the export.</p>' +
        (genes.length ? '<a download="culture-panel.tsv" href="data:text/tab-separated-values;charset=utf-8,' + encodeURIComponent(tsv) + '">Download the panel with estimates, uncertainty and denominators</a>' : ""));
  }
  return { view };
})();
