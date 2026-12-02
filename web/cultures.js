"use strict";
globalThis.LedgerCultures = (() => {
  const { panel, control, facts, table } = LedgerExpression;
  const { escape: e, fmt } = LedgerCharts;
  const source = CL_CULTURES,
    cases = Object.entries(source.contrasts);
  const name = (c) => c.time + " · " + c.target + " − " + c.reference;
  const choose = (ctx) => ctx.state.cultureCase || "48h-dpn-vs-control";
  const options = cases.map(([id, c]) => [id, name(c)]);
  function design(ctx) {
    const active = choose(ctx),
      c = source.contrasts[active];
    const tableRows = ["1", "2", "3", "4"].map((patient) => [
      patient,
      ...["Control", "DPN", "OHT"].map((treatment) => {
        const cell = source.grid.find(
          (row) => row.patient === patient && row.time === c.time && row.treatment === treatment,
        );
        return cell.biological_sample
          ? "<strong>" +
              e(cell.biological_sample) +
              "</strong><br><small>" +
              cell.sequencing_runs +
              " sequencing run" +
              (cell.sequencing_runs === "1" ? "" : "s") +
              "</small>"
          : "<strong>Missing</strong>";
      }),
      c.patients.includes(patient) ? "Included" : "Incomplete pair",
    ]);
    return (
      panel(
        "Which patients support each comparison?",
        '<div class="toolbar">' +
          control("Paired comparison", "cultureCase", options, active) +
          "</div>" +
          facts([
            [c.patients.length, "Matched patients"],
            [c.sample_ids.length, "Biological samples"],
            [c.raw_runs, "Sequencing runs"],
          ]) +
          table(["Patient", "Control", "DPN", "OHT", "Selected comparison"], tableRows) +
          '<p class="note">Multiple archived sequencing runs of a biological sample were summed before fitting. Patient 4 has no 24-hour control. That patient still contributes to the 24-hour OHT versus DPN comparison because both of those samples were collected.</p>',
      ) +
      panel(
        "Results across all six signed contrasts",
        table(
          [
            "Comparison",
            "Pairs",
            "Genes fitted",
            "Finite adjusted p",
            "Up · q ≤ 0.05",
            "Down · q ≤ 0.05",
          ],
          cases.map(([_, r]) => [
            e(name(r)),
            r.patients.length,
            r.fitted.toLocaleString(),
            r.assessed.toLocaleString(),
            r.up.toLocaleString(),
            r.down.toLocaleString(),
          ]),
        ) +
          "<p>Each population is defined by a complete pair at the stated time. The model uses patient and treatment. The six analyses share biological samples and controls.</p>" +
          '<a download href="downloads/culture-comparisons.zip">Download all six native fit tables, sample grid and verification</a>',
      )
    );
  }
  const symbols = new Map();
  for (const row of CL_STUDIES.atlas.rows) {
    if (row[1] && Object.hasOwn(source.genes, row[0])) {
      const key = row[1].toUpperCase();
      if (!symbols.has(key)) symbols.set(key, []);
      symbols.get(key).push(row[0]);
    }
  }
  function resolve(value) {
    const text = value.trim(),
      ids = symbols.get(text.toUpperCase()) || [];
    if (Object.hasOwn(source.genes, text)) return { gene: text };
    if (ids.length === 1) return { gene: ids[0] };
    return {
      error: ids.length
        ? "This symbol matches " + ids.join(", ") + ". Enter a stable ID."
        : "No exact stable ID or mapped symbol was found.",
    };
  }
  function profiles(ctx) {
    const active = ctx.state.cultureGene || "ENSG00000000003",
      rows = source.genes[active];
    if (!rows)
      return panel("Gene not available", "<p>Select a gene measured in this culture study.</p>");
    const measured = rows.flatMap((r) =>
      r && Number.isFinite(r[0]) && Number.isFinite(r[1]) ? [r] : [],
    );
    const bound = Math.max(0.1, ...measured.map((r) => Math.abs(r[0]) + 1.96 * r[1])) * 1.1;
    const X = (v) => 340 + (176 * v) / bound;
    let shapes = '<line x1="340" y1="13" x2="340" y2="219" stroke="#70837c" stroke-dasharray="4 4"/>';
    cases.forEach(([key, c], index) => {
      const y = 26 + 36 * index,
        r = rows[index];
      shapes += LedgerCharts.text(130, y + 4, name(c), "end");
      if (!r || !Number.isFinite(r[0]) || !Number.isFinite(r[1])) return;
      const color = c.time === "24h" ? "#3e746d" : "#b36d41",
        a = X(r[0] - 1.96 * r[1]),
        b = X(r[0] + 1.96 * r[1]);
      shapes +=
        '<path stroke="' +
        color +
        '" stroke-width="2" d="M' +
        a +
        " " +
        y +
        "H" +
        b +
        " M" +
        a +
        " " +
        (y - 4) +
        "v8 M" +
        b +
        " " +
        (y - 4) +
        'v8"/><circle cx="' +
        X(r[0]) +
        '" cy="' +
        y +
        '" r="4" fill="' +
        color +
        '"/>';
    });
    shapes +=
      LedgerCharts.text(X(-bound), 239, fmt(-bound, 2), "middle") +
      LedgerCharts.text(X(0), 239, "0", "middle") +
      LedgerCharts.text(X(bound), 239, fmt(bound, 2), "middle");
    const header = [
      "Time",
      "Target − reference",
      "Patients",
      "Log₂ effect",
      "Standard error",
      "Adjusted p",
    ];
    const values = cases.map(([_, c], index) => {
      const r = rows[index];
      return [
        c.time,
        c.target + " − " + c.reference,
        c.patients.length,
        r?.[0] ?? null,
        r?.[1] ?? null,
        r?.[2] ?? null,
      ];
    });
    const text =
      [header, ...values.map((r) => r.map((v) => v ?? "NA"))].map((r) => r.join("\t")).join("\n") + "\n";
    return (
      panel(
        "One gene across six fitted comparisons",
        '<form id="culture-form"><label for="culture-query">Stable gene ID or exact mapped symbol</label><div class="toolbar"><input id="culture-query" value="' +
          e(active) +
          '" spellcheck="false"><button id="culture-apply" type="submit">Inspect gene</button></div></form><p id="culture-message" role="status"></p>' +
          LedgerCharts.svg(
            555,
            251,
            shapes,
            "Signed log2 fold changes with 95% pointwise Wald intervals for six fitted paired contrasts",
          ) +
          '<p class="note">Bars show pointwise Wald intervals. The same culture study supplies all six fits. A difference between two plotted estimates requires a separate interaction model and its covariance to test formally.</p>',
      ) +
      panel(
        "Fitted estimates for " + active,
        table(
          header,
          values.map((v) =>
            v.map((x, k) => (x === null ? "Unavailable" : k < 3 ? e(x) : fmt(x, k === 5 ? 5 : 4))),
          ),
        ) +
          '<a download="culture-gene-profile.tsv" href="data:text/tab-separated-values;charset=utf-8,' +
          encodeURIComponent(text) +
          '">Download the six displayed estimates</a><p>Native precision is available in the <a href="downloads/culture-comparisons.zip" download>six-fit archive</a>. Features absent after prefiltering have no estimate.</p>',
      )
    );
  }
  return { design, profiles, resolve };
})();
