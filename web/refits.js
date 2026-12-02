"use strict";
globalThis.LedgerRefits = (() => {
  const { escape: e } = LedgerCharts,
    { facts, control, panel, table } = LedgerExpression;
  const names = {
      U: "Up",
      D: "Down",
      N: "Uncalled",
      M: "Missing adjusted p",
      F: "Filtered out",
      Z: "Called at zero effect",
    },
    colors = { U: "#c97948", D: "#4a8177", N: "#d5d9c7", M: "#b3a58f", F: "#f0eadd", Z: "#999" };
  function view(ctx) {
    const pack = CL_OMISSIONS[ctx.caseId],
      sel = ctx.state.omitCode || "signed",
      which = Number(ctx.state.omitPanel || 0),
      want = ctx.state.omitTarget || "any";
    const rows = pack.rows.filter(
      ([g, c]) => sel === "all" || (sel === "signed" && "UD".includes(c[0])) || sel === c[0],
    );
    const wanted = rows.filter(
      ([g, c]) =>
        want === "any" ||
        (want === "same" && c[which + 1] === c[0]) ||
        (want === "diff" && c[which + 1] !== c[0]) ||
        want === c[which + 1],
    );
    const summary = pack.subjects.map((s, j) => {
      const n = Object.fromEntries(Object.keys(names).map((k) => [k, 0]));
      rows.forEach(([_, c]) => n[c[j + 1]]++);
      return n;
    });
    const listing = wanted
      .slice(0, 32)
      .map(([gene, codes]) => [e(gene), ...Array.from(codes, (c) => e(names[c]))]);
    let bars = "";
    summary.forEach((entry, j) => {
      let xx = 110;
      bars += LedgerCharts.text(103, 37 + 43 * j, pack.subjects[j], "end");
      Object.entries(entry).forEach(([code, n]) => {
        const width = rows.length ? (417 * n) / rows.length : 0;
        if (width)
          bars +=
            '<rect x="' +
            xx +
            '" y="' +
            (20 + 43 * j) +
            '" width="' +
            width +
            '" height="23" fill="' +
            colors[code] +
            '"><title>' +
            e(names[code]) +
            ": " +
            n +
            "</title></rect>";
        xx += width;
      });
    });
    const all = Object.entries(names),
      options = Object.entries(names);
    return (
      panel(
        "Discovery stability after a whole pair is removed",
        facts([
          [pack.full_signed.toLocaleString(), "Full-fit signed discoveries"],
          [pack.all_same_signed.toLocaleString(), "Keep direction and significance in all refits"],
          [pack.subjects.length, "Fitted omissions"],
        ]) +
          '<div class="toolbar">' +
          control(
            "Full-fit category",
            "omitCode",
            [["signed", "All signed discoveries"], ["all", "All features"], ...all],
            sel,
          ) +
          "</div>" +
          LedgerCharts.svg(568, 210, bars, "Refit category fractions for each omitted biological pair") +
          table(
            ["Omitted pair", ...all.map(([_, v]) => v)],
            summary.map((row, i) => [e(pack.subjects[i]), ...all.map(([k]) => row[k].toLocaleString())]),
          ) +
          '<p class="note">All calls use adjusted p ≤ 0.05. A filtered feature was absent from that refit. A missing adjusted p-value means the feature had a row in the fit. These overlapping refits are sensitivity checks.</p>',
      ) +
      panel(
        "Follow individual features",
        '<div class="toolbar">' +
          control(
            "Inspect omission",
            "omitPanel",
            pack.subjects.map((x, i) => [i, x]),
            which,
          ) +
          control(
            "Refit outcome",
            "omitTarget",
            [
              ["any", "Any outcome"],
              ["same", "Same category"],
              ["diff", "Changed category"],
              ...options,
            ],
            want,
          ) +
          "</div><p>" +
          wanted.length.toLocaleString() +
          " matching features. The first 32 appear below.</p>" +
          table(["Feature", "Full fit", ...pack.subjects.map((s) => "Omit " + s)], listing) +
          '<a download href="downloads/omission-decisions.zip">Download the full signed decision tables</a>',
      )
    );
  }
  return { view };
})();
