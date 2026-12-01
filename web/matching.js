"use strict";
globalThis.LedgerMatching = (() => {
  const { escape: e, fmt: f } = LedgerCharts,
    { facts, control, panel, table } = LedgerExpression;
  function view(ctx) {
    const pack = CL_STUDIES.matchings[ctx.caseId],
      idx = Number(ctx.state.matchingPanel) || 0,
      data = pack.profiles[idx],
      subjects = pack.subjects;
    const rows = subjects.map((subject, i) => [
      e(pack.reference_samples[i]),
      ...data.correlations[i].map((score, j) => {
        const normalized = (score + 1) / 2;
        return (
          '<span class="matrix-cell" style="background:rgba(113,157,125,' +
          normalized * 0.75 +
          ");" +
          (i === j ? "outline:2px solid #346752;" : "") +
          '">' +
          f(score, 6) +
          "</span>"
        );
      }),
    ]);
    const a = data.rank_first,
      b = data.rank_last,
      rank = a === b ? String(a) : a + "–" + b;
    const controls =
      '<div class="toolbar">' +
      control(
        "Expression profile",
        "matchingPanel",
        pack.profiles.map((x, i) => [i, x.label]),
        idx,
      ) +
      "</div>";
    const line = LedgerCharts,
      vals = data.scores,
      lo = Math.min(...vals, data.declared),
      hi = Math.max(...vals, data.declared);
    const gain = hi - lo || 1,
      x = (v) => 48 + (463 * (v - lo)) / gain;
    let marks = line.line(48, 90, 511, 90, "#98a596", 1);
    vals.forEach((v, j) => {
      marks +=
        '<circle cx="' +
        x(v) +
        '" cy="' +
        (68 + (j % 3) * 11) +
        '" r="4.5" fill="#688d7e"><title>' +
        e(f(v, 7)) +
        "</title></circle>";
    });
    marks +=
      line.line(x(data.declared), 37, x(data.declared), 102, "#ad572f", 2) +
      line.text(48, 127, f(lo, 6)) +
      line.text(511, 127, f(hi, 6), "end");
    return (
      controls +
      panel(
        "Recorded pairing",
        facts([
          [rank + " / " + data.possible, "Rank among assignments"],
          [f(data.declared, 7), "Declared mean correlation"],
          [f(data.best_score, 7), "Best mean correlation"],
          [data.features.toLocaleString(), "Features used"],
        ]) +
          line.svg(568, 141, marks, "Scores for all one-to-one assignments with the declared mean marked") +
          '<p class="note">Each dot is one complete assignment of target libraries to reference libraries. The vertical line marks the sample-sheet pairing. Scores rank similarity on this expression profile. The registered sample identities come from the study metadata.</p>',
      ) +
      panel(
        "Reference × target correlations",
        table(
          ["Reference ↓ / target →", ...pack.target_samples],
          rows,
          "Cross-condition sample correlations",
        ) +
          '<p class="note">Outlined cells are the declared same-subject pairs. Variable-gene views subtract each gene’s across-sample mean before comparing libraries.</p>',
      ) +
      panel(
        "Highest-scoring assignment",
        table(
          ["Reference", "Declared target", "Best-scoring target"],
          subjects.map((_, i) => [
            e(pack.reference_samples[i]),
            e(pack.target_samples[i]),
            e(pack.target_samples[data.best_assignment[i]]),
          ]),
        ) +
          "<p>Assignments tied for best score: " +
          data.best_ties +
          '. The display uses one deterministic representative. Treatment response, batch and sequencing depth can also affect similarity.</p><a download href="downloads/study-tools.zip">Download all assignment scores</a>',
      )
    );
  }
  return { view };
})();
