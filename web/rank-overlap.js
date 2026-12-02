"use strict";
globalThis.LedgerRankOverlap = (() => {
  const { escape, fmt } = LedgerCharts;
  const { panel, facts, table, control } = LedgerExpression;
  const limits = [1, 2, 5, 10, 20, 40];
  const directions = [
    ["high", "Highest effects"],
    ["low", "Lowest effects"],
  ];
  const rankCache = new Map();

  function ordered(column, direction) {
    const key = column + "/" + direction;
    if (!rankCache.has(key)) {
      const rows = CL_STUDIES.atlas.rows.filter(
        (row) => Number.isFinite(row[2]) && Number.isFinite(row[3]),
      );
      const sign = direction === "high" ? -1 : 1;
      rows.sort((a, b) => sign * (a[column] - b[column]) || (a[0] < b[0] ? -1 : a[0] > b[0] ? 1 : 0));
      rankCache.set(key, rows);
    }
    return rankCache.get(key);
  }
  function sliceSize(length, percentage) {
    return Math.max(1, Math.floor((length * percentage) / 100));
  }
  function view(ctx) {
    const dirA = ctx.state.rankA || "high",
      dirB = ctx.state.rankB || "high";
    const pctA = Number(ctx.state.rankPctA || 5),
      pctB = Number(ctx.state.rankPctB || 5);
    const left = ordered(2, dirA),
      right = ordered(3, dirB),
      size = left.length;
    const ranks = new Map(right.map((row, index) => [row[0], index + 1]));
    const caps = limits.map((p) => sliceSize(size, p));
    const counts = caps.map(() => caps.map(() => 0));
    for (let i = 0; i < caps.at(-1); i++) {
      const rankB = ranks.get(left[i][0]);
      for (let j = 0; j < caps.length; j++) {
        if (i >= caps[j]) continue;
        for (let k = 0; k < caps.length; k++) if (rankB <= caps[k]) counts[j][k]++;
      }
    }
    const capA = sliceSize(size, pctA),
      capB = sliceSize(size, pctB);
    const shared = left
      .slice(0, capA)
      .map((row, index) => ({ row, rankA: index + 1, rankB: ranks.get(row[0]) }))
      .filter((item) => item.rankB <= capB);
    const expected = (capA * capB) / size,
      union = capA + capB - shared.length;
    const cells = counts.map((entry, j) => [
      "<strong>" + limits[j] + "%</strong>",
      ...entry.map((count, k) => {
        const frac = count / Math.min(caps[j], caps[k]);
        return (
          '<button class="rank-cell" type="button" data-rank-cell="' +
          limits[j] +
          "," +
          limits[k] +
          '" style="--fraction:' +
          frac.toFixed(3) +
          '" aria-label="Airway ' +
          limits[j] +
          "%, parathyroid " +
          limits[k] +
          "%, " +
          count +
          ' shared genes" aria-pressed="' +
          (pctA === limits[j] && pctB === limits[k]) +
          '">' +
          count.toLocaleString() +
          "</button>"
        );
      }),
    ]);
    const recs = shared.map(({ row, rankA, rankB }) => [row[0], row[1], rankA, rankB, row[2], row[3]]);
    const header = [
      "Gene ID",
      "Symbol",
      "Airway rank",
      "Parathyroid rank",
      "Airway log2 FC",
      "Parathyroid log2 FC",
    ];
    const tsv = [header, ...recs].map((r) => r.join("\t")).join("\n") + "\n";
    const first = panel(
      "Ranked effect overlap",
      '<div class="toolbar">' +
        control("Airway ranking", "rankA", directions, dirA) +
        control("Parathyroid ranking", "rankB", directions, dirB) +
        "</div>" +
        facts([
          [shared.length.toLocaleString(), "Shared in selected tails"],
          [expected.toFixed(1), "Expected from independent ranks"],
          [fmt(shared.length / union, 3), "Jaccard overlap"],
        ]) +
        "<p>Rows select an airway tail. Columns select a parathyroid tail. Each cell counts the shared genes. Select a count to inspect its members.</p>" +
        table(["Airway ↓ / Parathyroid →", ...limits.map((p) => p + "%")], cells) +
        '<p class="note">' +
        size.toLocaleString() +
        " exact gene IDs have finite effects in both fits. Genes are sorted by signed log₂ fold change, with ties broken by stable ID. Expected overlap is the product of the two tail sizes divided by this shared universe.</p>",
    );
    const details = panel(
      "Genes in the selected overlap",
      "<p>Airway " +
        pctA +
        "% (" +
        capA.toLocaleString() +
        " genes) × parathyroid " +
        pctB +
        "% (" +
        capB.toLocaleString() +
        " genes). The first 30 shared genes are ordered by airway rank.</p>" +
        table(
          header,
          recs
            .slice(0, 30)
            .map((r) => [escape(r[0]), escape(r[1]), r[2], r[3], fmt(r[4], 4), fmt(r[5], 4)]),
        ) +
        '<a download="ranked-overlap.tsv" href="data:text/tab-separated-values;charset=utf-8,' +
        encodeURIComponent(tsv) +
        '">Download selected genes and ranks</a>' +
        '<p class="note">These experiments compare different treatments in different tissues. Rank overlap describes their observed effect lists. The expected count is a reference value, and selection across thresholds is exploratory.</p>',
    );
    return first + details;
  }
  return { view };
})();
