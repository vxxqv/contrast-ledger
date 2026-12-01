"use strict";
globalThis.LedgerPaired = (() => {
  const V = LedgerExpression,
    C = LedgerCharts,
    e = C.escape,
    f = C.fmt;
  const avg = (a) => a.reduce((s, v) => s + v, 0) / a.length;
  function rows(d, g) {
    return d.subjects.map((subject) => {
      const a = d.samples.findIndex(
          (s) => s.subject_id === subject && s.condition === d.design.contrast.reference,
        ),
        b = d.samples.findIndex((s) => s.subject_id === subject && s.condition === d.design.contrast.target);
      return {
        subject,
        a: Math.log2(1 + g.counts[a] / d.samples[a].size_factor),
        b: Math.log2(1 + g.counts[b] / d.samples[b].size_factor),
        aid: d.samples[a].sample_id,
        bid: d.samples[b].sample_id,
      };
    });
  }
  function enumeration(profile) {
    const diffs = profile.map((r) => r.b - r.a),
      observed = avg(diffs),
      out = [];
    if (diffs.length < 2 || diffs.length > 12)
      throw Error("Exact paired enumeration supports 2–12 subjects.");
    for (let mask = 0; mask < 2 ** diffs.length; mask++) {
      const signs = diffs.map((_, i) => (mask & (1 << (diffs.length - 1 - i)) ? 1 : -1)),
        value = avg(diffs.map((v, i) => v * signs[i]));
      out.push({
        signs,
        value,
        extreme: Math.abs(value) >= Math.abs(observed) - Math.max(1, Math.abs(observed)) * 1e-12,
      });
    }
    return { observed, out, extreme: out.filter((x) => x.extreme).length };
  }
  function sums(profile) {
    const overall = avg(profile.flatMap((r) => [r.a, r.b])),
      a = avg(profile.map((r) => r.a)),
      b = avg(profile.map((r) => r.b));
    const ss = {
      subject: 0,
      condition: profile.length * ((a - overall) ** 2 + (b - overall) ** 2),
      residual: 0,
      total: 0,
    };
    for (const r of profile) {
      const mean = (r.a + r.b) / 2;
      ss.subject += 2 * (mean - overall) ** 2;
      ss.residual += (r.a - mean - a + overall) ** 2 + (r.b - mean - b + overall) ** 2;
      ss.total += (r.a - overall) ** 2 + (r.b - overall) ** 2;
    }
    return ss;
  }
  function sign(ctx) {
    const profiles = rows(ctx.d, ctx.g),
      v = enumeration(profiles);
    return (
      V.genePicker(ctx) +
      V.facts([
        [ctx.g.symbol || ctx.g.gene, "Selected feature"],
        [v.out.length, "Label assignments"],
        [v.extreme, "As extreme or greater"],
        [f(v.extreme / v.out.length, 4), "Two-sided exact p"],
      ]) +
      '<div class="grid2">' +
      V.panel(
        "Within-pair sign flips",
        "<p>Hold the fitted size factors fixed, then swap the condition labels independently within each subject. Compare the magnitude of the observed mean difference with every assignment.</p>" +
          V.table(
            ["Subject", "Reference log₂", "Target log₂", "Observed change"],
            profiles.map((r) => [e(r.subject), f(r.a, 5), f(r.b, 5), f(r.b - r.a, 5)]),
            "Paired observations",
          ) +
          '<p class="note">The scale is log₂(1 + normalized count). With four pairs, the smallest possible two-sided p-value is 2/16. An inferential interpretation requires within-pair exchangeability under the null.</p>',
      ) +
      V.panel(
        "Enumerated null distribution",
        V.table(
          ["Signs in subject order", "Mean log difference", "As extreme"],
          [...v.out]
            .sort((a, b) => a.value - b.value)
            .map((r) => [
              r.signs.map((x) => (x > 0 ? "＋" : "−")).join(" "),
              f(r.value, 6),
              r.extreme ? "Yes" : "No",
            ]),
          "Complete sign-flip enumeration",
        ),
      ) +
      "</div>"
    );
  }
  function variance(ctx) {
    const values = rows(ctx.d, ctx.g),
      ss = sums(values),
      components = [
        ["Subject", "subject", "#3b725f"],
        ["Condition", "condition", "#c57643"],
        ["Pair × condition residual", "residual", "#526b9c"],
      ];
    const bars = components
      .map(([name, k, color], i) => {
        const share = ss.total ? ss[k] / ss.total : 0;
        return (
          C.text(4, 29 + i * 43, name, "start") +
          '<rect x="167" y="' +
          (13 + i * 43) +
          '" width="243" height="20" fill="#e8ede5"/><rect x="167" y="' +
          (13 + i * 43) +
          '" width="' +
          243 * share +
          '" height="20" fill="' +
          color +
          '"/>' +
          C.text(469, 29 + i * 43, ss.total ? f(share * 100, 1) + "%" : "—", "end")
        );
      })
      .join("");
    return (
      V.genePicker(ctx) +
      '<div class="grid2">' +
      V.panel(
        "Sources of observed variation",
        "<p><strong>" +
          e(ctx.g.symbol || ctx.g.gene) +
          "</strong> · balanced two-condition decomposition on log₂(1 + counts / size factor).</p>" +
          C.svg(483, 147, bars, "Observed sums of squares by component") +
          V.table(
            ["Component", "Sum of squares", "Degrees of freedom"],
            components.map(([name, k], i) => [name, f(ss[k], 6), i === 1 ? 1 : values.length - 1]),
            "Balanced design sums of squares",
          ) +
          '<p class="note">Each pair contributes one observation in each condition. With one observation per cell, the residual includes subject-specific response and measurement variation.</p>',
      ) +
      V.panel(
        "Check the decomposition",
        V.table(
          ["Subject", "Pair midpoint", "Deviation from mean response"],
          values.map((r) => [
            e(r.subject),
            f((r.a + r.b) / 2, 5),
            f(r.b - r.a - avg(values.map((x) => x.b - x.a)), 5),
          ]),
          "Subject means and residual responses",
        ) +
          V.facts([
            [f(ss.total, 5), "Total sum of squares"],
            [f(ss.subject + ss.condition + ss.residual, 5), "Sum of components"],
          ]),
      ) +
      "</div>"
    );
  }
  function rank(a) {
    return a.map((x) => 1 + a.filter((v) => v < x).length + (a.filter((v) => v === x).length - 1) / 2);
  }
  function pearson(x, y) {
    const a = avg(x),
      b = avg(y),
      num = x.reduce((s, v, i) => s + (v - a) * (y[i] - b), 0),
      xx = x.reduce((s, v) => s + (v - a) ** 2, 0),
      yy = y.reduce((s, v) => s + (v - b) ** 2, 0);
    return xx > 0 && yy > 0 ? Math.max(-1, Math.min(1, num / Math.sqrt(xx * yy))) : null;
  }
  function observations(a, b, scope) {
    if (scope === "samples")
      return a.flatMap((v, i) => [
        [v.a, b[i].a, v.aid],
        [v.b, b[i].b, v.bid],
      ]);
    return a.map((v, i) =>
      scope === "means"
        ? [(v.a + v.b) / 2, (b[i].a + b[i].b) / 2, v.subject]
        : [v.b - v.a, b[i].b - b[i].a, v.subject],
    );
  }
  function relations(ctx) {
    const defaults = ctx.caseId === "fixture" ? "fixture-025" : "DUSP1",
      search = (ctx.state.partnerByCase?.[ctx.caseId] || defaults).toUpperCase();
    const other =
      ctx.genes.find(
        (g) => g.gene.toUpperCase() === search || (g.symbol && g.symbol.toUpperCase() === search),
      ) || ctx.genes[1];
    const scope = ctx.state.relationScope || "differences",
      a = rows(ctx.d, ctx.g),
      b = rows(ctx.d, other),
      pts = observations(a, b, scope),
      xs = pts.map((p) => p[0]),
      ys = pts.map((p) => p[1]);
    const form =
      '<form id="partner-form" class="toolbar"><label for="partner-gene">Second gene</label><input id="partner-gene" type="search" maxlength="160" value="' +
      e(other.symbol || other.gene) +
      '"><button>Use this gene</button><span id="partner-feedback" role="status"></span></form>';
    const axis = (v, arr, low, high) => {
      const min = Math.min(...arr),
        max = Math.max(...arr);
      return min === max ? (low + high) / 2 : low + ((v - min) / (max - min)) * (high - low);
    };
    let svg = C.line(50, 184, 427, 184, "#a6b6ab") + C.line(50, 19, 50, 184, "#a6b6ab");
    pts.forEach(([x, y, id], i) => {
      const px = axis(x, xs, 61, 409),
        py = axis(y, ys, 171, 33);
      svg +=
        '<circle cx="' +
        px +
        '" cy="' +
        py +
        '" r="6" fill="' +
        ["#24654e", "#ae592f", "#306798", "#795027"][i % 4] +
        '"><title>' +
        e(id + ": " + x.toFixed(5) + ", " + y.toFixed(5)) +
        "</title></circle>";
    });
    svg +=
      C.text(235, 212, ctx.g.symbol || ctx.g.gene, "middle") +
      C.text(55, 14, other.symbol || other.gene, "start");
    return (
      V.genePicker(ctx) +
      form +
      '<div class="grid2">' +
      V.panel(
        "Gene–gene relationship",
        V.control(
          "Observation unit",
          "relationScope",
          [
            ["differences", "Paired responses"],
            ["means", "Subject means"],
            ["samples", "Pooled samples"],
          ],
          scope,
        ) +
          C.svg(450, 225, svg, "Expression relationship for the selected genes") +
          V.facts([
            [f(pearson(xs, ys), 4), "Pearson r"],
            [f(pearson(rank(xs), rank(ys)), 4), "Spearman ρ"],
            [pts.length, "Observations"],
          ]) +
          '<p class="note">The eight pooled samples share four subjects. Paired responses compare each subject’s target-minus-reference change. A constant profile has undefined correlation.</p>',
      ) +
      V.panel(
        "Paired observations",
        V.table(
          ["Observation", e(ctx.g.symbol || ctx.g.gene), e(other.symbol || other.gene)],
          pts.map(([x, y, id]) => [e(id), f(x, 6), f(y, 6)]),
          "Points underlying the gene relationship",
        ),
      ) +
      "</div>"
    );
  }
  return { rows, enumeration, sums, pearson, rank, observations, sign, variance, relations };
})();
