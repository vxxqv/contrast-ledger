"use strict";
globalThis.LedgerCharts = (() => {
  const tones = ["#d7f0aa", "#ffad7c", "#a7dcff", "#f7cc72", "#eba8b8", "#b8cfae"];
  const escape = (x) =>
    String(x ?? "").replace(
      /[&<>"']/g,
      (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c],
    );
  const fmt = (v, n = 3) =>
    v == null || !Number.isFinite(v)
      ? "—"
      : Number(v.toPrecision(n)).toLocaleString("en-US", { maximumSignificantDigits: n });
  function scientific(v) {
    if (v == null || !Number.isFinite(v)) return "—";
    return v === 0 ? "0" : Math.abs(v) < 0.001 ? v.toExponential(2) : fmt(v, 4);
  }
  const text = (x, y, s, anchor = "start", cls = "") =>
    '<text x="' +
    x +
    '" y="' +
    y +
    '" text-anchor="' +
    anchor +
    '" class="' +
    cls +
    '">' +
    escape(s) +
    "</text>";
  const line = (x1, y1, x2, y2, color = "currentColor", width = 1, extra = "") =>
    '<line x1="' +
    x1 +
    '" y1="' +
    y1 +
    '" x2="' +
    x2 +
    '" y2="' +
    y2 +
    '" stroke="' +
    color +
    '" stroke-width="' +
    width +
    '" ' +
    extra +
    "/>";
  function svg(w, h, body, desc, extra = "") {
    return (
      '<svg class="chart" viewBox="0 0 ' +
      w +
      " " +
      h +
      '" role="img" aria-label="' +
      escape(desc) +
      '" ' +
      extra +
      "><title>" +
      escape(desc) +
      "</title>" +
      body +
      "</svg>"
    );
  }
  function paired(dataset, gene, mode = "normalized", dark = true) {
    const samples = dataset.samples,
      groups = dataset.subjects,
      raw = gene.counts;
    const values = raw.map((x, i) =>
      mode === "raw"
        ? x
        : mode === "log"
          ? Math.log2(1 + x / samples[i].size_factor)
          : x / samples[i].size_factor,
    );
    const places = [124, 390],
      base = 191,
      top = 32,
      max = Math.max(1, ...values) * 1.12;
    const yy = (v) => base - ((base - top) * v) / max;
    let body = "";
    for (let i = 0; i < 4; i++) {
      const v = (max * i) / 3,
        y = yy(v);
      body += line(51, y, 462, y, "var(--chart-grid,#ced9cf)", 1) + text(44, y + 4, fmt(v, 2), "end");
    }
    const contrast = dataset.design.contrast;
    body +=
      text(places[0], 217, contrast.reference, "middle", "letter") +
      text(places[1], 217, contrast.target, "middle", "letter");
    groups.forEach((subject, i) => {
      const left = samples.findIndex((s) => s.subject_id === subject && s.condition === contrast.reference);
      const right = samples.findIndex((s) => s.subject_id === subject && s.condition === contrast.target);
      const l = yy(values[left]),
        r = yy(values[right]),
        color = dark ? tones[i % tones.length] : ["#22715c", "#ae592f", "#306798", "#795027"][i % 4];
      body +=
        "<g><title>" +
        escape(subject + " · " + fmt(values[left], 5) + " → " + fmt(values[right], 5)) +
        "</title>" +
        line(places[0], l, places[1], r, color, 2.6) +
        '<circle cx="' +
        places[0] +
        '" cy="' +
        l +
        '" r="4.7" fill="' +
        (dark ? "#143e32" : "#fffef8") +
        '" stroke="' +
        color +
        '" stroke-width="2"/>' +
        '<circle cx="' +
        places[1] +
        '" cy="' +
        r +
        '" r="4.7" fill="' +
        color +
        '"/></g>';
    });
    return svg(495, 231, body, "Paired " + mode + " expression for " + (gene.symbol || gene.gene));
  }
  function cartesian(id, points, chosen, settings) {
    const W = 760,
      H = 366,
      L = 70,
      R = 18,
      T = 21,
      B = 47,
      width = W - L - R,
      height = H - T - B;
    if (!points.length) return '<p class="note">No measured values for these axes.</p>';
    const xExtent = settings.xExtent || [
      Math.min(...points.map((p) => p.x)),
      Math.max(...points.map((p) => p.x)),
    ];
    const yExtent = settings.yExtent || [
      Math.min(...points.map((p) => p.y)),
      Math.max(...points.map((p) => p.y)),
    ];
    const padding = (ext) => {
      const d = ext[1] - ext[0] || 1;
      return [ext[0] - 0.035 * d, ext[1] + 0.035 * d];
    };
    const [xlo, xhi] = padding(xExtent),
      [ylo, yhi] = padding(yExtent);
    const xx = (x) => L + ((x - xlo) / (xhi - xlo)) * width,
      yy = (y) => H - B - ((y - ylo) / (yhi - ylo)) * height;
    let body = "",
      groups = new Map();
    const hits = [];
    for (let t = 0; t <= 4; t++) {
      const x = xlo + ((xhi - xlo) * t) / 4,
        y = ylo + ((yhi - ylo) * t) / 4;
      body +=
        line(xx(x), T, xx(x), H - B, "#dbe1d3") +
        line(L, yy(y), W - R, yy(y), "#dbe1d3") +
        text(xx(x), H - B + 18, fmt(x, 2), "middle") +
        text(L - 7, yy(y) + 4, fmt(y, 2), "end");
    }
    if (settings.diagonal) {
      const lo = Math.max(xlo, ylo),
        hi = Math.min(xhi, yhi);
      if (lo < hi) body += line(xx(lo), yy(lo), xx(hi), yy(hi), "#667d69", 1, 'stroke-dasharray="5 4"');
    }
    for (const point of points) {
      const x = xx(point.x),
        y = yy(point.y),
        group = point.color || "#719286";
      if (!groups.has(group)) groups.set(group, []);
      groups.get(group).push("M" + x.toFixed(1) + " " + y.toFixed(1) + "h.05");
      hits.push({ x, y, gene: point.gene });
    }
    const size = points.length > 1500 ? 2.6 : 4.5;
    for (const [color, paths] of groups)
      body +=
        '<path d="' +
        paths.join("") +
        '" stroke="' +
        color +
        '" stroke-width="' +
        size +
        '" stroke-linecap="round" opacity=".67" fill="none"/>';
    const selected = points.find((p) => p.gene === chosen);
    if (selected)
      body +=
        '<circle cx="' +
        xx(selected.x) +
        '" cy="' +
        yy(selected.y) +
        '" r="6.5" fill="none" stroke="#312c19" stroke-width="2"/>';
    body +=
      text((L + W - R) / 2, H - 5, settings.x, "middle", "axis-title") +
      '<text transform="translate(17 ' +
      (H - B + T) / 2 +
      ') rotate(-90)" text-anchor="middle" class="axis-title">' +
      escape(settings.y) +
      "</text>";
    window.LedgerPlotHits ||= {};
    window.LedgerPlotHits[id] = hits;
    return svg(
      W,
      H,
      body,
      settings.x + " versus " + settings.y,
      'id="' + id + '" data-plot-hits="' + id + '"',
    );
  }
  function histogram(values, label, color = "#2f7d64", x0 = "0", x1 = "1") {
    const w = 562,
      h = 194,
      left = 49,
      right = 12,
      top = 15,
      base = 160,
      max = Math.max(1, ...values);
    const step = (w - left - right) / values.length;
    let body = "";
    for (let j = 0; j < 3; j++) {
      const v = (max * j) / 2,
        y = base - ((base - top) * j) / 2;
      body += line(left, y, w - right, y, "#d7dfd0") + text(left - 6, y + 4, fmt(v, 2), "end");
    }
    values.forEach((v, i) => {
      const bar = ((base - top) * v) / max;
      body +=
        '<rect x="' +
        (left + step * i + 1) +
        '" y="' +
        (base - bar) +
        '" width="' +
        Math.max(1, step - 2) +
        '" height="' +
        bar +
        '" rx="2" fill="' +
        color +
        '"><title>' +
        escape(label + " " + (i + 1) + ": " + v) +
        "</title></rect>";
    });
    body += text(left, 185, x0) + text(w - right, 185, x1, "end");
    return svg(w, h, body, label);
  }
  function pca(dataset) {
    const samples = dataset.samples,
      points = samples.filter((s) => Number.isFinite(s.pc1) && Number.isFinite(s.pc2));
    if (points.length < 2) return "<p>Two principal components were unavailable.</p>";
    const xs = points.map((p) => p.pc1),
      ys = points.map((p) => p.pc2),
      a = Math.min(...xs),
      b = Math.max(...xs),
      c = Math.min(...ys),
      d = Math.max(...ys);
    const xx = (x) => 63 + (393 * (x - a)) / (b - a || 1),
      yy = (y) => 203 - (159 * (y - c)) / (d - c || 1);
    let body = "";
    for (let i = 0; i < 4; i++) {
      const f = i / 3;
      body +=
        line(54, 203 - 159 * f, 470, 203 - 159 * f, "#d7dfd0") +
        text(45, 207 - 159 * f, fmt(c + (d - c) * f, 2), "end") +
        text(63 + 393 * f, 225, fmt(a + (b - a) * f, 2), "middle");
    }
    for (const pair of dataset.pairs) {
      const v = points.find((s) => s.sample_id === pair.reference),
        w = points.find((s) => s.sample_id === pair.target);
      if (v && w) body += line(xx(v.pc1), yy(v.pc2), xx(w.pc1), yy(w.pc2), "#9aab9b", 2);
    }
    points.forEach((p) => {
      const color = p.condition === dataset.design.contrast.target ? "#a95731" : "#29755c";
      body +=
        '<circle cx="' +
        xx(p.pc1) +
        '" cy="' +
        yy(p.pc2) +
        '" r="5.5" fill="' +
        color +
        '"><title>' +
        escape(p.sample_id + " · " + p.subject_id + " · " + p.condition) +
        "</title></circle>";
    });
    const pct = dataset.fit.pca.variance_percent;
    body +=
      text(262, 249, "PC1 (" + fmt(pct[0]) + "%)", "middle") +
      '<text transform="translate(14 116) rotate(-90)" text-anchor="middle">PC2 (' +
      fmt(pct[1]) +
      "%)</text>";
    return svg(500, 258, body, "Paired PCA of log-normalized counts");
  }
  return { escape, fmt, scientific, svg, text, line, paired, cartesian, histogram, pca, tones };
})();
