"use strict";
globalThis.LedgerDesign = (() => {
  function split(text) {
    let raw = text.replace(/^\uFEFF/, "").replace(/\r\n?/g, "\n");
    if (raw.endsWith("\n")) raw = raw.slice(0, -1);
    return raw.split("\n").map((row) => row.split("\t"));
  }
  function inspectCounts(text) {
    const [header, ...rows] = split(text),
      ids = header.slice(1),
      issues = [];
    if (header[0] !== "gene_id" || !ids.length)
      throw Error("The count table needs a gene_id column and sample columns.");
    if (new Set(ids).size !== ids.length) issues.push("DUPLICATE_COUNT_HEADER");
    const geneIds = new Set(),
      nonzero = ids.map(() => false);
    for (const row of rows) {
      if (row.length !== header.length || !row[0] || row[0].trim() !== row[0]) {
        issues.push("INVALID_COUNT_ROW");
        continue;
      }
      if (geneIds.has(row[0])) issues.push("DUPLICATE_GENE_ID");
      geneIds.add(row[0]);
      for (let i = 1; i < row.length; i++) {
        const raw = row[i];
        if (/^-\d+$/.test(raw)) issues.push("NEGATIVE_COUNT");
        else if (!/^\d+$/.test(raw) || Number(raw) > 2147483647) issues.push("NON_INTEGER_COUNT");
        else if (Number(raw) > 0) nonzero[i - 1] = true;
      }
    }
    if (!rows.length) issues.push("EMPTY_COUNTS");
    if (nonzero.some((x) => !x)) issues.push("ZERO_LIBRARY");
    return { ids, issues: [...new Set(issues)], features: geneIds.size };
  }
  function preview(text, countIds, reference, target, countIssues = []) {
    const [header, ...raw] = split(text),
      fields = ["sample_id", "subject_id", "condition"],
      issues = new Set(countIssues);
    if (header.length !== 3 || fields.some((f) => !header.includes(f)))
      throw Error("Expected sample_id, subject_id and condition as TSV columns.");
    const index = fields.map((f) => header.indexOf(f)),
      seen = new Set(),
      pairs = new Map();
    if (!reference || !target || reference === target) issues.add("INVALID_CONTRAST");
    for (const row of raw) {
      if (row.length !== 3) {
        issues.add("INVALID_SAMPLE_ROW");
        continue;
      }
      const [s, p, c] = index.map((i) => row[i]);
      if ([s, p, c].some((x) => !x || x.trim() !== x)) {
        issues.add("INVALID_SAMPLE_ROW");
        continue;
      }
      if (seen.has(s)) issues.add("DUPLICATE_SAMPLE_ID");
      seen.add(s);
      if (!pairs.has(p))
        pairs.set(p, {
          subject_id: p,
          reference_sample_ids: [],
          target_sample_ids: [],
          other_conditions: [],
          status: "complete",
        });
      const pair = pairs.get(p);
      if (c === reference) pair.reference_sample_ids.push(s);
      else if (c === target) pair.target_sample_ids.push(s);
      else {
        issues.add("UNEXPECTED_CONDITION");
        pair.other_conditions.push(c);
      }
    }
    const countsOnly = countIds.filter((x) => !seen.has(x)),
      countSet = new Set(countIds),
      sheetOnly = [...seen].filter((x) => !countSet.has(x));
    if (countsOnly.length || sheetOnly.length) issues.add("SAMPLE_SET_MISMATCH");
    let complete = 0;
    for (const pair of pairs.values()) {
      const a = pair.reference_sample_ids.length,
        b = pair.target_sample_ids.length;
      if (!a || !b) {
        pair.status = "incomplete";
        issues.add("INCOMPLETE_PAIR");
      }
      if (a > 1 || b > 1) {
        pair.status = "repeated";
        issues.add("PAIR_CARDINALITY");
      }
      if (a === 1 && b === 1 && !pair.other_conditions.length) complete++;
    }
    if (complete < 2) issues.add("INSUFFICIENT_PAIRS");
    return {
      status: issues.size ? "rejected" : "accepted",
      codes: [...issues],
      grid: [...pairs.values()],
      counts_only: countsOnly,
      sheet_only: sheetOnly,
      complete_pairs: complete,
      reference,
      target,
      engine: "browser design preview",
    };
  }
  return { split, inspectCounts, preview };
})();
