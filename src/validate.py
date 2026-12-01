"""Validate a paired count contrast and write canonical TSVs only after it passes."""

import argparse
from collections import Counter, defaultdict
import csv
from hashlib import md5, sha256
import io
import json
from pathlib import Path
import re


SAMPLE_COLUMNS = ("sample_id", "subject_id", "condition")
MAX_COUNT = 2_147_483_647
MAX_TABLE_BYTES = 128 * 1024 * 1024
MAX_ISSUES = 100
LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,79}\Z")


class Issues:
    def __init__(self):
        self.total = 0
        self.items = []

    def add(self, code, message, table, **location):
        self.total += 1
        if len(self.items) < MAX_ISSUES:
            self.items.append({"code": code, "message": message, "table": table, **location})


def file_record(path):
    data = path.read_bytes()
    return {"filename": path.name, "bytes": len(data), "sha256": sha256(data).hexdigest()}


def write_json(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")


def write_tsv(path, header, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writerow(header)
        writer.writerows(rows)


def read_table(path, table, issues):
    record = None
    digest_md5 = None
    try:
        if not path.is_file() or path.stat().st_size > MAX_TABLE_BYTES:
            raise ValueError("expected a regular TSV of at most 128 MiB")
        with path.open("rb") as stream:
            raw = stream.read(MAX_TABLE_BYTES + 1)
        if len(raw) > MAX_TABLE_BYTES:
            raise ValueError("TSV exceeds 128 MiB")
        record = {"filename": path.name, "bytes": len(raw), "sha256": sha256(raw).hexdigest()}
        digest_md5 = md5(raw, usedforsecurity=False).hexdigest()
        text = io.StringIO(raw.decode("utf-8-sig"), newline="")
        rows = list(csv.reader(text, delimiter="\t", quoting=csv.QUOTE_NONE, strict=True))
    except (OSError, UnicodeError, csv.Error, ValueError) as error:
        issues.add("UNREADABLE_TSV", str(error), table)
        return [], [], record, digest_md5
    if not rows:
        issues.add("EMPTY_TSV", "This table has no header.", table)
        return [], [], record, digest_md5
    return rows[0], rows[1:], record, digest_md5


def valid_id(value):
    return bool(value) and value == value.strip() and value.isprintable()


def parse_sample_rows(header, rows, issues):
    if len(header) != len(SAMPLE_COLUMNS) or set(header) != set(SAMPLE_COLUMNS):
        issues.add("SAMPLE_HEADER", "Expected sample_id, subject_id and condition exactly once.", "samples")
        return []
    positions = tuple(header.index(name) for name in SAMPLE_COLUMNS)
    samples = []
    seen = set()
    for line, row in enumerate(rows, start=2):
        if len(row) != len(header):
            issues.add("SAMPLE_ROW_WIDTH", "Sample row has the wrong number of fields.", "samples", line=line)
            continue
        sample, subject, condition = [row[index] for index in positions]
        if not all(map(valid_id, (sample, subject, condition))):
            issues.add("EMPTY_OR_INVALID_ID", "Sample IDs, subject IDs and conditions must be printable and unpadded.",
                       "samples", line=line)
            continue
        if sample in seen:
            issues.add("DUPLICATE_SAMPLE_ID", f"Sample {sample} appears more than once.", "samples", line=line,
                       sample_id=sample, subject_id=subject)
        seen.add(sample)
        samples.append((sample, subject, condition))
    if not samples:
        issues.add("NO_SAMPLES", "No complete sample rows were found.", "samples")
    return samples


def parse_counts(header, rows, issues):
    if len(header) < 2 or header[0] != "gene_id" or not all(map(valid_id, header)):
        issues.add("COUNT_HEADER", "Expected gene_id followed by at least one valid sample ID.", "counts")
        return [], {}
    count_samples = header[1:]
    for name, frequency in Counter(header).items():
        if frequency > 1:
            issues.add("DUPLICATE_COUNT_HEADER", f"Column {name} appears more than once.", "counts", sample_id=name)

    matrix = {}
    seen = set()
    totals = [0] * len(count_samples)
    for line, row in enumerate(rows, start=2):
        if len(row) != len(header):
            issues.add("COUNT_ROW_WIDTH", "Count row has the wrong number of fields.", "counts", line=line)
            continue
        gene = row[0]
        if not valid_id(gene):
            issues.add("EMPTY_OR_INVALID_ID", "gene_id must be printable and unpadded.", "counts", line=line)
            continue
        if gene in seen:
            issues.add("DUPLICATE_GENE_ID", f"Gene {gene} appears more than once.", "counts", line=line, gene_id=gene)
            continue
        seen.add(gene)
        values = []
        for sample, token in zip(count_samples, row[1:], strict=True):
            if token[:1] == "-" and re.fullmatch(r"[0-9]+", token[1:]):
                code, message = "NEGATIVE_COUNT", "Counts must be non-negative."
            elif not re.fullmatch(r"[0-9]+", token):
                code, message = "NON_INTEGER_COUNT", "Use a base-10 integer token without a decimal or exponent."
            else:
                digits = token.lstrip("0") or "0"
                if len(digits) <= 10 and int(digits) <= MAX_COUNT:
                    values.append(int(digits))
                    continue
                code, message = "COUNT_OUT_OF_RANGE", f"Counts must fit in an R integer (maximum {MAX_COUNT})."
            issues.add(code, message, "counts", line=line, gene_id=gene, sample_id=sample)
        if len(values) == len(count_samples):
            matrix[gene] = values
            totals = [left + right for left, right in zip(totals, values, strict=True)]
    if not rows:
        issues.add("NO_GENES", "The count matrix has no data rows.", "counts")
    if len(matrix) == len(rows) and matrix:
        for sample, total in zip(count_samples, totals, strict=True):
            if total == 0:
                issues.add("ZERO_LIBRARY", f"Sample {sample} has an all-zero library.", "counts", sample_id=sample)
    return count_samples, matrix


def pairing_grid(samples, reference, target, issues):
    subjects = defaultdict(lambda: defaultdict(list))
    for sample, subject, condition in samples:
        subjects[subject][condition].append(sample)
        if condition not in (reference, target):
            issues.add("UNEXPECTED_CONDITION", f"Condition {condition} is outside the requested contrast.",
                       "samples", sample_id=sample, subject_id=subject, condition=condition)

    grid = []
    for subject, conditions in sorted(subjects.items()):
        reference_ids = sorted(conditions.get(reference, []))
        target_ids = sorted(conditions.get(target, []))
        others = sorted(set(conditions) - {reference, target})
        complete = len(reference_ids) == len(target_ids) == 1 and not others
        for condition, identifiers in ((reference, reference_ids), (target, target_ids)):
            if not identifiers:
                issues.add("INCOMPLETE_PAIR", f"Subject {subject} has no {condition} sample.",
                           "samples", subject_id=subject, condition=condition)
            elif len(identifiers) > 1:
                issues.add("PAIR_CARDINALITY", f"Subject {subject} has {len(identifiers)} {condition} samples.",
                           "samples", subject_id=subject, condition=condition)
        grid.append({"subject_id": subject, "reference_sample_ids": reference_ids, "target_sample_ids": target_ids,
                     "other_conditions": others, "status": "complete" if complete else "incomplete"})
    if len(subjects) < 2:
        issues.add("INSUFFICIENT_PAIRS", "At least two subjects are needed for positive residual degrees of freedom.",
                   "samples")
    return grid


def read_source(path, counts_record, samples_record, counts_md5, samples_md5, issues):
    if path is None:
        return None, None
    try:
        if not path.is_file() or path.stat().st_size > 131_072:
            raise ValueError("expected a source receipt JSON of at most 128 KiB")
        raw = path.read_bytes()
        record = {"filename": path.name, "bytes": len(raw), "sha256": sha256(raw).hexdigest()}
        source = json.loads(raw.decode("utf-8"), parse_constant=reject_json_constant)
        if not isinstance(source, dict) or source.get("schema_version") != 1:
            raise ValueError("expected a version 1 source receipt")
        if source.get("kind") == "fixture":
            expected = source["files_sha256"]
            observed = {"counts.tsv": (counts_record or {}).get("sha256"),
                        "samples.tsv": (samples_record or {}).get("sha256")}
        elif source.get("kind") == "airway":
            lock_path = Path(__file__).resolve().parents[1] / "data/airway/source.json"
            lock = json.loads(lock_path.read_text(encoding="utf-8"))
            pinned = lock["exported_tsv_sha256"]
            raw_sha = {"counts": (counts_record or {}).get("sha256"), "samples": (samples_record or {}).get("sha256")}
            if (raw_sha != pinned or source.get("exported_files_sha256", pinned) != pinned or
                    source.get("accession") != lock["accession"] or source.get("archive") != lock["archive"] or
                    source.get("assay") != lock["assay"] or source.get("sample_mapping") != lock["sample_mapping"]):
                raise ValueError("inputs or source metadata differ from the locked original airway assay")
            expected = source["exported_files_md5"]
            observed = {"counts": counts_md5, "samples": samples_md5}
        elif source.get("kind") == "parathyroid":
            lock_path = Path(__file__).resolve().parents[1] / "data/parathyroid/source.json"
            lock = json.loads(lock_path.read_bytes())
            keys = ("accession", "study_doi", "package_version", "archive", "assay", "sample_mapping", "time", "contrast")
            if (any(source.get(key) != lock[key] for key in keys) or
                    source.get("exported_files_sha256") != lock["exported_tsv_sha256"]):
                raise ValueError("source metadata differ from the registered 48-hour parathyroid case")
            expected = lock["exported_tsv_sha256"]
            observed = {"counts": (counts_record or {}).get("sha256"), "samples": (samples_record or {}).get("sha256")}
        elif source.get("kind") == "nfcore_differentialabundance":
            if (source.get("upstream_pipeline") != "nf-core/differentialabundance" or
                    source.get("supported_upstream_version") != "2.0.0" or source.get("adapter_version") != 1 or
                    source.get("assay") != "counts" or source.get("normalized") is not False or
                    source.get("replaced") is not False):
                raise ValueError("expected an original integer-count assay from the supported nf-core adapter")
            for key in ("object_sha256", "mapping_sha256"):
                value = source.get(key)
                if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
                    raise ValueError("the adapter receipt requires source-object and mapping SHA-256 identities")
            expected = source["exported_files_sha256"]
            observed = {"counts": (counts_record or {}).get("sha256"), "samples": (samples_record or {}).get("sha256")}
        else:
            raise ValueError("unrecognized data source receipt")
        if not all(digest and expected[key] == digest for key, digest in observed.items()):
            raise ValueError("source receipt hashes differ from the supplied TSVs")
    except (OSError, UnicodeError, ValueError, KeyError, TypeError) as error:
        issues.add("SOURCE_RECEIPT_MISMATCH", str(error), "source")
        return None, None
    return source, record


def reject_json_constant(value):
    raise ValueError(f"{value} is not a valid JSON value in a source receipt")


def validate(counts_path, samples_path, reference, target, out, source_path=None):
    """Write an audit even when structural checks reject the fit."""
    out.mkdir(parents=True, exist_ok=False)
    issues = Issues()
    if not all(LABEL.fullmatch(value) for value in (reference, target)) or reference == target:
        issues.add("INVALID_CONTRAST", "Use two distinct explicit labels with letters, digits, dot, dash or underscore.",
                   "contrast")
    counts_header, counts_rows, counts_record, counts_md5 = read_table(counts_path, "counts", issues)
    samples_header, samples_rows, samples_record, samples_md5 = read_table(samples_path, "samples", issues)
    sample_sheet = parse_sample_rows(samples_header, samples_rows, issues)
    count_samples, counts = parse_counts(counts_header, counts_rows, issues)
    sheet_samples = [row[0] for row in sample_sheet]
    counts_only = sorted(set(count_samples) - set(sheet_samples))
    sheet_only = sorted(set(sheet_samples) - set(count_samples))
    if counts_only or sheet_only:
        issues.add("SAMPLE_SET_MISMATCH", "The count columns and sample sheet must identify the same samples.",
                   "inputs")
    grid = pairing_grid(sample_sheet, reference, target, issues)
    source, source_record = read_source(source_path, counts_record, samples_record, counts_md5, samples_md5, issues)
    canonical = None
    canonical_ids = None
    if not issues.total:
        aligned = sorted(sample_sheet, key=lambda row: (row[1], row[2] != reference, row[0]))
        canonical_ids = [row[0] for row in aligned]
        positions = {sample: index for index, sample in enumerate(count_samples)}
        indices = [positions[sample] for sample in canonical_ids]
        out_counts = out / "counts.tsv"
        out_samples = out / "samples.tsv"
        write_tsv(out_counts, ("gene_id", *canonical_ids),
                  ([gene, *(counts[gene][index] for index in indices)] for gene in sorted(counts)))
        write_tsv(out_samples, SAMPLE_COLUMNS, aligned)
        canonical = {"counts": file_record(out_counts), "samples": file_record(out_samples)}

    audit = {
        "schema_version": 1,
        "status": "rejected" if issues.total else "accepted",
        "contrast": {"reference": reference, "target": target, "design": "~ subject_id + condition"},
        "dimensions": {"features_in_counts": len(counts_rows), "samples_in_counts": len(count_samples),
                       "samples_in_sheet": len(samples_rows), "subjects": len(grid),
                       "complete_pairs": sum(row["status"] == "complete" for row in grid)},
        "pair_grid": grid,
        "sample_alignment": {"counts_order": count_samples, "sheet_order": sheet_samples,
                             "counts_only": counts_only, "sheet_only": sheet_only,
                             "canonical_order": canonical_ids,
                             "reordered_counts": canonical_ids is not None and canonical_ids != count_samples,
                             "reordered_sheet": canonical_ids is not None and canonical_ids != sheet_samples},
        "inputs": {"counts": counts_record, "samples": samples_record, "source": source_record},
        "source": source,
        "canonical_inputs": canonical,
        "issue_count": issues.total,
        "suppressed_issue_count": issues.total - len(issues.items),
        "issues": issues.items,
    }
    write_json(out / "design_audit.json", audit)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--source", type=Path)
    args = parser.parse_args()
    try:
        audit = validate(args.counts, args.samples, args.reference, args.target, args.out, args.source)
    except OSError as error:
        parser.exit(3, f"could not write design audit: {error}\n")
    print(f"Design {audit['status']}: {audit['dimensions']['complete_pairs']} complete pairs, "
          f"{audit['issue_count']} issues. Audit at {args.out / 'design_audit.json'}")
    return 0 if audit["status"] == "accepted" else 2


if __name__ == "__main__":
    raise SystemExit(main())
