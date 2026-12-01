"""Descriptive diagnostics for audited paired designs and their completed fits."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import math
from statistics import mean, median


def checked_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Digest mismatch for {path.name}")
    return data


def number(raw):
    if raw is None or raw == "NA":
        return None
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError("Nonfinite measurement in an analysis table")
    return value


def pearson(xs, ys):
    if len(xs) != len(ys) or len(xs) < 2:
        return None
    xbar, ybar = mean(xs), mean(ys)
    xx = math.fsum((x - xbar) ** 2 for x in xs)
    yy = math.fsum((y - ybar) ** 2 for y in ys)
    if not xx or not yy:
        return None
    score = math.fsum((x - xbar) * (y - ybar) for x, y in zip(xs, ys)) / math.sqrt(xx * yy)
    return max(-1., min(1., score))


def midranks(values):
    indices = sorted(range(len(values)), key=values.__getitem__)
    ranks, begin = [0.] * len(indices), 0
    while begin < len(indices):
        end = begin + 1
        while end < len(indices) and values[indices[end]] == values[indices[begin]]:
            end += 1
        average = (begin + end + 1) / 2
        for idx in indices[begin:end]:
            ranks[idx] = average
        begin = end
    return ranks


def disagreement(xs, ys, ps, qs, alpha=.05):
    length = len(xs)
    if any(len(values) != length for values in (ys, ps, qs)):
        raise ValueError("Method results require aligned feature identities")
    pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
    significant = [(p <= alpha, q <= alpha) for p, q in zip(ps, qs) if p is not None and q is not None]
    overlap = Counter(significant)
    x, y = ([row[i] for row in pairs] for i in range(2))
    union = sum(1 for a, b in significant if a or b)
    return {"features": length, "paired_effects": len(pairs), "comparable_adjusted_p": len(significant),
            "opposed_nonzero": sum(a * b < 0 for a, b in pairs),
            "zero_in_either": sum(a == 0 or b == 0 for a, b in pairs),
            "effect_spearman": pearson(midranks(x), midranks(y)),
            "median_abs_delta": median(abs(a - b) for a, b in pairs) if pairs else None,
            "called_both": overlap[True, True], "left_only": overlap[True, False],
            "right_only": overlap[False, True], "neither": overlap[False, False],
            "jaccard_called": overlap[True, True] / union if union else None, "alpha": alpha}


def filter_sweep(counts, min_counts=(1, 5, 10, 20, 50), min_samples=(1, 2, 3, 4)):
    result = []
    for threshold in min_counts:
        tally = Counter(sum(x >= threshold for x in row) for row in counts)
        for minimum in min_samples:
            result.append({"min_count": threshold, "min_samples": minimum,
                           "retained": sum(value for present, value in tally.items() if present >= minimum)})
    return result


def hist_p(values, bins=20):
    observed = [x for x in values if x is not None]
    if bins < 1 or any(not 0 <= x <= 1 for x in observed):
        raise ValueError("P-values must lie in the closed unit interval")
    counts = [0] * bins
    for p in observed:
        counts[min(bins-1, int(p*bins))] += 1
    return {"bins": counts, "observed": len(observed), "missing": len(values) - len(observed)}


def sample_relationships(count_rows, samples):
    logcounts = [[math.log2(row[i] / s["size_factor"] + 1) for row in count_rows]
                 for i, s in enumerate(samples)]
    correlations = [[pearson(x, y) for y in logcounts] for x in logcounts]
    pairs = []
    for i, j in combinations(range(len(samples)), 2):
        if samples[i]["subject_id"] == samples[j]["subject_id"]:
            pairs.append({"subject": samples[i]["subject_id"], "reference": samples[i]["sample_id"],
                          "target": samples[j]["sample_id"], "ratio_raw_library": samples[j]["raw_library_size"] /
                          samples[i]["raw_library_size"], "pearson_log_normalized": correlations[i][j]})
    return correlations, pairs


def score_truth(truth, effects, adjusted_p, alpha=.05):
    if len(truth) != len(effects) or len(effects) != len(adjusted_p):
        raise ValueError("Truth and estimated effects have different lengths")
    result = Counter()
    for state, effect, p in zip(truth, effects, adjusted_p):
        signal = state in ("up", "down")
        result["planted"] += int(signal)
        result["known_null"] += int(not signal)
        if effect is not None and signal:
            result["effect_measured"] += 1
            result["signed_correct"] += int((state == "up" and effect > 0) or (state == "down" and effect < 0))
        if p is None:
            result["missing_adjusted_p"] += 1
            continue
        called = p <= alpha
        result["true_discoveries" if signal else "false_discoveries"] += int(called)
    denom = result["true_discoveries"] + result["false_discoveries"]
    return {**result, "alpha": alpha, "realized_false_discovery_fraction": result["false_discoveries"] / denom
            if denom else None, "tested_signal_recall": result["true_discoveries"] / result["planted"]
            if result["planted"] else None}


def compare_definitions(left, right):
    keys = ("contrast", "canonical_sha256", "model", "settings")
    changes = {key: {"left": left["scientific_definition"].get(key), "right": right["scientific_definition"].get(key)}
               for key in keys if left["scientific_definition"].get(key) != right["scientific_definition"].get(key)}
    runtime_keys = ("runner", "python", "platform", "image", "nextflow_version", "workflow_source_sha256")
    execution = {k: {"left": left["execution"].get(k), "right": right["execution"].get(k)}
                 for k in runtime_keys if left["execution"].get(k) != right["execution"].get(k)}
    for key in ("r", "deseq2", "bioconductor", "platform"):
        a, b = ((m["execution"].get("fit_runtime") or {}).get(key) for m in (left, right))
        if a != b:
            execution["fit_" + key] = {"left": a, "right": b}
    return {"comparable": left["status"] == right["status"] == "fitted" and not changes and
            left["scientific_fingerprint_sha256"] == right["scientific_fingerprint_sha256"],
            "structural_differences": changes, "execution_differences": execution,
            "raw_inputs_identical": left["raw_inputs"] == right["raw_inputs"],
            "left_fingerprint": left["scientific_fingerprint_sha256"], "right_fingerprint": right["scientific_fingerprint_sha256"]}
