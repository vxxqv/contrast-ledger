"""Descriptive variance components, exact paired sign flips and within-pair covariation."""

from itertools import product
from math import fsum, isfinite, log2
from statistics import mean

from analysis_tools import midranks, pearson


def paired_values(counts, samples, contrast):
    if len(counts) != len(samples):
        raise ValueError("Expected one count per registered sample")
    pairs = {}
    sides = (contrast["reference"], contrast["target"])
    for count, sample in zip(counts, samples, strict=True):
        factor = float(sample["size_factor"])
        if type(count) is not int or count < 0 or not isfinite(factor) or factor <= 0:
            raise ValueError("Nonnegative integer counts and positive finite size factors are required")
        subject, condition = sample["subject_id"], sample["condition"]
        row = pairs.setdefault(subject, {})
        if condition not in sides or condition in row:
            raise ValueError("Unexpected condition or duplicate subject–condition cell")
        row[condition] = log2(1 + count / factor)
    if len(pairs) < 2 or any(set(row) != set(sides) for row in pairs.values()):
        raise ValueError("The descriptive analysis requires at least two complete pairs")
    return [(subject, pairs[subject][sides[0]], pairs[subject][sides[1]]) for subject in sorted(pairs)]


def partition(rows):
    total_mean = mean(x for _, a, b in rows for x in (a, b))
    means = [mean(row[i] for row in rows) for i in (1, 2)]
    pair_means = [(a + b) / 2 for _, a, b in rows]
    subject = 2 * fsum((v - total_mean) ** 2 for v in pair_means)
    condition = len(rows) * fsum((v - total_mean) ** 2 for v in means)
    residual = fsum((v - p - means[j] + total_mean) ** 2 for (_, a, b), p in zip(rows, pair_means)
                    for j, v in enumerate((a, b)))
    total = fsum((v - total_mean) ** 2 for _, a, b in rows for v in (a, b))
    return {"total_ss": total, "subject_ss": subject, "condition_ss": condition, "residual_ss": residual}


def sign_distribution(differences):
    if not 2 <= len(differences) <= 12 or not all(map(isfinite, differences)):
        raise ValueError("Exact enumeration supports two to twelve finite pair differences")
    observed = mean(differences)
    values = [fsum(a * b for a, b in zip(differences, signs)) / len(differences)
              for signs in product((-1, 1), repeat=len(differences))]
    tolerance = max(1., abs(observed)) * 1e-12
    extrema = sum(abs(v) >= abs(observed) - tolerance for v in values)
    return {"mean_log_difference": observed, "assignments": len(values), "as_extreme": extrema,
            "exact_two_sided_p": extrema / len(values), "means": values}


def relationship(left, right):
    if [r[0] for r in left] != [r[0] for r in right]:
        raise ValueError("Gene profiles must describe the same paired subjects")
    transforms = {
        "pooled samples": lambda rows: [v for _, a, b in rows for v in (a, b)],
        "subject means": lambda rows: [(a + b) / 2 for _, a, b in rows],
        "target minus reference": lambda rows: [b - a for _, a, b in rows],
    }
    output = {}
    for name, values in transforms.items():
        x, y = values(left), values(right)
        output[name] = {"observations": len(x), "pearson": pearson(x, y),
                        "spearman": pearson(midranks(x), midranks(y))}
    return output
