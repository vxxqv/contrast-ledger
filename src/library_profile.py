"""Library composition from all raw features before count filtering."""

import math


def profile(counts, bins=100):
    if isinstance(bins, bool) or not isinstance(bins, int) or bins < 1:
        raise ValueError("At least one Lorenz interval is required.")
    if not counts or any(type(x) is not int or x < 0 for x in counts):
        raise ValueError("Expected nonnegative raw integers.")
    ordered = sorted(counts)
    total = sum(ordered)
    n = len(ordered)
    if total == 0:
        raise ValueError("A zero-size library has no abundance composition.")
    curve = [0.0]
    summed = 0
    previous = 0
    for k in range(1, bins + 1):
        position = k * n / bins
        whole = math.floor(position)
        summed += sum(ordered[previous:whole])
        previous = whole
        fraction = position - whole
        curve.append((summed + fraction * ordered[whole]) / total if whole < n else 1.0)
    gini = (2 * sum(i * x for i, x in enumerate(ordered, 1))) / (n * total) - (n + 1) / n
    entropy = -math.fsum((x / total) * math.log(x / total) for x in ordered if x)
    return {
        "features": n,
        "library_counts": total,
        "nonzero": n - ordered.count(0),
        "at_least_10": sum(x >= 10 for x in ordered),
        "median_count": (ordered[(n - 1) // 2] + ordered[n // 2]) / 2,
        "max_count": ordered[-1],
        "top_10_fraction": sum(ordered[-10:]) / total,
        "top_100_fraction": sum(ordered[-100:]) / total,
        "gini": max(0.0, min(1.0, gini)),
        "shannon_effective_features": math.exp(entropy),
        "lorenz": curve,
    }
