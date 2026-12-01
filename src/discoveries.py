"""Compare method discovery calls and evaluate pointwise DESeq2 Wald intervals."""

from math import isfinite
from statistics import NormalDist


def mask(effects, adjusted, alpha=.05, magnitude=0., direction="any"):
    if not 0 < alpha < 1 or not isfinite(magnitude) or magnitude < 0 or direction not in ("any", "up", "down"):
        raise ValueError("Choose 0 < alpha < 1, a finite magnitude >= 0, and one direction.")
    if len(effects) != 3 or len(adjusted) != 3:
        raise ValueError("Expected three fitted methods for each feature.")
    result = 0
    for index, (lfc, q) in enumerate(zip(effects, adjusted, strict=True)):
        if lfc is None or q is None:
            return None
        if not isfinite(lfc) or not 0 <= q <= 1:
            raise ValueError("Effects must be finite and adjusted p-values must lie in [0, 1].")
        if q <= alpha and abs(lfc) >= magnitude and (direction == "any" or
                (direction == "up" and lfc > 0) or (direction == "down" and lfc < 0)):
            result |= 1 << index
    return result


def interval(effect, se, confidence=.95, margin=0.):
    if not 0 < confidence < 1 or margin < 0 or not isfinite(margin):
        raise ValueError("Confidence must lie in (0, 1) and the magnitude margin must be finite and nonnegative.")
    if effect is None or se is None:
        return None
    if not isfinite(effect) or not isfinite(se) or se < 0:
        raise ValueError("Expected a finite effect and a nonnegative finite Wald standard error.")
    z = NormalDist().inv_cdf((1 + confidence) / 2)
    lower, upper = effect - z * se, effect + z * se
    label = ("above" if lower > margin else "below" if upper < -margin else
             "inside" if lower >= -margin and upper <= margin else "overlaps")
    return {"lower": lower, "upper": upper, "classification": label}
