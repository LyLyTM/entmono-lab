"""Scans and tables built on core: monotonicity grid, hyperbolic
windows, general-ell comparison, transversality signs."""
from __future__ import annotations

import math
from fractions import Fraction

from .core import (attracting_cycle, c_min, entropy_estimate,
                   entropy_markov, hyperbolic_fraction,
                   inverse_derivative_sum, superstable_bisect,
                   transversality, word_count)

# Superstable centres: period -> exact-sign bisection bracket.
# p=1: c=0, p=2: c=-1 exactly; p>=3 brackets chosen inside the
# corresponding hyperbolic windows (sign change verified in tests).
CENTRE_BRACKETS = {
    3: (Fraction(-176, 100), Fraction(-175, 100)),
    4: (Fraction(-132, 100), Fraction(-130, 100)),
    5: (Fraction(-163, 100), Fraction(-162, 100)),
    6: (Fraction(-148, 100), Fraction(-147, 100)),
}


def centre(p: int) -> float:
    if p == 1:
        return 0.0
    if p == 2:
        return -1.0
    lo, hi = superstable_bisect(p, *CENTRE_BRACKETS[p])
    return float((lo + hi) / 2)


def monotonicity_grid(ell: float = 2.0, step: float = 0.025,
                      n: int = 12) -> list[tuple[float, float]]:
    """Entropy estimate along c from c_min(ell) up to the tangent
    threshold; returns [(c, h_est)] with c increasing."""
    lo = c_min(ell)
    bstar = (1.0 / ell) ** (1.0 / (ell - 1.0))
    hi = bstar - bstar ** ell  # tangent threshold (0.25 for ell=2)
    rows = []
    c = lo
    while c < hi - step / 2:
        rows.append((round(c, 6), entropy_estimate(c, n, ell)))
        c += step
    return rows


def monotonicity_violations(rows: list[tuple[float, float]],
                            tol: float = 0.02) -> list[tuple[float, float, float]]:
    """Adjacent increases of the estimate above tolerance (finite-n
    noise floor) as c grows: [(c, h_prev, h)]."""
    out = []
    for (c0, h0), (c1, h1) in zip(rows, rows[1:]):
        if h1 > h0 + tol:
            out.append((c1, h0, h1))
    return out


def window_scan(period: int, lo: float, hi: float,
                samples: int = 4001) -> tuple[float, float] | None:
    """Approximate parameter interval where the attracting cycle has
    the given period, by grid scan."""
    hits = [lo + (hi - lo) * i / (samples - 1) for i in range(samples)
            if attracting_cycle(lo + (hi - lo) * i / (samples - 1))[0] == period]
    return (min(hits), max(hits)) if hits else None


def centre_table() -> list[dict]:
    rows = []
    for p in range(1, 7):
        c = centre(p)
        h, M = entropy_markov(c, p)
        rows.append({
            "period": p, "c": c, "entropy": h,
            "matrix_size": len(M),
            "transversality": transversality(c, p),
            "word_ratio_h": entropy_estimate(c, 12),
        })
    return rows


def ell_table() -> list[dict]:
    rows = []
    for ell in (1.5, 2.0, 3.0, 4.0):
        lo = c_min(ell)
        rows.append({
            "ell": ell, "c_min": lo,
            "h_at_cmin": entropy_estimate(lo, 12, ell),
            "h_mid": entropy_estimate(lo / 2, 12, ell),
            "violations": len(monotonicity_violations(
                monotonicity_grid(ell, step=abs(lo) / 40))),
        })
    return rows


def inverse_sum_table() -> dict[float, list[float]]:
    return {c: [inverse_derivative_sum(c, n) for n in range(1, 9)]
            for c in (-2.0, -1.9, centre(3), -1.5, -1.0)}


def hyperbolic_table() -> list[tuple[float, float, float, dict]]:
    return [(lo, hi, *hyperbolic_fraction(lo, hi, samples=1000))
            for lo, hi in ((-2.0, 0.25), (-1.8, -1.7), (-1.45, -1.35),
                           (-1.76, -1.75))]
