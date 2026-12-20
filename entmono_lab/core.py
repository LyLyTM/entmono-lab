"""Exact/numeric laboratory for entropy monotonicity of f_c(x)=|x|^ell+c.

Paper: Daniel Smania, "Monotonicity of entropy and density of
hyperbolicity for |x|^ell+c", arXiv:2612.28929 (submitted 17 Dec 2026).
Only the abstract was read; this lab independently probes the two
headline claims (entropy nonincreasing in c; hyperbolic parameters open
and dense) plus positive transversality at periodic critical point,
with exact rational arithmetic where possible.

Layers
------
1. Exact (Fraction, ell=2): critical orbit, kneading symbols, sign of
   f_c^p(0) as a polynomial in c, superstable centres by exact-sign
   bisection.
2. Markov (integer matrix): for postcritically finite parameters the
   postcritical partition gives an integer transition matrix; entropy
   is log of its Perron root, obtained from the exact characteristic
   polynomial (Faddeev-LeVerrier over Fraction).
3. Float: admissible-word counts from the preimage partition of 0
   (lap/itinerary growth), attracting-cycle multipliers, hyperbolic
   scans, inverse-derivative (transfer) sums, general ell>1.
"""
from __future__ import annotations

import math
from fractions import Fraction

# ---------------------------------------------------------------- exact


def crit_orbit_fraction(c: Fraction, n: int) -> list[Fraction]:
    """[f(0), f^2(0), ..., f^n(0)] for f(x)=x^2+c, exact."""
    x = Fraction(0)
    out = []
    for _ in range(n):
        x = x * x + c
        out.append(x)
    return out


def kneading_fraction(c: Fraction, n: int) -> str:
    """First n kneading symbols of the critical value orbit.

    Symbol of f^k(0) is 'L' if <0, 'C' if =0, 'R' if >0.  Stops early
    with 'E' once |f^k(0)|>2 (escape: orbit diverges for ell=2).
    """
    x = Fraction(0)
    out = []
    for _ in range(n):
        x = x * x + c
        if x == 0:
            out.append("C")
        elif x < 0:
            out.append("L")
        else:
            out.append("R")
        if abs(x) > 2:
            out.append("E")
            break
    return "".join(out)


def superstable_bisect(p: int, lo: Fraction, hi: Fraction,
                       iters: int = 80) -> tuple[Fraction, Fraction]:
    """Bracket a superstable centre of period p: f_c^p(0)=0.

    Requires sign change of the exact polynomial c -> f_c^p(0) on
    [lo, hi].  Returns a bracket of width (hi-lo)/2^iters.
    """
    def g(c: Fraction) -> Fraction:
        return crit_orbit_fraction(c, p)[-1]

    glo, ghi = g(lo), g(hi)
    if glo == 0:
        return lo, lo
    if ghi == 0:
        return hi, hi
    if (glo < 0) == (ghi < 0):
        raise ValueError("no sign change on bracket")
    for _ in range(iters):
        mid = (lo + hi) / 2
        gm = g(mid)
        if gm == 0:
            return mid, mid
        if (gm < 0) == (glo < 0):
            lo, glo = mid, gm
        else:
            hi, ghi = mid, gm
    return lo, hi


def transversality(c: float, p: int) -> float:
    """d/dc f_c^p(0) at (float) c, by the variational recurrence.

    x_{k+1}=x_k^2+c, x_0=0  =>  dx_{k+1}=2 x_k dx_k + 1, dx_0=0.
    Positive transversality in the paper is this derivative being
    nonzero (with a definite sign pattern) at superstable centres.
    """
    x, dx = 0.0, 0.0
    for _ in range(p):
        dx = 2.0 * x * dx + 1.0
        x = x * x + c
    return dx


# ---------------------------------------------------------------- Markov


def beta_fixed(c: float, ell: float = 2.0) -> float:
    """Positive fixed point beta of |x|^ell+c (right end of invariant
    interval [-beta, beta]); requires c <= max of beta-beta^ell."""
    # g(beta)=beta^ell+c-beta; largest root: scan for the last
    # negative-to-positive sign change, then bisect.
    lo = hi = None
    prev_x, prev_g = 0.0, c
    for i in range(1, 4001):
        x = 4.0 * i / 4000
        g = x ** ell + c - x
        if prev_g < 0 <= g:
            lo, hi = prev_x, x
        prev_x, prev_g = x, g
    if lo is None:
        raise ValueError("no invariant interval (c above tangent threshold)")
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid ** ell + c > mid:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def markov_matrix(c: float, p: int) -> list[list[int]]:
    """Transition matrix of the postcritical partition for a
    superstable period-p parameter (ell=2).

    Partition points: postcritical orbit {0, f(0), ..., f^{p-1}(0)}
    plus the endpoints +-beta of the invariant interval.  Entry
    M[i][j]=1 iff f(interval i) covers interval j.
    """
    xs = [0.0]
    for _ in range(p - 1):
        xs.append(xs[-1] ** 2 + c)
    beta = beta_fixed(c)
    pts = sorted({round(x, 10) for x in xs} | {-round(beta, 10),
                                               round(beta, 10)})
    ivs = list(zip(pts, pts[1:]))
    M = [[0] * len(ivs) for _ in ivs]
    for i, (a, b) in enumerate(ivs):
        fa, fb = a * a + c, b * b + c
        lo, hi = min(fa, fb), max(fa, fb)
        for j, (d, e) in enumerate(ivs):
            if lo <= d + 1e-9 and hi >= e - 1e-9:
                M[i][j] = 1
    return M


def char_poly(M: list[list[int]]) -> list[Fraction]:
    """Characteristic polynomial coefficients (highest first) of an
    integer matrix, exact via Faddeev-LeVerrier."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    coeffs = [Fraction(1)]
    Mk = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        # Mk = A (M_{k-1} + c_{k-1} I)
        B = [[Mk[i][j] + (coeffs[-1] if i == j else Fraction(0))
              for j in range(n)] for i in range(n)]
        Mk = [[sum(A[i][t] * B[t][j] for t in range(n))
               for j in range(n)] for i in range(n)]
        coeffs.append(-sum(Mk[i][i] for i in range(n)) / k)
    return coeffs


def largest_real_root(coeffs: list[Fraction], hi: float = 4.0) -> float:
    """Largest real root in [0, hi] by sign scan + bisection (float)."""
    def ev(x: float) -> float:
        v = 0.0
        for a in coeffs:
            v = v * x + float(a)
        return v

    steps = 4000
    prev_x, prev_v = 0.0, ev(0.0)
    root = 0.0
    for i in range(1, steps + 1):
        x = hi * i / steps
        v = ev(x)
        if v == 0.0:
            root = x
        elif prev_v != 0.0 and (v < 0) != (prev_v < 0):
            a, b, fa = prev_x, x, prev_v
            for _ in range(80):
                m = (a + b) / 2
                fm = ev(m)
                if (fm < 0) == (fa < 0):
                    a, fa = m, fm
                else:
                    b = m
            root = (a + b) / 2
        prev_x, prev_v = x, v
    return root


def entropy_markov(c: float, p: int) -> tuple[float, list[list[int]]]:
    """Topological entropy log(Perron root) at a superstable centre."""
    M = markov_matrix(c, p)
    rho = largest_real_root(char_poly(M))
    return (math.log(rho) if rho > 1.0 else 0.0), M


# ---------------------------------------------------------------- float


def word_count(c: float, n: int, ell: float = 2.0) -> int:
    """Number of admissible itineraries of length n.

    Partition [-beta, beta] by all preimages of the critical point 0
    of depth < n; each open cell has constant itinerary of length n.
    Count distinct itineraries (sampled at cell midpoints).
    """
    pts = [0.0]
    allpts = [0.0]
    for _ in range(n - 1):
        new = []
        for y in pts:
            if y - c >= 0:
                r = (y - c) ** (1.0 / ell)
                new += [r, -r]
        pts = new
        allpts += pts
    beta = beta_fixed(c, ell)
    bounds = [-beta] + sorted(p for p in allpts if -beta < p < beta) + [beta]
    words = set()
    for a, b in zip(bounds, bounds[1:]):
        if b - a < 1e-13:
            continue
        x = (a + b) / 2
        w = []
        for _ in range(n):
            w.append("L" if x < 0 else "R")
            x = abs(x) ** ell + c
            if abs(x) > 10:
                break
        words.add("".join(w))
    return len(words)


def entropy_estimate(c: float, n: int = 12, ell: float = 2.0) -> float:
    """log(w_n / w_{n-1}): finite-n growth estimate of entropy."""
    return math.log(word_count(c, n, ell) / word_count(c, n - 1, ell))


def attracting_cycle(c: float, ell: float = 2.0, iters: int = 4000,
                     max_period: int = 64) -> tuple[int | None, float | None]:
    """Period and multiplier of the attracting cycle seen from the
    critical point, or (None, None) if none detected / escape."""
    x = 0.0
    for _ in range(iters):
        x = abs(x) ** ell + c
        if abs(x) > 10:
            return None, None
    y = x
    for p in range(1, max_period + 1):
        y = abs(y) ** ell + c
        if abs(y - x) < 1e-10:
            m = 1.0
            z = x
            for _ in range(p):
                m *= ell * abs(z) ** (ell - 1) if z != 0 else 0.0
                z = abs(z) ** ell + c
            return p, m
    return None, None


def hyperbolic_fraction(lo: float, hi: float, samples: int = 2000,
                        ell: float = 2.0) -> tuple[float, dict[int, int]]:
    """Fraction of grid parameters with an attracting cycle
    (|multiplier| < 0.999), and period histogram."""
    hyp = 0
    hist: dict[int, int] = {}
    for i in range(samples):
        c = lo + (hi - lo) * i / (samples - 1)
        p, m = attracting_cycle(c, ell)
        if p is not None and m is not None and abs(m) < 0.999:
            hyp += 1
            hist[p] = hist.get(p, 0) + 1
    return hyp / samples, hist


def inverse_derivative_sum(c: float, n: int, x: float = 0.3) -> float:
    """Transfer-operator sum S_n(x) = sum over preimages y of x under
    f^n (ell=2) of 1/|(f^n)'(y)|.  The paper's key estimate controls
    sums of inverse derivatives up to a first return."""
    total = 0.0
    stack = [(x, n, 1.0)]
    while stack:
        y, k, deriv = stack.pop()
        if k == 0:
            total += 1.0 / abs(deriv)
            continue
        if y - c < 0:
            continue
        r = math.sqrt(y - c)
        stack.append((r, k - 1, deriv * 2 * r))
        stack.append((-r, k - 1, deriv * -2 * r))
    return total


def c_min(ell: float) -> float:
    """Smallest c with bounded critical orbit: c=-beta where
    beta^{ell-1}=2 (critical value lands on the repelling fixed
    point beta after one more iterate)."""
    return -(2.0 ** (1.0 / (ell - 1.0)))
