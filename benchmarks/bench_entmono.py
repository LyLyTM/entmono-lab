"""15 benchmark tables for entmono-lab. Run: python3 benchmarks/bench_entmono.py"""
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from entmono_lab.core import (attracting_cycle, entropy_estimate,
                              entropy_markov, hyperbolic_fraction,
                              inverse_derivative_sum, kneading_fraction,
                              word_count)
from entmono_lab.extra import (centre, centre_table, ell_table,
                               hyperbolic_table, inverse_sum_table,
                               monotonicity_grid, monotonicity_violations,
                               window_scan)


def table(title, rows):
    print(f"\n== {title} ==")
    for r in rows:
        print("  " + r)


def main():
    rows = monotonicity_grid()
    table("1. Entropy estimate h(c), ell=2, step 0.025 (n=12 words)",
          [f"c={c:+.3f} h={h:.4f}" for c, h in rows[::4]])
    table("2. Monotonicity violations (tol 0.02)",
          [f"violations={monotonicity_violations(rows)}",
           f"h(-2)={rows[0][1]:.6f} log2={math.log(2):.6f} h(last)={rows[-1][1]}"])
    table("3. Superstable centres: Markov entropy vs word ratio",
          [f"p={r['period']} c={r['c']:.12f} h_markov={r['entropy']:.6f} "
           f"h_word={r['word_ratio_h']:.6f} |M|={r['matrix_size']}"
           for r in centre_table()])
    table("4. Transversality d/dc f^p(0) at centres",
          [f"p={r['period']} dc={r['transversality']:+.4f}"
           for r in centre_table()])
    table("5. Kneading sequences (exact Fraction)",
          [f"c={c} {kneading_fraction(Fraction(c), 10)}"
           for c in (-2, -1, 0)] +
          [f"c=-7/4 {kneading_fraction(Fraction(-7, 4), 8)}",
           f"c=-3/2 {kneading_fraction(Fraction(-3, 2), 8)}"])
    table("6. Word counts w_n: Chebyshev / period-2 / fixed / Feigenbaum",
          [f"c={c} {[word_count(c, n) for n in range(2, 13)]}"
           for c in (-2.0, -1.0, 0.0, -1.40115518909205)])
    table("7. Entropy estimate convergence in n (period-3 centre)",
          [f"n={n} h={entropy_estimate(centre(3), n):.6f} "
           f"(log phi={math.log((1+math.sqrt(5))/2):.6f})"
           for n in range(6, 15)])
    table("8. Entropy plateau across period-3 window",
          [f"c={c:.4f} h_est={entropy_estimate(c, 12):.4f} "
           f"attracting={attracting_cycle(c)[0]}"
           for c in (-1.79, -1.77, -1.76, -1.7548776662, -1.751, -1.74)])
    table("9. Window scans (attracting period intervals)",
          [f"period3 in [-1.80,-1.74]: {window_scan(3, -1.80, -1.74)}",
           f"period6 in [-1.80,-1.70]: {window_scan(6, -1.80, -1.70)}"])
    table("10. Hyperbolic fraction by interval (1000 grid points)",
          [f"[{lo},{hi}] frac={frac:.3f} periods={sorted(hist.items())[:6]}"
           for lo, hi, frac, hist in hyperbolic_table()])
    table("11. Hyperbolic fraction vs resolution, full range",
          [f"samples={s} frac={hyperbolic_fraction(-2.0, 0.25, s)[0]:.4f}"
           for s in (250, 500, 1000, 2000)])
    table("12. Inverse-derivative sums S_n(0.3), n=1..8",
          [f"c={c:.4f} {[round(v, 4) for v in vals]}"
           for c, vals in inverse_sum_table().items()])
    table("13. General ell: c_min, h(c_min), h(c_min/2), violations",
          [f"ell={r['ell']} c_min={r['c_min']:.4f} h_min={r['h_at_cmin']:.4f} "
           f"h_mid={r['h_mid']:.4f} viol={r['violations']}"
           for r in ell_table()])
    table("14. Multiplier across period-3 window",
          [f"c={c:.4f} period/mult={attracting_cycle(c)}"
           for c in (-1.785, -1.77, -1.76, -1.7548776662, -1.751)])
    table("15. Markov entropy of centres vs log2 scale",
          [f"p={p} h={entropy_markov(centre(p), p)[0]:.6f} "
           f"h/log2={entropy_markov(centre(p), p)[0]/math.log(2):.4f}"
           for p in range(1, 7)])


if __name__ == "__main__":
    main()
