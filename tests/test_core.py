import math
import unittest
from fractions import Fraction

from entmono_lab.core import (attracting_cycle, beta_fixed, c_min, char_poly,
                              crit_orbit_fraction, entropy_estimate,
                              entropy_markov, inverse_derivative_sum,
                              kneading_fraction, largest_real_root,
                              markov_matrix, superstable_bisect,
                              transversality, word_count)
from entmono_lab.extra import (centre, centre_table, ell_table,
                               monotonicity_grid, monotonicity_violations)


class ExactLayer(unittest.TestCase):
    def test_crit_orbit_chebyshev(self):
        self.assertEqual(crit_orbit_fraction(Fraction(-2), 3),
                         [Fraction(-2), Fraction(2), Fraction(2)])

    def test_crit_orbit_period2(self):
        self.assertEqual(crit_orbit_fraction(Fraction(-1), 4),
                         [Fraction(-1), Fraction(0)] * 2)

    def test_kneading_known(self):
        self.assertEqual(kneading_fraction(Fraction(-2), 5), "LRRRR")
        self.assertEqual(kneading_fraction(Fraction(-1), 4), "LCLC")
        self.assertEqual(kneading_fraction(Fraction(0), 3), "CCC")

    def test_kneading_escape(self):
        self.assertTrue(kneading_fraction(Fraction(1, 2), 6).endswith("E"))

    def test_superstable_bracket_width(self):
        lo, hi = superstable_bisect(3, Fraction(-176, 100),
                                    Fraction(-175, 100), iters=40)
        self.assertLess(hi - lo, Fraction(1, 10 ** 12))
        self.assertLess(float(lo), -1.7548776662)
        self.assertGreater(float(hi), -1.7548776663)

    def test_superstable_no_sign_change(self):
        with self.assertRaises(ValueError):
            superstable_bisect(3, Fraction(-1, 2), Fraction(-1, 4))

    def test_centres_known_values(self):
        self.assertAlmostEqual(centre(3), -1.754877666246693, places=12)
        self.assertAlmostEqual(centre(4), -1.3107026413368328, places=12)

    def test_transversality_nonzero_alternating(self):
        signs = [transversality(centre(p), p) for p in range(1, 7)]
        self.assertTrue(all(abs(s) > 0.5 for s in signs))
        self.assertEqual([s > 0 for s in signs],
                         [True, False, False, True, False, True])


class MarkovLayer(unittest.TestCase):
    def test_char_poly_known(self):
        # [[1,1],[1,1]] -> lambda^2 - 2 lambda
        self.assertEqual(char_poly([[1, 1], [1, 1]]),
                         [Fraction(1), Fraction(-2), Fraction(0)])

    def test_largest_root_golden(self):
        # lambda^2 - lambda - 1
        r = largest_real_root([Fraction(1), Fraction(-1), Fraction(-1)])
        self.assertAlmostEqual(r, (1 + math.sqrt(5)) / 2, places=10)

    def test_entropy_chebyshev(self):
        h, M = entropy_markov(-2.0, 3)  # orbit 0,-2,2 partition
        self.assertAlmostEqual(h, math.log(2), places=9)

    def test_entropy_period3_golden(self):
        h, _ = entropy_markov(centre(3), 3)
        self.assertAlmostEqual(h, math.log((1 + math.sqrt(5)) / 2), places=9)

    def test_entropy_zero_centres(self):
        for p in (1, 2, 4):
            h, _ = entropy_markov(centre(p), p)
            self.assertEqual(h, 0.0)

    def test_entropy_positive_centres(self):
        h5, _ = entropy_markov(centre(5), 5)
        h6, _ = entropy_markov(centre(6), 6)
        self.assertAlmostEqual(h5, 0.4140127, places=6)
        self.assertAlmostEqual(h6, 0.2406059, places=6)

    def test_markov_matrix_binary(self):
        M = markov_matrix(centre(5), 5)
        self.assertTrue(all(v in (0, 1) for row in M for v in row))
        self.assertTrue(all(sum(row) >= 1 for row in M))


class FloatLayer(unittest.TestCase):
    def test_word_count_chebyshev_doubles(self):
        self.assertEqual([word_count(-2.0, n) for n in range(2, 9)],
                         [4, 8, 16, 32, 64, 128, 256])

    def test_word_count_period2_linear(self):
        self.assertEqual([word_count(-1.0, n) for n in range(2, 10)],
                         [4, 6, 8, 10, 12, 14, 16, 18])

    def test_word_count_fixed_point_constant(self):
        self.assertEqual([word_count(0.0, n) for n in range(2, 8)],
                         [2] * 6)

    def test_entropy_estimate_chebyshev(self):
        self.assertAlmostEqual(entropy_estimate(-2.0, 10), math.log(2),
                               places=12)

    def test_entropy_estimate_period3_near_markov(self):
        self.assertAlmostEqual(entropy_estimate(centre(3), 12),
                               math.log((1 + math.sqrt(5)) / 2), delta=0.01)

    def test_monotonicity_grid_no_violations(self):
        rows = monotonicity_grid()
        self.assertEqual(monotonicity_violations(rows), [])
        self.assertAlmostEqual(rows[0][1], math.log(2), places=9)
        self.assertEqual(rows[-1][1], 0.0)

    def test_attracting_cycles(self):
        self.assertEqual(attracting_cycle(0.0)[0], 1)
        p, m = attracting_cycle(-1.0)
        self.assertEqual(p, 2)
        self.assertAlmostEqual(m, 0.0, places=9)
        self.assertEqual(attracting_cycle(centre(3))[0], 3)
        self.assertEqual(attracting_cycle(1.0), (None, None))

    def test_multiplier_inside_window(self):
        p, m = attracting_cycle(-1.76)
        self.assertEqual(p, 3)
        self.assertLess(abs(m), 1.0)

    def test_inverse_sum_chebyshev_converges(self):
        s = [inverse_derivative_sum(-2.0, n) for n in range(1, 9)]
        self.assertTrue(all(a > b for a, b in zip(s, s[1:])))
        self.assertAlmostEqual(s[-1], 0.6439065, places=6)

    def test_inverse_sum_superstable_decays(self):
        s = [inverse_derivative_sum(-1.0, n) for n in range(1, 7)]
        self.assertTrue(all(a > b for a, b in zip(s, s[1:])))
        self.assertLess(s[-1], 0.01)

    def test_c_min_values(self):
        self.assertEqual(c_min(2.0), -2.0)
        self.assertAlmostEqual(c_min(4.0), -(2 ** (1 / 3)), places=12)
        self.assertEqual(c_min(1.5), -4.0)

    def test_beta_fixed(self):
        self.assertAlmostEqual(beta_fixed(-2.0), 2.0, places=9)
        self.assertAlmostEqual(beta_fixed(0.24), 0.6, places=9)
        with self.assertRaises(ValueError):
            beta_fixed(0.5)

    def test_ell_table_full_entropy_at_cmin(self):
        for row in ell_table():
            self.assertAlmostEqual(row["h_at_cmin"], math.log(2), places=9)
            self.assertEqual(row["violations"], 0)

    def test_centre_table_word_ratio_tracks_markov(self):
        for row in centre_table():
            if row["entropy"] > 0.3:
                self.assertAlmostEqual(row["word_ratio_h"], row["entropy"],
                                       delta=0.01)


if __name__ == "__main__":
    unittest.main()
