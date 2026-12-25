import unittest
from collections import Counter
from fractions import Fraction

from sdcyclic.core import (
    all_divisors,
    ceil_sqrt,
    census,
    contains_all_ones,
    deg,
    divmodp,
    extended_bch32,
    factor_xn,
    is_doubly_even,
    is_self_dual_generator,
    min_distance,
    mul,
    neg_one_in_two_subgroup,
    recip,
    sd_count_formula,
    sd_generators,
    weight_enumerator,
    wt,
)


class TestFactorisation(unittest.TestCase):
    def test_factor_xn_reconstructs(self):
        for N in range(2, 65):
            fs, odd, a = factor_xn(N)
            prod = 1
            for f, c in fs:
                for _ in range(c):
                    prod = mul(prod, f)
            self.assertEqual(prod, (1 << N) | 1, N)
            self.assertEqual(N, (1 << a) * odd)

    def test_reciprocal_involution(self):
        for p in [0b11, 0b1011, 0b100101, 0b111101, 0b110111]:
            self.assertEqual(recip(recip(p)), p)


class TestGenerators(unittest.TestCase):
    def test_generators_are_self_dual(self):
        for N in range(2, 64, 2):
            for g in sd_generators(N):
                self.assertTrue(is_self_dual_generator(N, g), (N, g))
                self.assertEqual(deg(g), N // 2)

    def test_count_formula(self):
        for N in range(2, 128, 2):
            base, pairs, count = sd_count_formula(N)
            self.assertEqual(len(sd_generators(N)), count, N)

    def test_count_matches_divisor_census(self):
        # Independent route: enumerate every divisor, filter by definition.
        for N in range(2, 64, 2):
            brute = [g for g in all_divisors(N) if is_self_dual_generator(N, g)]
            self.assertEqual(sorted(brute), sd_generators(N), N)

    def test_unique_iff_neg_one_power_of_two(self):
        for odd in range(1, 128, 2):
            unique = len(sd_generators(2 * odd)) == 1
            self.assertEqual(unique, neg_one_in_two_subgroup(odd), odd)

    def test_trivial_code_always_present(self):
        # g = 1 + x^{N/2}: h = g, reciprocal, so self-dual with d = 2.
        for N in range(2, 64, 2):
            g = 1 | (1 << (N // 2))
            self.assertIn(g, sd_generators(N))
            self.assertEqual(min_distance(N, g), 2)

    def test_exactly_one_distance_two_code(self):
        for N in range(2, 64, 2):
            _, ds = census(N)
            self.assertEqual(ds.count(2), 1, N)

    def test_reciprocal_pairing(self):
        # g <-> recip(g) = h pairs up codes with equal distance; the only
        # fixed point is g = 1 + x^{N/2}.
        for N in range(2, 64, 2):
            gs, ds = census(N)
            d_of = dict(zip(gs, ds))
            fixed = [g for g in gs if recip(g) == g]
            self.assertEqual(fixed, [1 | (1 << (N // 2))], N)
            for g in gs:
                self.assertIn(recip(g), d_of)
                self.assertEqual(d_of[recip(g)], d_of[g])

    def test_generator_weight_two_mod_four(self):
        # Hence no self-dual cyclic code in range is doubly even:
        # g itself is a codeword of weight 2 (mod 4).
        for N in range(2, 128, 2):
            for g in sd_generators(N):
                self.assertEqual(wt(g) % 4, 2, (N, g))

    def test_never_doubly_even_and_all_ones(self):
        for N in range(2, 64, 2):
            for g in sd_generators(N):
                self.assertFalse(is_doubly_even(N, g), (N, g))
                self.assertTrue(contains_all_ones(N, g), (N, g))


class TestDistances(unittest.TestCase):
    def test_census_table_spot(self):
        expected = {
            14: [2, 4, 4],
            28: [2, 4, 4, 4, 4],
            30: [2, 6, 6],
            42: [2, 4, 4, 4, 4, 6, 6, 8, 8],
            46: [2, 8, 8],
            56: [2, 4, 4, 4, 4, 4, 4, 6, 6],
            60: [2, 4, 4, 6, 6],
            62: [2] + [6] * 6 + [8] * 8 + [10] * 12,
        }
        for N, ds in expected.items():
            self.assertEqual(sorted(census(N)[1]), ds, N)

    def test_min_distance_matches_enumeration(self):
        # MITM distance vs full Gray-code weight enumerator, N <= 42.
        for N in range(2, 44, 2):
            for g in sd_generators(N):
                enum = weight_enumerator(N, g)
                d_enum = min(w for w in enum if w > 0)
                self.assertEqual(min_distance(N, g), d_enum, (N, g))
                self.assertTrue(all(w % 2 == 0 for w in enum))
                self.assertEqual(sum(enum.values()), 1 << (N // 2))

    def test_first_lengths_beating_ceil_sqrt(self):
        beating = []
        for N in range(2, 64, 2):
            best = max(census(N)[1])
            if best > ceil_sqrt(N):
                beating.append((N, best, ceil_sqrt(N)))
        self.assertEqual(beating, [(42, 8, 7), (46, 8, 7), (62, 10, 8)])

    def test_ratios_exact(self):
        self.assertEqual(Fraction(8 * 8, 42), Fraction(32, 21))
        self.assertEqual(Fraction(8 * 8, 46), Fraction(32, 23))
        self.assertEqual(Fraction(10 * 10, 62), Fraction(50, 31))
        self.assertEqual(Fraction(12 * 12, 94), Fraction(72, 47))

    def test_all_half_degree_codes_self_dual_sometimes(self):
        # Degree constraints alone force self-duality at these lengths.
        for N in [14, 28, 46]:
            half = [g for g in all_divisors(N) if deg(g) == N // 2]
            self.assertEqual(sorted(half), sd_generators(N), N)
        # ... but not at N = 30 or 42.
        for N in [30, 42]:
            half = [g for g in all_divisors(N) if deg(g) == N // 2]
            self.assertGreater(len(half), len(sd_generators(N)), N)


class TestAblations(unittest.TestCase):
    def test_non_self_dual_half_degree_codes(self):
        # Dropping self-duality at N=42: non-self-dual cyclic [42,21]
        # codes also reach d = 8; self-duality is not what buys distance.
        for N, expected in [(30, {4: 2, 6: 2}), (42, {4: 8, 6: 10, 8: 6})]:
            sd = set(sd_generators(N))
            nonsd = [
                g for g in all_divisors(N) if deg(g) == N // 2 and g not in sd
            ]
            dist = Counter(min_distance(N, g) for g in nonsd)
            self.assertEqual(dict(dist), expected, N)

    def test_extended_bch32_self_dual_doubly_even(self):
        g, rows, enum = extended_bch32()
        self.assertEqual(deg(g), 15)
        self.assertEqual(
            enum, {0: 1, 8: 620, 12: 13888, 16: 36518, 20: 13888, 24: 620, 32: 1}
        )
        # Self-orthogonal rows + dimension 16 = length/2 => self-dual.
        for r in rows:
            for r2 in rows:
                self.assertEqual(wt(r & r2) % 2, 0)
        self.assertTrue(all(w % 4 == 0 for w in enum))
        # Contrast: the unique self-dual cyclic code of length 32 has d=2.
        self.assertEqual(census(32)[1], [2])


if __name__ == "__main__":
    unittest.main()
