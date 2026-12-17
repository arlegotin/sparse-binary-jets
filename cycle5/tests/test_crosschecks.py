from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd
from random import Random
import unittest

from cycle5 import verify as ref
from cycle5.algebra import add, cof, coeff, conic, determinant, dot, evaluate, scale, unit
from cycle5.directions import slopes
from cycle5.evidence import SEED, V
from cycle5.local import classify
from cycle5.words import lift, valid


class Crosschecks(unittest.TestCase):
    def test_bad_two(self):
        v = (1, 10, 12, 2, 4, 15)
        D = conic(v)[2]
        U = lift(v, unit(evaluate(D, 4, 1)))
        self.assertTrue(all(i % 2 for i in U))
        self.assertEqual(coeff(v, U), (-10080, 1680))
        self.assertFalse(ref.allowed(v, U, 2))

    def test_reflection_and_seed(self):
        for v in slopes(42):
            row = classify(v)
            ref.verify_positive(v, row)
            self.assertEqual(ref.reflection_decision(v) is None, v == V)

    def test_content_lattices(self):
        rng = Random(502)
        for q, h in ((2, 4), (3, 3), (5, 2)):
            m = q**h
            models = [
                [(m, 0, 0)],
                [(1, 0, 0)],
                [(0, 1, 1)],
                [(0, 1, 0)],
                [(0, 0, 1)],
                [(1, -2, 1), (q, -q, 0)],
            ]
            for _ in range(20):
                models.append(
                    [tuple(rng.randint(-9, 9) for _ in range(3)) for _ in range(rng.randint(1, 3))]
                )
            for D in models:
                rules = ref.projective_cover(D, q, h)
                self.assertLessEqual(len(rules), 2 ** len(D))
                for rule in rules:
                    x, y = ref.congruence_basis([rule])
                    for u, v, w in zip(
                        ref.value(D, *x), ref.value(D, *y), ref.value(D, *add(x, y))
                    ):
                        self.assertEqual((u % m, v % m, (w - u - v) % m), (0, 0, 0))
                for r, s in product(range(m), repeat=2):
                    if r % q or s % q:
                        expected = all(t % m == 0 for t in ref.value(D, r, s))
                        self.assertEqual(
                            any((a * r + b * s) % n == 0 for a, b, n in rules), expected
                        )

    def test_combined_cover(self):
        D = conic(V)[2]
        layers = [(g, L) for g, L in ref.content_strata(D, 43680) if g == 520]
        pairs = {u for g, L in layers for u in ref.box_pairs(L, 50, 50)}
        self.assertTrue({(42, -13), (-42, 13)} & pairs)
        for r, s in pairs:
            self.assertTrue(all(i % 520 == 0 for i in evaluate(D, r, s)))
        self.assertEqual(ref.projective_cover(((0, 0, 0),), 2, 3), [(1, 0, 1)])

    def test_direct_odd_intercepts(self):
        # A small Cartesian search plus a grid including the least-cost line.
        directions = slopes(42) + [(3, 62, 72, 8, 18, 93)]
        found = set()
        for v in directions:
            a, b = v[:3], v[3:]
            values = list(range(-7, 8, 2))
            if v == directions[-1]:
                values.extend([-37, -157, -109, -119, 37, 157, 109, 119])

            def signature(c, x):
                return dot(c, x), dot(cof(c), x), dot(x, x)

            table = defaultdict(list)
            for x in product(values, repeat=3):
                table[signature(a, x)].append(x)
            u, _, D, _ = conic(v)
            for y in product(values, repeat=3):
                for x in table.get(signature(b, y), ()):
                    U = x + y
                    if valid(v, U) != "line":
                        continue
                    w = add(U, v, -dot(U, u))
                    # Recover the projective parameter by Cramer's rule.
                    indices = next(
                        k for k in combinations(range(6), 3) if determinant(*(D[i] for i in k))
                    )

                    def minor(j):
                        return determinant(
                            *(tuple(w[i] if z == j else D[i][z] for z in range(3)) for i in indices)
                        )

                    r, s = unit((minor(0), minor(1))) if minor(0) else (0, 1)
                    self.assertIn(unit(evaluate(D, r, s)), (w, scale(-1, w)))
                    self.assertEqual(classify(v)["status"], "infinite")
                    found.add(v)
        self.assertIn(directions[-1], found)

    def test_direction_enumerators(self):
        self.assertEqual(sorted(slopes(42)), sorted(ref.pairs120(42)))
        self.assertEqual(slopes(120, one_odd=True), ref.cost_pairs(120))
        # Non-square slab boundaries used to duplicate some triples.
        self.assertEqual(slopes(205, one_odd=True), ref.cost_pairs(205))

    def test_shift_and_collision(self):
        self.assertEqual(SEED.record()["reciprocal"][0]["exceptions"], [])
        self.assertEqual(SEED.record()["bad_targets"], ["394623"])
        line = ref.describe(V, SEED.U)
        self.assertEqual(SEED.record(), line)
        for sign, n in ((1, 213329), (-1, 621451)):
            got = SEED.specialize(n, sign, True)
            offset = Q(*map(int, line["reciprocal"][int(sign < 0)]["offset"]))
            self.assertEqual(int(got["degree"]), n * Q(*map(int, line["R"])) + offset)
            self.assertEqual(got, ref.specialization(line, n, sign, True))

    def test_powers_and_exponents(self):
        p = 530591227
        self.assertLess(2515448**4, p**3)
        self.assertLess(17337707922, 33 * p)
        d = Q(3, 11)
        self.assertEqual(-Q(1, 2) + Q(11, 6) * d, 0)
        self.assertEqual(-1 + Q(17, 6) * d, -Q(5, 22))
        rho = Q(3, 100)
        self.assertLess(-2 + rho, -1 - 15 * rho)
        self.assertLess(-1 + 4 * rho, -6 * rho)
