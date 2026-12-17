from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, prod
import unittest

from cycle5.algebra import (
    add,
    cof,
    coeff,
    conic,
    dot,
    evaluate,
    lattice,
    minors,
    pencil,
    scale,
    unit,
)
from cycle5.cost import kernel_search, solve
from cycle5.directions import canonical, parity, slopes
from cycle5.local import chart, classify, join
from cycle5.words import Line, check, collisions, lift, normal, price, valid

V = (7, 30, 36, 9, 20, 42)
U = (-37, -767, -761, -47, -473, -971)


class Coordinates(unittest.TestCase):
    def test_parity_all_residues(self):
        buckets = defaultdict(set)
        for a in product(range(4), repeat=3):
            for x in product((1, 3), repeat=3):
                key = tuple(n % 4 for n in (dot(a, a), prod(a), dot(a, x), dot(cof(a), x)))
                buckets[key].add(prod(x) % 4)
        counts = {key[0] for key, signs in buckets.items() if len(signs) == 2}
        self.assertEqual(counts - {0}, {1})

    def test_signed_canonical(self):
        for v in (V, (0, 4, 33, 0, 12, 31)):
            for f in product((-1, 1), repeat=6):
                a = tuple(2 * i * j for i, j in zip(v, f))[::-1]
                if prod(a[:3]) != prod(a[3:]):
                    continue
                W, tr = canonical(a)
                self.assertEqual(W, v)
                self.assertEqual(
                    tuple(
                        a[i] * j * tr["reverse"] // tr["scale"]
                        for i, j in zip(tr["order"], tr["flips"])
                    ),
                    v,
                )
                self.assertEqual(prod(tr["flips"][:3]), 1)
        for a in (V[:3] * 2, (1, 2, 3, 1, 3, 2), (1, 2, 3, 1, 2, 4), (True,) + V[1:], (0,) * 6):
            with self.assertRaises(ValueError):
                canonical(a)

    def test_collision_and_sign(self):
        line = Line(U, V)
        self.assertEqual(line.target(), (5059, 27826))
        self.assertEqual(collisions(*line.arrays()), (14,))
        self.assertEqual(line.specialize(5059)["base"], "5059")
        with self.assertRaises(ValueError):
            line.specialize(394623)
        self.assertEqual(Line(U, scale(-1, V)).record()["bad_k"], ["-14"])
        for sign in (-1, 1):
            p = sign * 18547 % 27826
            for target in (-1, 1):
                word = line.specialize(p, sign, True, target)
                w = list(map(int, word["word"]))
                check(w, target * p * p)
                self.assertEqual(w[0], int(target != sign))
            with self.assertRaises(ValueError):
                line.specialize(p, sign)
        with self.assertRaises(ValueError):
            collisions((0,) * 8, (2,) * 8)
        with self.assertRaises(ValueError):
            line.specialize(5059, True)
        with self.assertRaises(ValueError):
            check([0] * 8, 5059)

    def test_translation(self):
        original = Line(U, V)
        for j in (-100, 0, 73):
            u = add(U, V, 2 * j)
            for s in (-1, 1):
                self.assertEqual(normal(scale(s, V), u)[0], original)
                self.assertEqual(price(V, u), price(V, U))
        self.assertEqual(valid(V, V), "parity")
        self.assertEqual(valid(V, scale(3, U)), "nonprimitive")

    def test_zero_and_repeated(self):
        self.assertEqual(classify((0, 0, 5, 0, 3, 4))["status"], "two_zeros")
        self.assertEqual(classify((0, 5, 5, 0, 1, 7))["status"], "parity")
        row = classify((0, 11, 42, 0, 21, 38))
        self.assertEqual(row["counts"]["line"], 2)
        self.assertEqual(row["lines"][0]["line"]["T"], "5102")
        repeated = [v for v in slopes(120) if len(set(v)) < 6]
        self.assertTrue(repeated)
        for v in repeated:
            self.assertIn(classify(v)["status"], ("excluded", "infinite"))

    def test_seed_content_and_infinity(self):
        _, _, D, d = conic(V)
        self.assertEqual(d, 43680)
        W = evaluate(D, -42, 13)
        self.assertEqual(gcd(*W), 520)
        self.assertEqual(unit(W), add(U, V, -1820))
        self.assertTrue(all(i % 13 == 0 for i in W))
        self.assertEqual(chart(V, D, d, 13)["pass_counts"], [0, 13])
        self.assertEqual(classify(V, 10)["status"], "incomplete")
        u, L = lattice(V)
        self.assertEqual(minors(tuple(zip(*L))), 1)
        self.assertTrue(pencil(V, L))
        self.assertEqual(pencil(V, (add(L[1], L[0], 7), L[2], L[0])), pencil(V, L))

    def test_first_height(self):
        rows = slopes(42)
        self.assertEqual([len(slopes(41)), len(rows)], [12, 14])
        self.assertEqual([v for v in rows if classify(v)["status"] == "infinite"], [V])
        self.assertTrue(all(parity(v) for v in slopes(120, one_odd=True)))
        self.assertEqual(join(1, 6, 5, 8), (13, 24))
        with self.assertRaises(ValueError):
            join(0, 6, 5, 8)

    def test_quadratic_all_cases(self):
        for a, b, c in product(range(-4, 5), repeat=3):
            self.assertEqual(
                sorted(solve(a, b, c, 8)), [i for i in range(-8, 9) if a * i * i + b * i + c == 0]
            )

    def test_best_cap(self):
        v = (3, 62, 72, 8, 18, 93)
        r = Fraction(17935321, 102035)
        self.assertFalse(kernel_search(v, r - Fraction(1, r.denominator))["answers"])
        self.assertEqual(kernel_search(v, r)["answers"][0]["line"]["m"], "52759")
