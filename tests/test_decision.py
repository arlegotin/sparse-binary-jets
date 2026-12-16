import random
import unittest
from itertools import product as box
from jets.construct import (LOWER, mixed, obstruction, pure, quadratic_unit, small,
                            specified, upper, upper_tail)
from jets.core import jet, powers, product, residue


class Decision(unittest.TestCase):
    def test_lower(self):
        self.assertEqual(obstruction(), (2403, 0))
        self.assertEqual(len(LOWER), 22)
        self.assertEqual(powers(LOWER), (0, 27, 0, 4))
        for s, t in [([10,13,39,40,113,114,118,119], (0,2,1,0)),
                     ([5,8,24,25,44,45,49,50], (0,-2,-1,0))]:
            self.assertEqual(powers(s), t)

    def test_baselines(self):
        for n, cap in enumerate((0, 4, 12), 1):
            for target in box(range(-4, 5), repeat=n):
                s = small(target)
                self.assertEqual(powers(s, n), target)
                self.assertLessEqual(len(s), abs(target[0])+cap)
        for k in range(-25, 26):
            s = quadratic_unit(k)
            self.assertEqual(len(s), 12 if k % 2 else 20)
            self.assertEqual(powers(s), (0, 0, 1, k))
            for r in range(1, 6):
                s = pure(r, k)
                self.assertEqual(jet(s, r+1), (0,)*r+(k,))
                if k and not k % 2:
                    self.assertEqual(len(s), 2**(r+1))
        self.assertEqual((len(pure(2, 1)), len(pure(3, 1))), (12, 8))
        self.assertEqual(max(pure(2, -3)), 5)
        for a in range(1, 24, 2):
            steps = (2*a+1, 4*a+1)
            s = [k+2*i for k in product(steps) for i in range(a)]
            self.assertEqual(jet(s, 3), (0, 0, a*steps[0]*steps[1]))
            self.assertEqual((max(s), len(s)), (8*a, 4*a))

    def test_upper_box(self):
        rng = random.Random(20261216)
        targets = [t for t in box(range(-5, 6), repeat=4) if any(t[:3])]
        targets.extend(tuple(rng.randint(-10**10, 10**10) for _ in range(4))
                       for _ in range(1000))
        self.assertEqual(len(targets), 15630)
        for i, t in enumerate(targets):
            if i >= 14630:
                t = (t[0] % 19 - 9, *t[1:])
            s = upper(t)
            self.assertLessEqual(len(s), abs(t[0])+24)
            self.assertEqual((powers if i % 53 == 0 else jet)(s), t)
        for c in (-3, 0, 3):
            s = upper_tail(1, c, 0, 50)
            self.assertGreater(min(s), 50)
            self.assertEqual(powers(s), (0, 1, c, 0))

    def test_mixed_box(self):
        rng = random.Random(20261216)
        targets = [(b,c,d) for b,c,d in box(range(-20,21), repeat=3)
                   if b and (b+2*c+4*d) % 8 == 4]
        self.assertEqual(len(targets), 8406)
        for _ in range(500):
            b, c, d = (rng.randint(-10**30, 10**30) for _ in range(3))
            b += (4-b-2*c-4*d) % 8
            targets.append((b, c, d))
        for i, t in enumerate(targets):
            s = mixed(*t, cutoff=i)
            self.assertGreater(min(s), i)
            self.assertEqual(len(s), 8)
            self.assertEqual((powers if i % 83 == 0 else jet)(s), (0, *t))

    def test_specified(self):
        for t in box(range(-3,4), repeat=4):
            w = abs(t[0])+8
            w += (residue(t)-w) % 16
            for n in (w, w+16):
                if n == 8 and t[:3] == (0, 0, 0) and abs(t[3]) != 1:
                    continue
                s = specified(t, n)
                self.assertEqual(len(s), n)
                self.assertEqual(jet(s), t)
        self.assertEqual(specified((10**18, 0, 0, 0))["status"], "incomplete")
        self.assertRaises(ValueError, specified, (0, 0, 0, 0), 12)
