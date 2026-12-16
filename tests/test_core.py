from itertools import combinations
import unittest

from jets.core import Laurent, decimal, horner, jet, powers, product, residue, shift_jet
from jets.dp import frontier, prefixes


class GroundTruth(unittest.TestCase):
    def test_strict(self):
        for bad in ([True], [0.0], [-1], [1, 1]):
            for f in (jet, powers, horner):
                self.assertRaises(ValueError, f, bad)
        for bad in (0, True, 1.5, -1):
            self.assertRaises(ValueError, jet, [], bad)
        for bad in ('01', '-0', '1\n', '+3', '１', ' 0', True, 0):
            self.assertRaises(ValueError, decimal, bad)
        self.assertEqual(powers([], 1), (0,))
        self.assertEqual(jet([0, 1], 1), (0,))
        self.assertRaises(ValueError, product, [1, 1])
        self.assertRaises(ValueError, product, [1, 3, 5, 7])

    def test_odd_shift_factorial_and_inverse(self):
        s = product((1, 3))
        self.assertEqual(jet(s), (0, 0, 3, -3))
        self.assertEqual(shift_jet(jet(s), 1), (0, 0, -3, 6))
        self.assertEqual(shift_jet((0, 0, -3, 6), -1), jet(s))
        big = 2**80 + 17
        self.assertEqual(powers([big, 3], 8), jet([big, 3], 8))
        t = Laurent((-big, -1, 0))
        self.assertEqual(shift_jet(t.series(7), big+1), powers(t.public(), 7))

    def test_all_prefixes_through_14(self):
        counts, light = {}, {}
        for k, (exact, least) in enumerate(zip(prefixes(4, 14), prefixes(4, 14, False)), -1):
            for h in range(max(k, 0)+1):
                for rest in combinations(range(k), h):
                    s = rest + (k,) if k >= 0 else ()
                    z = horner(s)
                    self.assertEqual(jet(s), z)
                    self.assertEqual(powers(s), z)
                    self.assertEqual(residue(z), len(s) % 16)
                    counts[z, len(s)] = s
                    light[z] = min(light.get(z, 16), len(s))
            self.assertEqual(counts.keys(), exact.keys())
            self.assertEqual(light, {z: len(s) for z, s in least.items()})
        self.assertEqual(list(frontier((0, 0, -3), 6)), [(1, 2, 4, 5)])
        self.assertEqual(list(frontier((0, 0), 5)), [()])
