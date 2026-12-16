from fractions import Fraction
from math import gcd
import unittest

from cycle2.certificate import certificate, counts, direct, factors, mass, pattern


class Local(unittest.TestCase):
    def test_population(self):
        c = certificate()
        self.assertEqual(len(c["rows"]),80)
        self.assertEqual([x["t"] for x in c["checkpoints"].values()],[7,419,10711,32371])
        self.assertGreater(Fraction(*map(int,c["lower_bound"])),Fraction(99994,100000))

    def test_lifts_and_zero_output(self):
        self.assertEqual(direct(pattern(7),2002),(40,48))
        a = pattern(331)
        self.assertEqual(direct(a,7),(2,2))
        self.assertEqual(direct(a,49),(14,14))
        expected = [Fraction(1),Fraction(1)]
        for q in set(factors(a.H//2)):
            for j,n in enumerate(counts(a,q)):
                expected[j] *= Fraction(n,q-1)
        self.assertEqual(mass(a),tuple(expected))
        for t in range(7,512,4):
            if gcd(t,15)!=1:
                continue
            a = pattern(t)
            for q in factors(a.H//2):
                if q>71:
                    continue
                for mod in (q,q*q):
                    self.assertEqual(direct(a,mod),tuple(v*(mod//q) for v in counts(a,q)))
