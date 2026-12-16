from itertools import product, permutations
from math import gcd,isqrt,prod
import unittest

from jets.search import triples
from cycle2.certificate import factors
from cycle2.nonsquare import discriminant, local


class Nonsquare(unittest.TestCase):
    def test_exact_valuation(self):
        for h in [(1,1,1),(1,1,-1)]:
            self.assertEqual(discriminant(h),-3)
            for q in (17,41):
                self.assertEqual(local(h,q),{(j,s):j*(q-1) for j in (1,2) for s in (-1,1)})
                self.assertEqual([(x,y) for x,y in product(range(q),repeat=2)
                                  if (x*x+x*y+y*y)%q==0],[(0,0)])
        for h in [(0,1,2),(1,2,3),(True,1,1)]:
            self.assertRaises(ValueError,discriminant,h)
        for q in (7,73,25):
            self.assertRaises(ValueError,local,(1,1,1),q)

    def test_common_divisor(self):
        for h in permutations((3,1,-1)):
            self.assertEqual(gcd(discriminant(h),prod(h)),3)
            self.assertRaises(ValueError,local,h,17)
            a,b,c = h
            for x,y,z in product(range(3),repeat=3):
                if (a*x+b*y+c*z)%3==0:
                    self.assertEqual((a*b*c+a*y*z+b*x*z+c*x*y)%3,0)

    def test_radical_only(self):
        # E=(0,4,6,8), O=(9,1,3,5) give h=(3,3,3), Z=(-2,0,2).
        E,O = (0,4,6,8),(9,1,3,5)
        self.assertEqual(sum(k**3-l**3 for k,l in zip(O,E)),6*15)
        self.assertEqual(gcd(27,discriminant((3,3,3))),27)
        self.assertEqual(15%3,0)
        self.assertNotEqual(15%27,0)

    def test_actual_quartets(self):
        checked = 0
        for m,s in triples(45).best.items():
            E = [k for k in s if k%2==0]
            O = [k for k in s if k%2]
            for O in permutations(O):
                A = sum(E)//2
                X,Y = [[q[0]+y-A for y in q[1:]] for q in (E,O)]
                h = [(v-u)//2 for u,v in zip(X,Y)]
                a,b,c = h
                x,y,z = [(v+u)//2 for u,v in zip(X,Y)]
                self.assertEqual(a*x+b*y+c*z,0)
                self.assertEqual(a*b*c+a*y*z+b*x*z+c*x*y,m)
                delta = prod(v-u for u,v in zip(E,O))
                if delta>=0 and isqrt(delta)**2==delta:
                    continue
                self.assertEqual(delta,discriminant(h))
                for q in factors(gcd(prod(h),delta)):
                    self.assertEqual(m%q,0)
                for q in (3,5,7,11,13,17,19,23,29,31):
                    if (a*b*c)%q and pow(delta,(q-1)//2,q)==q-1 and (m-a*b*c)%q==0:
                        self.assertEqual((m-a*b*c)%(q*q),0)
                        checked += 1
        self.assertGreater(checked,0)
