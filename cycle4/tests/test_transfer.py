from math import gcd,isqrt,lcm
import random
import unittest

from jets.families import BENCHMARKS
from cycle4.core import (classify, check, reflect, powers, taylor, normalize, parse,
                         rational, dec)
from cycle4.lines import Line, collisions
from cycle4.solver import construct, parameters, progression, search, square


class Transfer(unittest.TestCase):
    def test_examples(self):
        P,line = progression(7,1)
        self.assertEqual((P.H,P.N,P.alpha,line.a,line.reciprocal().a),
                         (2002,122400,1341,1619,1887))
        self.assertEqual(parameters(11).alpha,2173)
        self.assertIsNone(square(1619,7,1))
        self.assertIsNone(construct(1887,7,1,1,"prime"))
        row = square(3889,7,1)
        self.assertEqual(list(map(int,row["word"])),
                         [0,3889,543920539,544111100,622151150,622808391,648874699,649345268])
        self.assertEqual(gcd(13,P.H),13)
        self.assertEqual(search(10889)["degree"],"140418376")
        row = square(10987,7,547)
        self.assertEqual(list(map(int,row["word"])),
                         [1,10202,29622,40609,537511,538364,1866938,1867005])
        self.assertLess((10987).bit_length(),547)
        self.assertEqual(search(3)["status"],"budget_exhausted")

    def test_joint(self):
        p = 129404911
        self.assertTrue(all(p%i for i in range(2,isqrt(p)+1)))
        a,b = progression(7,59)[1],progression(7,487)[1].reciprocal()
        m = lcm(a.T,b.T)
        self.assertEqual((p%m,m),(14357979,57523466))
        self.assertEqual((p%a.T,p%b.T),(a.a,b.a))
        for ell,method in ((59,"prime"),(487,"reciprocal")):
            row = construct(p,7,ell,1,method)
            self.assertGreater(ell,p.bit_length())
            self.assertEqual(taylor(map(int,row["word"]))[-1],int(row["target"]))

    def test_signs_and_involution(self):
        rng = random.Random(20261216)
        for args in BENCHMARKS:
            line = Line(*args)
            self.assertEqual(line.reciprocal().reciprocal().raw(0),
                             line.raw(-(line.a//line.T)))
            for x in (-1,1):
                dual = line.reciprocal(x)
                for _ in range(10):
                    k = rng.randrange(3,200)
                    p = dual.a+dual.T*k
                    raw,m = line.homogenize(x,p)
                    self.assertEqual(dual.raw(k),raw)
                    self.assertEqual(dual.tau*p*p,m)
                    S,_ = line.transfer(p,x)
                    neg,_ = line.transfer(p,x,-1)
                    self.assertEqual(powers(neg),taylor(reflect(S)))
                    self.assertEqual(taylor(S),(0,0,0,p*p))
                    h = 2*rng.randrange(-1000,1000)
                    self.assertEqual(normalize(tuple(i+h for i in raw),m,p*p)[0],S)
                    reverse = Line(line.c,tuple(-i for i in line.d),-line.a,line.T,tau=-1)
                    self.assertEqual(reverse.homogenize(-x,p),(raw,m))

    def test_unmatched(self):
        line = Line(*BENCHMARKS[0])
        self.assertFalse(line.slope_match())
        self.assertEqual(line.reciprocal().a,3635)
        S,_ = line.transfer(8737)
        self.assertEqual(S,(0,137,215459,218836,258870,268703,278899,285492))
        self.assertFalse(any(classify(8737,S).values()))
        self.assertFalse(any(classify(8737,reflect(S),-1).values()))

    def test_false_local_and_collision(self):
        P,line = progression(7,1)
        self.assertIn((121739-line.a)//line.T,collisions(line.c,line.d))
        self.assertIsNone(construct(121739,7,1,1,"prime"))
        self.assertEqual(2055%P.H,53)
        self.assertNotEqual((599983-P.N)%2055,0)
        self.assertIsNone(construct(599983,7,2055,1,"prime"))
        with self.assertRaises(ValueError):
            collisions((0,)*8,(0,)*8)
        self.assertEqual(collisions(tuple(range(8)),(4,)*8),[])

    def test_invalid(self):
        for args in ((True,7,1),(3,7,True),(3,7,1,True),(3,7,2),(4,7,1),
                     (-3,7,1),(3,15,1),(3,7,1,2),(3,7,0)):
            with self.assertRaises(ValueError):
                square(*args)
        for s in ("-0","1/0","1/-3","-1","2.1","01"," 1",True):
            with self.assertRaises(ValueError):
                rational(s)
        self.assertEqual(dec(parse("1"+"0"*4600)),"1"+"0"*4600)
        S = (0,1,3,4,5,6,8,9)
        for bad in (S[:-1],S[:-1]+(8,),(-1,)+S[1:],(False,)+S[1:],S[::-1]):
            with self.assertRaises(ValueError):
                check(bad,15)
        with self.assertRaises(ValueError):
            check(S,-15)
        with self.assertRaises(ValueError):
            check(S,15*6)
