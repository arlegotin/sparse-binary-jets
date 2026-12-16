from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import gcd,lcm,prod
import unittest

from cycle4.core import classify, normalize, reflect, taylor
from cycle4.obstruction import barrier,small,split_only
from cycle4.radius import (density,mass,rows,split,raw,roots,FIRST,EPS,
                           combine,Incomplete,limiting,oriented)


class Radius(unittest.TestCase):
    def test_offsets(self):
        for cap,a,b in ((169,0,0),(FIRST-EPS,0,0),(FIRST,1,2),(FIRST+EPS,2,2)):
            d = density(cap)
            self.assertEqual(Q(*map(int,d["density"])),Q(a,432000))
            self.assertEqual(Q(*map(int,d["weak_cdf"])),Q(b,432000))
        self.assertEqual(density(FIRST)["classes"],[["690057","1203202"]])
        self.assertEqual(density(FIRST,-1)["classes"],[["690057","1203202"]])
        P = split((1,13,7,11))
        p = 3096461
        word,_ = normalize(raw(P,p,601,1,False,1),p*p,p*p)
        self.assertEqual(word,(0,37141,148636289,151195518,151763730,154291979,
                               523301909,523308070))
        self.assertEqual(reflect(word)[-1],word[-1])
        self.assertEqual(word[-1]-p*FIRST,Q(-8,85943))
        for w in (599,203,205):
            self.assertGreater(limiting(P,w,w<300),FIRST)

    def test_orientations(self):
        r = list(rows(Q(170)))
        self.assertEqual(len(r),120)
        self.assertEqual({i["ell"] for i in r if i["swap"]},{161,163,179})
        self.assertEqual(len(density(170)["classes"]),60)
        self.assertLess(len({i["a"] for i in r if not i["swap"]}),60)
        for i in r:
            line = oriented(split(i["roots"]),i["ell"],i["swap"],i["sign"],i["h"])
            k = int(i["k0"])
            p = line.a+line.T*k
            S,_ = normalize(line.raw(k),p*p*i["sign"],p*p)
            self.assertTrue(classify(p,S)["matched"])
            self.assertEqual(S[-1],p*Q(*map(int,i["slope"]))+Q(*map(int,i["offset"])))
            self.assertLessEqual(S[-1],170*p)
        with self.assertRaises(Incomplete):
            density(170,budget=2)
        with self.assertRaises(ValueError):
            split((1,1,1,1))
        self.assertEqual(list(roots(171)),[(1,13,7,11)])

    def test_crt(self):
        self.assertIsNone(combine(1,6,5,9))
        self.assertEqual(combine(1,6,7,9),(7,18))
        classes = [(1,6),(5,18),(1,8),(3,10),(5,18),(11,27),(1,54)]
        for i in range(len(classes)+1):
            m = lcm(*(b for _,b in classes[:i]))
            U = [a for a in range(m) if gcd(a,m)==1]
            count = sum(any(a%b==x for x,b in classes[:i]) for a in U)
            self.assertEqual(mass(classes[:i]),Q(count,len(U)))

    def test_exact_library_inputs(self):
        self.assertEqual(list(rows(170)),list(rows(Q(170))))
        for bad in (170.0,True,-1):
            with self.assertRaises(ValueError):
                list(rows(bad))
            with self.assertRaises(ValueError):
                density(170,budget=bad)

    def test_gap_orders(self):
        for gaps in ((1,1,-1,-1),(1,1,1,-3),(1,-1,3,-3),(1,169,-49,-121)):
            for a,b,c,d in permutations(gaps):
                self.assertEqual(sum(x**3 for x in gaps),-3*(a+b)*(a+c)*(b+c))
                self.assertEqual((a*c+a*a)*(b*c+b*b)-(a*b)**2,-prod(gaps))
        self.assertEqual(small()["ordered"],dict(only_3_possible=30,inert=8,all_one_collision=6))
        self.assertEqual(len(split_only()["projected"]),48)
        self.assertEqual(barrier()["units"],262231471352)

    def test_direct_quartets(self):
        def key(s):
            return sum(s),sum(x*x for x in s)
        E = defaultdict(list)
        for e in combinations(range(0,65,2),4):
            E[key(e)].append(e)
        values = set()
        for o in combinations(range(1,65,2),4):
            for e in E[key(o)]:
                s = tuple(sorted(e+o))
                m = taylor(s)[3]
                for p in (3,5,7,11):
                    if abs(m)!=p*p:
                        continue
                    a = classify(p,s,1 if m>0 else -1)
                    self.assertEqual(len(set(a.values())),1)
                    self.assertEqual(a,classify(p,reflect(s),-1 if m>0 else 1))
                    if a["matched"]:
                        self.assertGreaterEqual(s[-1]-s[0],p)
                        values.add(p)
        self.assertIn(3,values)
