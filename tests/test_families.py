from math import gcd
import unittest
from jets.core import powers
from jets.families import (affine, affine_bad, benchmark, BENCHMARKS, collisions, FOUND,
                           instance, lookup, split, split_lines, squares)


class Families(unittest.TestCase):
    def test_interpolation(self):
        for i,(base,slope,m,d) in enumerate(BENCHMARKS):
            self.assertEqual(collisions(list(zip(base,slope))), set() if not i else {0})
            for k in range(-2,5):
                self.assertEqual(powers(benchmark(i,k)), (0,0,0,m+d*k))
        for t in (7,11,23,31,43,7+4*3*5*7*11*17*47):
            base,slope,m,d = split_lines(t)
            self.assertEqual(gcd(m,d), 1)
            bad = collisions(list(zip(base,slope)))
            self.assertEqual(bad, {60} if t==7 else set())
            for k in range(-2,4):
                self.assertEqual(powers(split(t,k)), (0,0,0,m+d*k))

    def test_search_families(self):
        rows = list(affine())
        self.assertIn(FOUND, rows)
        self.assertEqual((len(rows),sum(not affine_bad(row) for row in rows)),(30,11))
        for row in rows:
            m,d,_,_ = row
            for k in set(range(7))-affine_bad(row):
                self.assertEqual(powers(instance(row,k)), (0,0,0,m+d*k))
        self.assertEqual(list(squares()), [])
        self.assertFalse(affine_bad(FOUND))
        self.assertEqual(3103**2 % 10342, 207)
        for m in (34129**2,20477,-20477,4003,121739,19325-88):
            self.assertEqual(powers(lookup(m)), (0,0,0,m))

    def test_midpoint_form(self):
        from jets.search import triples
        # Recover independently ordered triples from actual quartets.
        for m,s in triples(45).best.items():
            quartets = [[k for k in s if k%2==parity] for parity in (0,1)]
            center = sum(quartets[0])//2
            x,y = [[q[0]+k-center for k in q[1:]] for q in quartets]
            h = [(v-u)//2 for u,v in zip(x,y)]
            z = [(u+v)//2 for u,v in zip(x,y)]
            self.assertEqual(sum(a*b for a,b in zip(h,z)),0)
            i = next(i for i,v in enumerate(h) if v)
            h[2],h[i] = h[i],h[2]
            z[2],z[i] = z[i],z[2]
            a,b,c = h
            u,v,w = z
            self.assertEqual(divmod(-a*u-b*v,c),(w,0))
            self.assertEqual(c*(m-a*b*c), -a*b*(u*u+v*v)+(c*c-a*a-b*b)*u*v)
