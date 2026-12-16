from fractions import Fraction
from itertools import product
from math import gcd,lcm,prod
import unittest

from cycle2.certificate import factors, prime
from cycle2.degree import degree_search


class Degree(unittest.TestCase):
    def test_budget(self):
        for m in (599983,-599983,599983**2):
            r = degree_search(m)
            self.assertEqual(r["budget"],dict(t_max=abs(m).bit_length(),L_max=774))
            if abs(m)==599983:
                self.assertEqual(r["best"]["m"],str(m))
        self.assertRaises(ValueError,degree_search,0)

    def test_weights_in_progressions(self):
        for z,M in [(5,2),(6,3),(7,6),(8,5),(12,30),(19,2002)]:
            D = {d:list(factors(d)) for d in range(1,z+1)
                 if gcd(d,M)==1 and prod(factors(d))==d}
            mu = {d:(-1)**len(s) for d,s in D.items()}
            phi = {d:prod(q-1 for q in s) for d,s in D.items()}
            G = sum(Fraction(1,n) for n in phi.values())
            self.assertGreaterEqual(G,sum(Fraction(1,n) for n in range(1,z+1) if gcd(n,M)==1))
            lam = {e:e*sum(Fraction(mu[d//e]*mu[d],phi[d])/G for d in D if d%e==0) for e in D}
            self.assertEqual(lam[1],1)
            self.assertEqual(sum(lam[d]*lam[e]/lcm(d,e) for d,e in product(D,repeat=2)),1/G)
            for n in range(1,151):
                C = {d:prod(q*int(n%q==0)-1 for q in s) for d,s in D.items()}
                A = sum(Fraction(mu[d]*C[d],phi[d])/G for d in D)
                self.assertEqual(A,sum(lam[e] for e in D if n%e==0))
                if n>z and prime(n):
                    self.assertEqual(A*A,1)
            # Sample complete periods in progressions M and M*q*q'.
            for d,e in product(D,repeat=2):
                period = lcm(d,e)
                step = M*23*29
                def term(r,n):
                    return prod(q*int(n%q==0)-1 for q in D[r])
                total = sum(term(d,n)*term(e,n) for n in range(13,13+period*step,step))
                self.assertEqual(total,period*phi[d]*int(d==e))

    def test_two_normalizations(self):
        # Complete period on one reduced class. Two templates with distinct N mod q.
        M,z = 6,5
        qs = (7,11)
        period = M*z*prod(qs)
        for j in (1,2):
            roots = {q:{n for n in range(q) if pow(n,j,q) in (1,2)} for q in qs}
            for units in (True,False):
                freq = [Fraction(len(roots[q]),q-int(units)) for q in qs]
                center = sum(freq)
                variance = center-sum(x*x for x in freq)
                total = weight = 0
                for n in range(1,period,M):
                    if units and gcd(n,prod(qs))!=1:
                        continue
                    # At M=6, z=5, the only nontrivial d is 5.
                    w = 1 if units else int(n%5!=0)
                    hits = sum(n%q in roots[q] for q in qs)
                    total += w*(hits-center)**2
                    weight += w
                self.assertEqual(total,weight*variance)
