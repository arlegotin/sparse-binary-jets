from math import isqrt,prod
import unittest

from cycle3 import model as M, minimum as opt, verify as V
from cycle3.solver import pattern


class Minimum(unittest.TestCase):
    def test_least_units(self):
        for h in M.patterns(25,True):
            D=M.delta(h)
            r,s=opt.smallest_unit(D)
            V.unit_minimal(D,r,s)
            if s<10000:
                self.assertFalse(any(isqrt(4+D*k*k)**2==4+D*k*k for k in range(1,s)))
            # The square of the generator is valid for existence but skips classes.
            with self.assertRaisesRegex(ValueError,"smaller unit"):
                V.unit_minimal(D,r*r-2,r*s)
        with self.assertRaises(ValueError):
            opt.smallest_unit(25)

    def test_against_finite_enumeration(self):
        # If d<=60 the quartet diameters bound every Z component by 60.
        # y=-Z3/g and Z1 determines x on the raw oriented lattice.
        for h in M.patterns(8,True):
            u,v=M.basis(h)
            best={}
            for y in range(-60,61):
                for i in range(-60,61):
                    x,r=divmod(i-y*v[0],u[0])
                    if r:
                        continue
                    z=M.lin(u,v,x,y)
                    if max(map(abs,z))>60:
                        continue
                    for sig in (-1,1):
                        m=sig*(prod(h)+M.Q(h,z))
                        if abs(m)>100 or m%2!=1:
                            continue
                        w=M.reconstruct(h,z,sig,m)
                        if w and w[-1]<=60:
                            key=w[-1],w
                            best[m]=min(key,best.get(m,key))
            actual={}
            for m in range(-99,100,2):
                result,stats=opt.minimize(m,8,False,[h])
                if result and result[0][-1]<=60:
                    w=result[0]
                    actual[m]=w[-1],w
            self.assertEqual(best,actual)

    def test_certificate_and_bad_matrix(self):
        cert=V.read(V.ROOT/"results/minimum.json")
        self.assertEqual(V.verify_minimum(cert),4003972175554899473924450194063091471312)
        self.assertEqual(V.encoded(cert),V.encoded(opt.threshold_certificate()))
        cert["orbits"][0]["matrix"].reverse()
        with self.assertRaises(ValueError):
            V.verify_minimum(cert)

    def test_minima(self):
        for m,d in ((1,270),(7,114),(13,360),(37,1310),(257,156),(66049,870),(16673,1472)):
            for sign in (-1,1):
                r=pattern(m*sign,minimize=True)
                self.assertEqual(int(r["degree"]),d)
                V.both(list(map(int,r["support"])),m*sign)
                self.assertEqual(r["scope"]["objective"],"minimum_in_family")
                self.assertEqual(r["work"]["tails"],2*r["work"]["equivalent"])
