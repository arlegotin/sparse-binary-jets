import unittest
from jets.core import jet, powers
from jets.length import c, chebyshev, greedy, linear_optimum, sharp
from jets.dp import prefixes
from jets.lift import A,B,C,fourth,gaps


class Length(unittest.TestCase):
    def test_gaps(self):
        for s in (A,B,C):
            self.assertEqual(powers(s), (0,0,0,1))
        self.assertEqual(gaps(A) & gaps(B), {17,115})
        self.assertFalse(gaps(A) & gaps(B) & gaps(C))
        for m in range(-1001,1002,2):
            self.assertEqual(powers(fourth(m),5), (0,0,0,0,m))

    def test_sharp(self):
        self.assertEqual(chebyshev(1, 2, 4), 0)
        self.assertEqual(chebyshev(2, 3, 4), 0)
        self.assertEqual(chebyshev(3, 2, 4), 0)
        for r in (1,2,3):
            values = {0, 1, 2, 3, 15, 17, 81, 729}
            for k in (1,2,3,7,10):
                for v in (2**k, c(r,k), k**(r+1)):
                    values.update((v-1,v,v+1))
            for m in values | {-x for x in values}:
                s, info = sharp(r,m)
                for t in (s, greedy(r,m)):
                    self.assertEqual(jet(t,r+1), (0,)*r+(m,))
                self.assertEqual(sum(p["length"] for p in info["repairs"])+int(info["initial_degree"]),
                                 max(s, default=-1))

    def test_linear_optimum(self):
        first = {}
        for d, states in enumerate(prefixes(2, 32, False), -1):
            for a,b in states:
                if not a:
                    first.setdefault(b,d)
        for m,d in first.items():
            self.assertEqual(max(linear_optimum(m), default=-1), d)
        for m in (-10**6, 10**6+1):
            self.assertEqual(jet(linear_optimum(m),2), (0,m))


class Transfer(unittest.TestCase):
    def test_sparse_recursions(self):
        from jets.lift import audits, odd
        records = audits()
        self.assertEqual([x["digits"] for x in records["original"]], [8,14,28,55,109,217,434])
        self.assertEqual([x["digits"] for x in records["double_step"]], [8,22,64,190])
        for r in range(4,10):
            for m in (-123,1,2**70+1):
                s = odd(r,m)
                self.assertEqual(len(s), 2**r)
                self.assertEqual(jet(s,r+1), (0,)*r+(m,))


class Unrestricted(unittest.TestCase):
    def test_equal_costs_and_unit_boundary(self):
        from jets.short import oracle
        best,_ = oracle()
        self.assertEqual(len(best),3043)
        self.assertTrue(all(i in best for i in range(-1068,1069)))
        for sign in (-1,1):
            self.assertEqual(best[sign][:2],(30,24))
            self.assertEqual(best[2*sign][:2],(28,16))
            self.assertNotIn(1069*sign,best)
        for m,(d,w,s) in best.items():
            self.assertEqual((max(s,default=-1),len(s)),(d,w))
            self.assertEqual(powers(s), (0,0,0,m))
