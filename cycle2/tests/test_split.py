import unittest
from math import gcd,isqrt,lcm
from factor_probe import positions
from jets.families import split_parameters
from jets.solve import cubic
from cycle2.split import construct, exact, pattern, progression, proof, raw


class Split(unittest.TestCase):
    def test_parameters(self):
        for t,H,N,alpha in ((7,2002,122400,1341),(11,19778,12121200,2173)):
            a = pattern(t)
            self.assertEqual((a.H,a.N,a.alpha),(H,N,alpha))
        for t in range(7,2000,4):
            if gcd(t,15)==1:
                a = pattern(t)
                r,h,data = split_parameters(t)
                self.assertEqual((h,data, (r-data[-1])%h),
                                 (a.H,(a.b,a.d,a.n,a.u,a.v,a.N),a.alpha))
        for t in (3,15,17,35,7.0,True):
            self.assertRaises(ValueError,pattern,t)

    def test_joint(self):
        p = 599983
        self.assertTrue(all(p%i for i in range(2,isqrt(p)+1)))
        for j,s,L,K,D in ((1,1,53,9011,12369),(2,-1,31,-11612249119,15834885213)):
            m = p**j
            self.assertEqual(len(cubic(m)),24)
            r = construct(m,7,L,K,s)
            self.assertEqual(raw(pattern(7),L,K),positions(7,L,K))
            self.assertEqual(int(r["degree"]),D)
            self.assertEqual(int(r["translation"])%2,int(s==-1))
            self.assertEqual(progression(7,L)["collisions"],[])
            self.assertRaises(ValueError,construct,m,7,L,K,-s)
        self.assertEqual(lcm(106106,62062),3289286)
        self.assertEqual(gcd(p,3289286),1)
        self.assertNotEqual((p-42363935)%gcd(3289286,102272038),0)

    def test_invalid_factors(self):
        self.assertEqual(int(construct(5927,7,7,-16639)["degree"]),22748)
        self.assertRaises(ValueError,exact,3,2)
        self.assertRaises(ValueError,raw,pattern(7),1,1)
        self.assertRaises(ValueError,construct,599983,7,53,9012)
        self.assertRaises(ValueError,construct,599983,7,53,9011,True)
        self.assertEqual(progression(7,1)["collisions"],["60"])
        self.assertRaisesRegex(ValueError,"collision",construct,121739,7,1,-661)

    def test_proof_budget(self):
        for B in (3,19,100,251):
            m = 2**(B-1)+1
            r = proof(m)
            self.assertEqual(r["budget"],dict(t_max=B,L_max=B))
            self.assertEqual(r["stats"]["trials"],
                             sum(gcd(i,15)==1 for i in range(7,B+1,4))*((B+1)//2))
        m = 69453+106106*2**80
        for sign in (-1,1):
            self.assertEqual(proof(sign*m)["status"],"minimum_weight")
        self.assertIsNone(proof(599983)["best"])
