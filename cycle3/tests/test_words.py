import itertools
import json
from math import gcd,isqrt,prod
import subprocess
import sys
import unittest
from unittest.mock import patch

from cycle2.split import construct
from cycle3 import model as M, verify as V
from cycle3.solver import pattern,witness
from jets.core import powers


class Words(unittest.TestCase):
    def test_examples(self):
        for m,s in (
            (257,[0,7,25,44,54,67,155,156]),
            (66049,[0,39,131,192,600,641,851,870]),
            (16673,[0,1,2779,2792,3462,3479,4555,4560]),
            (16673**2,[1,2,17570,17575,34201,34212,41198,41205]),
            (468253**2,[0,1,96030,96041,202931,202950,399922,399929]),
            (8922107**2,[0,161,507443,507526,605327,605484,1736124,1736203]),
            (35,[0,1,5,6,7,8,12,13])):
            V.both(s,m)
            for sign,t in ((1,s),(-1,M.reflect(s))):
                self.assertEqual(M.validate(t,m*sign),tuple(t))
                self.assertEqual(powers(t),(0,0,0,m*sign))
        V.check([0,1,96030,96041,202931,202950,399922,399929],468253**2,(4,6,9,-1))

    def test_sign_factorial_and_word_shape(self):
        s=[0,7,25,44,54,67,155,156]
        for m in (-257,259,257*6,True):
            with self.assertRaises(ValueError):
                V.check(s,m)
        for t in (s[1:],s+s[:1],[False]+s[1:],[-1]+s[1:],[7,0]+s[2:],[7]+s[1:],s[:-1]+[157]):
            for f in (V.check,M.validate):
                with self.assertRaises(ValueError):
                    f(t,257)
        with patch.object(V,"comb",lambda x,j:__import__("math").comb(x,j)*(6 if j==3 else 1)):
            with self.assertRaises(ValueError):
                V.both(s,257)

    def test_degree_and_reflection(self):
        self.assertEqual(M.cap(-37),1310)
        s=[0,3,709,764,812,871,1303,1310]
        self.assertEqual(V.both(s,37),(1310,1310))
        self.assertEqual(V.both([0,7,439,498,546,601,1307,1310],-37),(1310,1310))
        with self.assertRaises(ValueError):
            V.both([x+2 for x in s],37)
        odd=[1,2,90,103,113,132,150,157]
        self.assertEqual(V.both(odd,257),(157,157))
        self.assertEqual(V.both([0,1,3,4,5,6,8,9],15),(9,10))
        with self.assertRaises(ValueError):
            V.check([157-x for x in reversed(odd)],-257)
        huge=[x+(1<<72) for x in s]
        V.both(huge,37,False)
        self.assertFalse(M.sharp(huge,37))
        for m in (1,35,37,39,2**128+1):
            d=M.cap(m)
            self.assertLessEqual(37*d**3,1310**3*m)
            self.assertGreater(37*(d+1)**3,1310**3*m)

    def test_all_pairings_and_common_factor(self):
        E=(0,4,6,8)
        def triple(group):
            return tuple(group[0]+x-sum(group)//2 for x in group[1:])
        x=triple(E)
        labels=set()
        for O in itertools.permutations((9,1,3,5)):
            y=triple(O)
            h=tuple((b-a)//2 for a,b in zip(x,y))
            z=tuple((a+b)//2 for a,b in zip(x,y))
            self.assertEqual(M.dot(h,z),0)
            self.assertEqual(M.Q(h,z)+prod(h),15)
            self.assertEqual(M.reconstruct(h,z,1,15),tuple(sorted(E+O)))
            labels.add(h)
        self.assertEqual(len(labels),24)
        self.assertIn((3,3,3),labels)
        self.assertEqual(gcd(27,M.delta((3,3,3))),27)
        self.assertFalse(M.eligible((3,3,3)))

    def test_split_regressions(self):
        hit=construct(5927,7,7,-16639)
        V.check(list(map(int,hit["support"])),5927)
        with self.assertRaisesRegex(ValueError,"collision"):
            construct(121739,7,1,-661)
        self.assertEqual(M.delta((24,60,85)),isqrt(M.delta((24,60,85)))**2)
        self.assertFalse(M.eligible((24,60,85),True))
        self.assertTrue(M.eligible((24,60,85)))

    def test_invalid_decimal_and_scope(self):
        for s in ("-0","01","+7","3.0","",True,"٣"," 1","1\n"):
            for f in (M.parse,V.dec):
                with self.assertRaises(ValueError):
                    f(s)
        big="1"+"2"*5000
        self.assertEqual(M.decimal(M.parse(big)),big)
        for m in (0,-2,2,True,3.0,"3",None):
            for f in (witness,pattern):
                with self.assertRaises(ValueError):
                    f(m)
        for bad in (dict(height=True),dict(degree=-1),dict(best=1),dict(scale=129)):
            with self.assertRaises(ValueError):
                witness(15,**bad)
        self.assertEqual(pattern(2**90+1,4,True)["status"],"budget_exhausted")
        self.assertEqual(witness(257,"bounded",steps=0)["status"],"budget_exhausted")
        self.assertEqual(witness(257,steps=0,orbit_height=1)["status"],"upper_bound")

    def test_api(self):
        for m in (257,-66049,37,16673,15):
            r=witness(m,legacy=True)
            self.assertEqual(r["status"],"witness")
            V.check(list(map(int,r["support"])),m)
        best=witness(257,"bounded",height=16,best=True)
        self.assertEqual(best["degree"],"156")
        above=witness(15,"bounded",height=1,degree=8)
        self.assertTrue(above["minimum_weight"] and not above["within_limit"])
        self.assertEqual(pattern(35,selected=[(1,5,7)])["degree"],"13")
        self.assertEqual(pattern(468253**2,39,True)["status"],"no_in_family")
        self.assertEqual(pattern(468253**2)["pattern"],(9,30,40))

    def test_cli(self):
        def cli(*args):
            return subprocess.run([sys.executable,"-B","-m","cycle3",*args],capture_output=True)
        self.assertIn(b"witness",cli("--help").stdout)
        self.assertEqual(json.loads(cli("witness","--m=-66049").stdout)["m"],"-66049")
        for args in (("witness","--m","02"),("pattern","--m","2"),
                     ("benchmark","--workers","0","--panel","prefix"),("witness","--m","0")):
            self.assertEqual(cli(*args).returncode,2)
