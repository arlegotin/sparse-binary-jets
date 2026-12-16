from collections import Counter
import itertools
from math import gcd,isqrt,prod
import unittest
from unittest.mock import patch

from cycle3 import model as M, orbit as O, verify as V


class Orbits(unittest.TestCase):
    def test_content_basis_and_parity(self):
        for h in M.patterns(20):
            for short in (True,False):
                U,W=M.basis(h,short)
                self.assertIn(h,(M.cross(U,W),M.cross(W,U)))
                a,b,c=f=M.form(h,U,W)
                self.assertEqual(gcd(*f),1)
                self.assertEqual(b*b-4*a*c,V.disc(h))
                good=M.parity(h,U,W)
                for x,y in itertools.product(range(2),repeat=2):
                    self.assertEqual((x,y)==good,(O.value(f,x,y)+prod(h))%2==1)
        self.assertEqual([len(list(M.patterns(n,True))) for n in (8,39,40)],[6,803,869])
        self.assertEqual(M.gauss((2,0,0),(3,2,0)),((2,0,0),(-1,2,0)))
        self.assertEqual(M.gauss((2,0,0),(-3,2,0)),((2,0,0),(1,2,0)))

    def test_modular_roots_include_singular_and_two(self):
        for t in range(1,151):
            for d in (-3,1,5,9,45,105,585,945):
                expect=[x for x in range(2*t) if (x*x-d)%(4*t)==0]
                self.assertEqual(O.roots(d,O.factor(4*t)),expect)
                self.assertEqual(V.all_middle(d,-t),expect)
        self.assertEqual(O.roots_power(9,3,0),(0,))
        # The factor four takes this root modulus past the trial sieve limit.
        t=257568378829969
        self.assertEqual(V.all_middle(1,t),O.roots(1,O.factor(4*t)))
        for n in (1,2,12,105,729,2**14*3**4,1000000007*1000000009):
            self.assertEqual(prod(p**e for p,e in O.factor(n)),n)
        for t in (-1,1,-144,225,400):
            gs=list(O.divisors(t))
            self.assertEqual(sorted(g for g,s,f in gs),[i for i in range(1,isqrt(abs(t))+1)
                                                       if t%(i*i)==0])
            self.assertTrue(all(g*g*s==t for g,s,f in gs))

    def test_periods_and_signed_equivalence(self):
        for h in M.patterns(18,True):
            f,path,T=O.cycle(h)
            self.assertEqual(V.complete_cycle(f,M.delta(h)),list(path))
            self.assertEqual(O.transform(f,T),f)
            self.assertEqual(O.mul(T,O.inverse(T)),O.ID)
            self.assertGreater(abs(T[0]+T[-1]),2)
            for form,matrix in path.items():
                self.assertEqual(O.transform(f,matrix),form)
            self.assertFalse(O.reduced((f[0],-abs(f[1]),f[2]),isqrt(M.delta(h))))
        with self.assertRaises(ArithmeticError):
            O.inverse((0,1,1,0))
        self.assertEqual(O.transform((0,3,-2),(0,-1,1,0)),(-2,-3,0))
        # Deliberately swap the order of the two equivalence matrices.
        original=O.mul
        def wrong(a,b):
            return original(b,a)
        O.cycle((1,2,4))
        with patch.object(O,"mul",wrong), self.assertRaises(ArithmeticError):
            O.decision(11,(1,2,4),1,Counter(),False)

    def test_collisions_content_and_zero(self):
        for m,key in ((7,"collisions"),(13,"imprimitive_rep")):
            (s,h,sig),counts=O.solve(m,16)
            self.assertGreater(counts[key],0)
            V.check(s,m,(*h,sig))
        self.assertEqual(O.decision(35,(1,5,7),1,Counter()),(0,1,5,6,7,8,12,13))
        self.assertIsNone(O.reject((1,5,7),35,0))
        with self.assertRaises(M.Limit):
            O.factor(1<<64)
        with patch.object(O,"factor",side_effect=M.Limit("test")),self.assertRaises(M.Limit):
            O.solve(11,4,False)

    def test_filters_against_full_decision(self):
        for h in M.patterns(12,True):
            for m in range(1,76,2):
                for sig in (-1,1):
                    a=O.decision(m,h,sig,Counter(),False)
                    b=O.decision(m,h,sig,Counter(),True)
                    self.assertEqual(a,b)
                    if a:
                        V.check(a,m,(*h,sig))
                    for s,sign,_ in M.box(m,h,2):
                        if s and sign==sig:
                            self.assertIsNotNone(a)

    def test_exclusion_mutations(self):
        record=V.decompress(V.ROOT/"results/exclusion.json.gz")
        stats=V.verify_negative(record)
        self.assertEqual([stats[k] for k in ("signed","g","roots","primitive",
                                               "imprimitive_rep","nonprimitive")],
                         [1606,2209,1192,750,290,152])
        def drop(seq,i=-1):
            t=seq.pop(i)
            with self.assertRaises(ValueError):
                V.verify_negative(record)
            seq.insert(len(seq) if i==-1 else i,t)
        first=record["patterns"][0]
        drop(first[2])
        drop(first[2],1)
        drop(first[4])
        first[1][1]*=-1
        with self.assertRaises(ValueError):
            V.verify_negative(record)
        first[1][1]*=-1
        first[2].reverse()
        with self.assertRaises(ValueError):
            V.verify_negative(record)
        first[2].reverse()
        removed=0
        for row in record["patterns"]:
            for side in row[3:]:
                for g,entries in side:
                    if g>1:
                        removed+=sum(rep is not None for b,rep in entries)
                        entries[:]=[e for e in entries if e[1] is None]
        self.assertEqual(removed,290)
        with self.assertRaisesRegex(ValueError,"root list"):
            V.verify_negative(record)

    def test_growing_menu_lift_counts(self):
        for q in (5,17,41):
            for h in ((1,1,1),(2,4,7),(1,2,4),(1,5,-7)):
                D=V.disc(h)
                if prod(h)%q==0 or pow(D,(q-1)//2,q)!=q-1:
                    continue
                for sig,j in itertools.product((1,-1),(1,2)):
                    E=sig*prod(h)
                    roots=sum(pow(t,j,q)==E%q for t in range(1,q))
                    forbidden=sum((pow(t,j,q*q)-E)%q==0 and (t**j-E)%(q*q)!=0
                                  for t in range(q*q))
                    self.assertEqual(forbidden,roots*(q-1))
        sets=[{t for t in range(25) if (t**j-1)%5==0 and (t**j-1)%25} for j in (1,2)]
        self.assertEqual(len(set.union(*sets)),8)
