from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from math import gcd
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from cycle4 import verify as v
from cycle4.catalogue import catalogue
from cycle4.core import check, classify, normalize, powers, reflect, taylor
from cycle4.obstruction import analytic
from cycle4.panels import encode
from cycle4.radius import mass, split, raw
from cycle4.solver import construct, parameters, progression, search, square

RESULTS = Path(__file__).resolve().parents[1]/"results"


class Differential(unittest.TestCase):
    def test_midpoint_grid(self):
        for t,ell in product((7,11,19,23,31,43,331),(1,3,7,9,13,19,25,49)):
            P,line = progression(t,ell)
            for s in (-1,1):
                p = (s*line.a)%line.T+5*line.T
                self.assertEqual(construct(p,t,ell,s,"prime"),v.direct(p,t,ell,s,"prime"))
                if gcd(line.a,line.T)>1:
                    continue
                q = line.reciprocal(s).a+5*line.T
                for target in (-1,1):
                    row = square(q,t,ell,s,target)
                    self.assertEqual(row,v.direct(q,t,ell,s,"reciprocal",target))
                    if row:
                        S = tuple(map(int,row["word"]))
                        self.assertEqual(powers(S),taylor(S))
                        self.assertEqual(taylor(reflect(S))[-1],-target*q*q)

    def test_prime_powers_and_composites(self):
        P = parameters(331)
        self.assertEqual(P.H%49,0)
        for q in (7,49):
            units = [i for i in range(q) if gcd(i,q)==1]
            y = {(P.N+P.alpha*i*i)%q for i in units}
            self.assertEqual(sum(pow(x,-1,q) in y for x in units),len(units)//3)
        p = 1887
        self.assertFalse(v.isprime(p))
        self.assertTrue(classify(p,map(int,square(p,7,1)["word"]))["matched"])
        self.assertIsNone(square(p,7,1,-1))
        with self.assertRaises(ValueError):
            raw(split((1,13,7,11)),p,1,1,False,True)

    def test_unmatched_and_large_shifts(self):
        S = (0,137,215459,218836,258870,268703,278899,285492)
        big = [i+2**180 for i in S]
        self.assertEqual(powers(big),taylor(big))
        self.assertEqual(check(big,8737**2),tuple(big))
        for bad in (S[:-1]+(S[-1]+2,),S[:-1]+(S[-2],),S[1:]+S[:1]):
            with self.assertRaises(ValueError):
                classify(8737,bad)
        with self.assertRaises(ValueError):
            classify(8739,S)
        with self.assertRaises(ValueError):
            normalize((0,0,2,2,1,1,3,3),1,1)

    def test_exact_fractions(self):
        groups = [(1,2),(3,4),(1,6),(5,12),(7,32),(13,18),(11,27),(17,81)]
        for i in range(len(groups)):
            self.assertEqual(mass(groups[i:]),v.independent_mass(groups[i:]))
        self.assertLess(Fraction(*map(int,analytic())),Fraction(44,100))
        self.assertEqual(search(10889)["hits"],1)

    def test_cli(self):
        def run(*args,code=0):
            r = subprocess.run([sys.executable,"-B","-m","cycle4",*args],
                               capture_output=True,text=True,cwd=RESULTS.parents[1])
            self.assertEqual(r.returncode,code,r.stderr)
            return r.stdout
        self.assertIn("reciprocal",run("--help"))
        self.assertEqual(json.loads(run("search","--base","3"))["status"],"budget_exhausted")
        self.assertEqual(json.loads(run("density","--radius","170","--budget","2",code=3))
                         ["status"],"incomplete")
        for args in (("density","--radius","3/0"),("search","--base","-7"),
                     ("square","--base","3","--t","7","--ell","1","--sign","0"),
                     ("search","--base","003"),("search","--bas","3")):
            self.assertEqual(json.loads(run(*args,code=2))["status"],"invalid_input")


class Tampering(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = v.load_manifest(RESULTS/"manifest.json")

    def test_bad_signed_word_or_nonunit(self):
        for index,key,value in ((0,"sign",-1),(2,"ell","1"),(2,"K","0"),
                                (2,"shift","7"),(2,"weight",True),(2,"base","010889")):
            data = deepcopy(self.records["examples.json"])
            data["words"][index][key] = value
            with self.assertRaises(ValueError):
                v.verify_examples(data)
        for value in ("-1","1",True):
            data = deepcopy(self.records["examples.json"])
            data["words"][0]["word"][0] = value
            with self.assertRaises(ValueError):
                v.verify_examples(data)

    def test_missing_class_or_offset(self):
        for changed in ("class","h","bound","offset"):
            data = deepcopy(self.records["caps.json"])
            if changed=="class":
                data[5]["classes"].pop()
            elif changed=="h":
                data[5]["oriented"][0]["h"] *= -1
            elif changed=="bound":
                data[2]["density"] = ["1","216000"]
            else:
                data[2]["oriented"][0]["offset"][0] = "8"
            with self.assertRaises(ValueError):
                v.verify_caps(data)

    def test_catalogue_and_barrier_mutations(self):
        data = deepcopy(self.records["obstruction.json"])
        data["barrier"]["V"][-1] += 1
        with self.assertRaises(ValueError):
            v.verify_barrier(data)
        data = deepcopy(self.records["catalogue.json"])
        data["lines"][0]["d"][0] = "1"
        with self.assertRaises(ValueError):
            v.verify_catalogue(data)
        self.assertEqual(catalogue(),self.records["catalogue.json"])

    def test_strict_unmatched_lower_bounds(self):
        x,y = self.records["catalogue.json"]["strict_slope_controls"]
        self.assertEqual((x["cap"],y["cap"]),(33,169))
        self.assertEqual(x["classes"],[["1467","5102"],["3635","5102"]])
        self.assertEqual(x["lower"],["1","1275"])
        self.assertEqual(len(y["classes"]),10)
        self.assertEqual(y["lower"],["1836021993581","1280541946715625"])

    def test_missing_or_changed_shard(self):
        with tempfile.TemporaryDirectory() as root:
            tmp = Path(root)/"copy"
            shutil.copytree(RESULTS,tmp)
            manifest = tmp/"manifest.json"
            f = tmp/"frozen.json"
            raw = f.read_bytes()
            f.unlink()
            with self.assertRaises(FileNotFoundError):
                v.load_manifest(manifest)
            f.write_bytes(raw+b" ")
            with self.assertRaises(ValueError):
                v.load_manifest(manifest)
            f.write_bytes(raw)
            hdr = v.read(manifest)
            hdr["files"]["caps.json"]["sha256"] = "0"*64
            manifest.write_bytes(encode(hdr))
            with self.assertRaises(ValueError):
                v.load_manifest(manifest)

    def test_rehashed_duplicate_or_missing_id(self):
        # Even with a valid new digest, an edited panel fails independent generation.
        for attack in ("duplicate","missing","reordered","count","id_hash"):
            data = {k:self.records[k+".json"] for k,*_ in v.POP}
            data["frozen"] = deepcopy(data["frozen"])
            group = data["frozen"]["reciprocal"]
            words = group["words"]
            if attack=="duplicate":
                words[1] = words[0]
            elif attack=="missing":
                words.pop()
            elif attack=="reordered":
                words.reverse()
            elif attack=="count":
                group["abstentions"] -= 1
            else:
                data["frozen"]["inputs"]["sha256"] = "f"*64
            with self.assertRaisesRegex(ValueError,"frozen coverage"):
                v.verify_panels(data,False)
