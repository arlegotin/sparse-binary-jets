from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import unittest
from unittest.mock import patch

from cycle3 import verify as V
from cycle3.plan import ROOT,save
from cycle3.build import compile_tool
from cycle3.degree import query


class Release(unittest.TestCase):
    def test_degree_boundaries_and_negative_sign(self):
        for m,d in ((257,156),(66049,840),(16673,846),(37,1310)):
            lower=V.read(ROOT/"results/degrees.json")
            example=next(r for r in lower if r["m"]==m)
            self.assertEqual(V.both(example["positive"],m)[0],d)
            self.assertEqual(V.both(example["negative"],-m)[0],d)
        self.assertTrue(query(-257,155)["absent_within_cap"])
        self.assertEqual(query(-257,156)["degree"],"156")
        self.assertTrue(query(1,0)["absent_within_cap"])
        with self.assertRaises(ValueError):
            query(257,1501)
        tool=compile_tool("degrees",True)
        exact=subprocess.check_output([tool,"66049","840"])
        self.assertEqual(int(exact.split()[-1]),840)

    def test_equal_row_sum_and_two_signs(self):
        # Both opposite absolute triples of product 15 are the same row.
        r=query(15,9)
        self.assertTrue(r["minimum_degree"])
        self.assertEqual(r["work"]["sums"],1)
        self.assertTrue(query(-15,9)["absent_within_cap"])

    def test_release_tampering(self):
        folder=ROOT/"results"
        manifest=V.read(folder/"manifest.json")
        with TemporaryDirectory() as td:
            f=Path(td)/"manifest.json"
            for k,v in (("workers",1),("shard",500),("baseline","unknown")):
                save(f,dict(manifest,**{k:v}))
                with self.assertRaisesRegex(ValueError,"manifest version"):
                    V.verify_manifest(f)
            source=dict(manifest["sources"])
            source["orbit.py"]="a"*64
            save(f,dict(manifest,sources=source))
            with self.assertRaisesRegex(ValueError,"fingerprints"):
                V.verify_manifest(f)
            with self.assertRaisesRegex(ValueError,"batch contract"):
                V.batch_header(dict(status="complete",expected=2,completed=1),
                               1002,4,3,7,3,"sharp","first",0)
            path=Path(td)/"foo.csv.gz"
            path.write_bytes(V.gzip.compress(b"1,2\n"))
            with self.assertRaisesRegex(ValueError,"record hash"):
                list(V.csv_rows(Path(td),"foo",dict(sha256="0"*64,rows=1)))

    def test_no_production_imports(self):
        import ast
        import sys
        tree=ast.parse((ROOT/"verify.py").read_text())
        for node in ast.walk(tree):
            if isinstance(node,ast.Import):
                for part in node.names:
                    self.assertIn(part.name.split(".")[0],sys.stdlib_module_names)
            if isinstance(node,ast.ImportFrom):
                self.assertEqual(node.level,0)
                self.assertIn(node.module.split(".")[0],sys.stdlib_module_names)
