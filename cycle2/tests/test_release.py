from pathlib import Path
from unittest.mock import patch
import json
import tempfile
import unittest

from cycle2 import bench, verify
from cycle2.combine import union
from cycle2.panels import encode, digest, save
from cycle2.split import construct, progression
from jets.core import powers


class Release(unittest.TestCase):
    def test_union(self):
        for m in (1,3,16673,16673**2,-599983,599983**2):
            h = union(m)
            self.assertEqual(h["status"],"minimum_weight")
            verify.check_word(h["best"],m)
        upper = union(257)
        self.assertEqual(upper["status"],"upper_bound")
        self.assertEqual(upper["best"]["weight"],24)
        self.assertEqual(powers(list(map(int,upper["best"]["support"]))),(0,0,0,257))

    def test_joint_metadata(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(bench,"SCRATCH",Path(tmp)):
            p = 599983
            from jets.solve import cubic
            old = [[p,str(max(cubic(p))),str(max(cubic(p*p)))]]
            rows,_ = bench.run_chunk(("trial",0,"settings",old,False))
            for j in (1,2):
                side = rows[0][j]
                self.assertEqual(side[2]["practical"]["m"],str(p**j))
                verify.check_side(p,j,side,{m:verify.settings(m) for m in verify.MODES})

    def test_interrupted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            save(root/"trial/control/complete.json",{})
            with (patch.object(bench,"SCRATCH",root),patch.object(bench,"CHUNK",1),
                  patch.object(bench,"contract",return_value={}),
                  patch.object(bench.control,"read",return_value=([[3],[5]],{})),
                  patch.object(bench,"run_chunk",side_effect=[([["3"]],{}),KeyboardInterrupt])):
                self.assertRaises(KeyboardInterrupt,bench.benchmark,"trial",root)
                status = json.loads((root/"trial/progress.json").read_bytes())
                self.assertEqual((status["expected"],status["completed"],status["status"]),
                                 (2,1,"interrupted"))
                self.assertFalse((root/"trial.json.gz").exists())

    def test_actual_family_collision(self):
        self.assertEqual(progression(7,1)["collisions"],["60"])
        self.assertRaisesRegex(ValueError,"collision",construct,121739,7,1,-661)

    def test_sieve_fingerprints_and_settings(self):
        ps,desc = verify.population("frozen")
        self.assertEqual(len(ps),9591)
        cfg = verify.configuration("frozen",desc)
        self.assertEqual(cfg,bench.contract("frozen"))
        old = digest(encode(cfg))
        cfg["methods"]["proof"]["L_max"] = 251
        self.assertNotEqual(digest(encode(cfg)),old)
        self.assertRaises(ValueError,verify.settings,"unknown")
