from copy import deepcopy
import unittest

from jets.records import sweep, witness
from jets.search import triples
import verify_results as verify


class Adversarial(unittest.TestCase):
    def test_bad_witnesses(self):
        w = witness([0,1,3,4], (0,0,3,-3), "test")
        for key,bad in (("weight", True), ("n", 0), ("degree", "3"), ("support", ["1","0","3","4"]),
                        ("support", ["0","0","3","4"]),("target", ["0","0","3","-18"]),
                        ("support", ["-1","1","3","4"]),("support", [True,"1","3","4"]),
                        ("target", ["0","0","03","-3"])):
            self.assertRaises(ValueError,verify.check,{**w,key:bad})
        big = 2**100+1
        self.assertEqual(verify.check(witness([big],(-1,big),"test")), [big])

    def test_wrong_sign(self):
        data = sweep("triples", 10, [15,-15],2)
        verify.search(data)
        wrong = deepcopy(data)
        wrong["results"]["15"] = wrong["results"]["-15"]
        self.assertRaises(ValueError,verify.search,wrong)
        self.assertRaises(ValueError,verify.search,{**data,"finished":[0]})

    def test_product_tie(self):
        hits = triples(71, [5265], collect=True)
        for s in ((0,9,13,22,45,54,58,67), (0,5,27,32,39,44,66,71)):
            self.assertIn(s,hits.all[5265])
