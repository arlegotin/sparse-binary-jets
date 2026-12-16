from copy import deepcopy
from math import gcd,isqrt
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from cycle2 import bench, verify
from cycle2.certificate import examples
from cycle2.panels import encode, save
from cycle2.practical import divisors, possible, solve
from cycle2.split import construct, pattern, power_search


class Search(unittest.TestCase):
    def test_multiplicities_and_complements(self):
        for n in list(range(1,1000,2))+[3**5*5**2*13*19]:
            for limit in (1,5,13):
                got = divisors(n,limit,True,dict(factor_tests=0))
                all_d = {x for i in range(1,isqrt(n)+1) if n%i==0 for x in (i,n//i)}
                def smooth(x):
                    for i in range(2,limit+1):
                        while x%i==0:
                            x //= i
                    return x==1
                self.assertEqual(got,sorted(d for d in all_d if smooth(d) or smooth(n//d)))
        self.assertRaises(ValueError,divisors,0,13,True,{})
        with patch("cycle2.practical.CEILING",1):
            self.assertTrue(solve(599983)["stats"]["cutoff"])

    def test_joint_nonunit_signed(self):
        for m in (599983,599983**2,16673,16673**2,5927):
            for sig in (-1,1):
                hit = solve(sig*m)
                verify.check_split(hit["best"],sig*m)
        self.assertEqual(solve(5927)["stats"]["unit_hits"],0)
        self.assertEqual(solve(5927)["best"]["L"],"7")
        self.assertEqual(solve(121739,"one")["stats"]["collisions"],1)
        self.assertRaises(ValueError,solve,True)
        self.assertRaises(ValueError,solve,1,"undeclared")
        self.assertEqual(power_search(599983**2)["budget"]["L_max"],774)

    def test_local_filter_cannot_witness(self):
        a = pattern(7)
        self.assertTrue(possible(7,599983-a.N))
        L = 53+a.H
        self.assertEqual((599983-a.N-a.alpha*L**2)%a.H,0)
        k,r = divmod(599983-a.N,L)
        self.assertNotEqual(r,0)
        self.assertRaises(ValueError,construct,599983,7,L,k)
        for t in (7,11,19,331):
            a = pattern(t)
            for x in (1,t,a.d,3*a.b,a.H-1):
                self.assertTrue(possible(t,a.alpha*x*x-3*a.H))

    def test_checker_mutations(self):
        data = examples()
        verify.examples(data)
        for key,value in (("alpha","1619"),("sigma",-1),("K","9012"),("translation","61"),
                          ("m","359979600289"),("j",2),("j",True),("weight",True)):
            bad = deepcopy(data)
            bad["rows"][0][key] = value
            self.assertRaises(ValueError,verify.examples,bad)
        for value in (True,"01","-1","122","2"):
            bad = deepcopy(data)
            bad["rows"][0]["support"][0] = value
            self.assertRaises(ValueError,verify.examples,bad)
        for raw in (b'{"x":0,"x":1}\n',b'{"x":false}'):
            self.assertRaises(ValueError,verify.parse,raw)

    def test_zero_joint_and_interrupted(self):
        ids = [3,5]
        for rows in ([["3"]],[["3"],["3"]],[["5"],["3"]]):
            self.assertRaises(ValueError,bench.check_ids,rows,ids)
        from jets.solve import cubic
        old = [[p,*[list(map(str,cubic(p**j))) for j in (1,2)]] for p in ids]
        with tempfile.TemporaryDirectory() as tmp, patch.object(bench,"SCRATCH",Path(tmp)):
            case = ("unit",0,"settings",old)
            rows,_ = bench.run_chunk((*case,False))
            self.assertEqual(bench.metrics(rows)["methods"]["practical"]["joint"],0)
            self.assertEqual(bench.run_chunk((*case,True))[0],rows)
            for key,inputs in (("changed",old),("settings",old[::-1])):
                self.assertRaises(ValueError,bench.run_chunk,("unit",0,key,inputs,True))
            bad = deepcopy(rows)
            bad[0][1][1][0][4] += 1
            self.assertRaises(ValueError,verify.check_side,3,1,bad[0][1],
                              {mode:verify.settings(mode) for mode in verify.MODES})
            path = Path(tmp)/"unit/split/0.json"
            save(path,b"{")
            self.assertRaises(ValueError,bench.run_chunk,(*case,True))

    def test_method_replay(self):
        for mode in bench.MODES:
            cfg = verify.settings(mode)
            for m in (1,5927,121739,599983,599983**2,16673**2,3**18):
                hit,counts = verify.replay(m,mode,cfg)
                data = solve(m,mode)
                self.assertEqual([data["stats"].get(k,0) for k in bench.COLUMNS],counts)
                if hit:
                    self.assertEqual(verify.check_split(data["best"],m),hit[1])
                else:
                    self.assertEqual(data["status"],"attempted_without_hit")
