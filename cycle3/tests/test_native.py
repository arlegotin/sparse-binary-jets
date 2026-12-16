import gzip
import json
from math import isqrt,prod
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest

from cycle3 import model as M,verify as V
from cycle3.batch import batch
from cycle3.build import compile_tool
from cycle3.plan import ROOT,WORK,save,digest,encode


def compiled(tool,targets,H=10,L=3,types=7,filters=3,policy="any",choice="best"):
    data="".join(str(m)+"\n" for m in targets)
    out=subprocess.run([tool,*map(str,(H,L,types,filters,policy,choice))],input=data,
                       text=True,capture_output=True,check=True)
    records=[list(map(int,r.split())) for r in out.stdout.splitlines()]
    if [r[0] for r in records]!=targets:
        raise ValueError("coverage")
    return records


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tool=compile_tool("bounded",True)
        cls.checker=compile_tool("check_interval",True)

    def test_literal_box(self):
        roots=set()
        for h in M.patterns(8):
            u,v=M.basis(h,True)
            A,B,C=M.form(h,u,v)
            D=M.delta(h)
            for m in range(1,32,2):
                direct=set()
                for sign in (-1,1):
                    n=sign*m-prod(h)
                    top=isqrt(max(0,4*A*n//-D)) if D<0 else 2*(1+isqrt(abs(n)//h[2]**2))
                    for y in range(-top,top+1):
                        for x in range(-60,61):
                            if A*x*x+B*x*y+C*y*y!=n:
                                continue
                            z=M.lin(u,v,x,y)
                            roots.add((2*A*x+B*y>0,y==0))
                            direct.add((M.reconstruct(h,z,sign,m),sign,z))
                self.assertEqual(set(M.box(m,h,2)),direct)
        self.assertIn((True,True),roots)
        self.assertIn((False,True),roots)

    def test_filters_and_reference(self):
        ms=list(range(1,128,2))+[257,5927,66049,121739]
        for policy in ("sharp","any"):
            raw=compiled(self.tool,ms,filters=0,policy=policy)
            for i in (1,2,3):
                fast=compiled(self.tool,ms,filters=i,policy=policy)
                self.assertEqual([r[:13] for r in fast],[r[:13] for r in raw])
            for m,*r in raw:
                solutions=[s for h in M.patterns(10) for s,sign,z in M.box(m,h,3)
                           if s and (policy=="any" or M.sharp(s,m))]
                best=min(solutions,key=lambda s:(s[-1],s),default=(0,)*8)
                self.assertEqual(tuple(r[4:12]),best)

    def test_mask_boundaries(self):
        # H=4 has only (1,2,4) in the positive nonsquare family.
        # On the negative sign y starts at 1. Tune the upper endpoint
        # to 2*n-1 and compare both signs to a literal unfiltered run.
        for n in (63,64,65):
            m=(4*(2*n-2))**2-7
            self.assertEqual(1+isqrt((m+8)//16),2*n-1)
            raw=compiled(self.tool,[m],4,1,2,0)[0]
            self.assertGreaterEqual(raw[13+5],n)
            self.assertEqual(raw[:13],compiled(self.tool,[m],4,1,2,2)[0][:13])

    def test_wide_sign_and_mask_regression(self):
        ms=[8922107**2,19998721**2,399999999999999,468253**2,37]
        fast=compiled(self.tool,ms,256,3,policy="sharp",choice="first")
        self.assertEqual(fast[0][1:5],[2,39,120,1])
        for r in fast:
            if r[4]:
                V.both(r[5:13],r[0],True,r[1:5])
        with self.assertRaises(subprocess.CalledProcessError):
            compiled(self.tool,[400000000000001])
        with tempfile.TemporaryDirectory() as tmp:
            tool=V.compile_check("limits",Path(tmp))
            self.assertEqual(subprocess.check_output([tool]).split(),[b"435734",b"52677670762"])

    def test_stream_and_corruptions(self):
        b=V.RECORD.pack(1,0,1,137,142,234,251,257,270)
        c=V.RECORD.pack(3,0,7,47,70,98,129,139,154)
        for data,good in ((b+c,True),(c+b,True),(b,False),(b+c+c,False),
                          (b+b,False),(b+c[:-1],False),(b+bytes(36),False)):
            result=subprocess.run([self.checker,"3"],input=data,capture_output=True)
            self.assertEqual(result.returncode==0,good)
        gen=compile_tool("interval",True)
        # At this endpoint the heuristic box is incomplete.
        proc=subprocess.run([gen,"100000","256","64","sharp"],capture_output=True)
        self.assertEqual(proc.returncode,2)
        seen={r[0] for r in V.RECORD.iter_unpack(proc.stdout)}
        self.assertEqual(set(range(1,100001,2))-seen,{61141})

    def test_shards_and_stale_settings(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)
            targets=list(range(1,2004,2))
            def run(**kw):
                return batch(self.tool,targets,"sample",H=4,work=path,**kw)[:2]
            one=run()
            self.assertEqual(one,run(workers=2))
            self.assertEqual(one,run(resume=True))
            for args in (dict(workers=True),dict(workers=5),dict(resume=True,L=4)):
                with self.assertRaises(ValueError):
                    run(**args)
            f=path/"batches/sample/0.json"
            original=f.read_bytes()
            for op in ("drop","swap","duplicate","digest","key"):
                d=json.loads(original)
                rows=d["rows"]
                if op=="drop":
                    rows.pop()
                if op=="swap":
                    rows[0],rows[1]=rows[1],rows[0]
                if op=="duplicate":
                    rows[0]=rows[1]
                if op=="key":
                    d["key"]="other"
                d["sha"]="0"*64 if op=="digest" else digest(encode(rows))
                save(f,d)
                with self.assertRaises(ValueError):
                    run(resume=True)
                self.assertEqual(json.loads((f.parent/"progress").read_bytes())["status"],
                                 "budget_exhausted")
            save(f,original)
            # A missing complete shard is regenerated, never counted by default.
            (f.parent/"1.json").rename(f.parent/"interrupted")
            self.assertEqual(run(resume=True),one)
            with self.assertRaises(ValueError):
                V.batch_header(dict(one[1],completed=1),1002,4,3,7,3,"sharp","first",one[1]["hits"])
