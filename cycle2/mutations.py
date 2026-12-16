"""Mutation checks always run against temporary source copies."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

CASES = (
    ("intercept used for alpha","split","2*F,N,alpha)","2*F,N,(N+alpha)%(2*F))",
     "split.Split.test_parameters"),
    ("absolute template cap","split","range(7,B+1,4)","range(7,min(B,19)+1,4)",
     "split.Split.test_proof_budget"),
    ("absolute L cap","split","range(1,bound+1,2)","range(1,min(bound,23)+1,2)",
     "split.Split.test_proof_budget"),
    ("truncated division","split","if r:\n        raise ValueError","if False:\n        raise ValueError",
     "split.Split.test_invalid_factors"),
    ("collision omitted","split","if len(set(xs))!=8:","if False:",
     "release.Release.test_actual_family_collision"),
    ("nonunits dropped","practical","if (K-a.alpha*L)%a.H:","if gcd(L,a.H)>1 or (K-a.alpha*L)%a.H:",
     "search.Search.test_joint_nonunit_signed"),
    ("repeated prime power","certificate","while n%d==0:","if n%d==0:",
     "certificate.Local.test_lifts_and_zero_output"),
    ("odd translation","split","shift += (int(sigma<0)-shift)%2","shift += shift%2",
     "split.Split.test_joint"),
    ("wrong exponent","bench","solve(p**j,mode)","solve(p,mode)",
     "release.Release.test_joint_metadata"),
    ("duplicate inputs","bench","if [r[0] for r in rows]!=[str(x) for x in ids]:","if False:",
     "search.Search.test_zero_joint_and_interrupted"),
    ("incomplete marked complete","bench",'completed=0,status="interrupted"',
     'completed=0,status="complete"',"release.Release.test_interrupted"),
)


def run():
    base = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for folder in ("jets","cycle2","cycle2/tests","results","cycle2/results"):
            (root/folder).mkdir()
            for f in (base/folder).iterdir():
                if f.suffix==".py" or f.name=="panels.json" or folder=="results" and f.suffix==".json":
                    shutil.copy(f,root/folder)
        shutil.copy(base/"factor_probe.py",root)
        def run_test(test):
            return subprocess.run([sys.executable,"-B","-m","unittest","cycle2.tests.test_"+test],
                                  cwd=root,capture_output=True,text=True)
        for label,module,old,new,test in CASES:
            path = root/"cycle2"/(module+".py")
            src = path.read_text()
            baseline = run_test(test)
            if baseline.returncode or src.count(old)!=1:
                raise RuntimeError((label,baseline.stderr))
            path.write_text(src.replace(old,new))
            result = run_test(test)
            path.write_text(src)
            if result.returncode!=1 or not any(msg in result.stderr for msg in
                    ("AssertionError","ArithmeticError","ValueError","TypeError")):
                raise RuntimeError((label,result.stderr))
            print("detected",label,"by",test)


if __name__=="__main__":
    run()
