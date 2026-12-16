"""Deliberately damage a temporary package copy. No repository files change."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


CASES = (
    ("odd shift", "core", "if (k-j) % 2 else b", "if j % 2 else b",
     "test_core.GroundTruth.test_odd_shift_factorial_and_inverse"),
    ("factorial", "core", "sign * comb(k, j)", "sign * comb(k, j) * (6 if j==3 else 1)",
     "test_core.GroundTruth.test_odd_shift_factorial_and_inverse"),
    ("tie", "search", "group.sort()", "group[:] = sorted({t[0]:t for t in group}.values())",
     "test_verifier.Adversarial.test_product_tie"),
    ("duplicate", "core", "or len(set(values)) != len(values)", "",
     "test_core.GroundTruth.test_strict"),
    ("exclusive cap", "search", "s[-1] > self.degree", "s[-1] >= self.degree",
     "test_search.Search.test_inclusive_boundary"),
    ("partial", "records", "if ids != case[\"expected\"]:", "if False:",
     "test_search.Search.test_interruption_and_stale"),
)


def run():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for folder in ("jets","tests"):
            (root/folder).mkdir()
            for f in Path(folder).glob("*.py"):
                shutil.copy(f,root/f)
        shutil.copy("verify_results.py",root)
        (root/"tests/__init__.py").touch()
        for label,module,before,after,test in CASES:
            path = root/"jets"/(module+".py")
            src = path.read_text()
            if src.count(before)!=1:
                raise RuntimeError(f"mutation point changed for {label}")
            path.write_text(src.replace(before,after))
            result = subprocess.run([sys.executable,"-B","-m","unittest","tests."+test],
                                    cwd=root,capture_output=True,text=True)
            path.write_text(src)
            if result.returncode!=1 or "AssertionError" not in result.stderr:
                raise AssertionError((label,result.stderr))
            print("detected",label,"by",test)


if __name__=="__main__":
    run()
