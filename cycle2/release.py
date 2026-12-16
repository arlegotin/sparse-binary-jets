"""Seal existing artifacts after all three runs. No evaluation code in the verifier."""
from pathlib import Path
import gzip
import json

from .bench import contract
from .panels import RANGES, digest, encode, save


def seal(folder):
    folder = Path(folder)
    names = ["examples.json","templates.json","panels.json"]
    for name in RANGES:
        names += [name+s for s in (".json",".json.gz",".time.json")]
        data = json.loads(gzip.decompress((folder/(name+".json.gz")).read_bytes()))
        if data["status"]!="complete" or data["config"]!=contract(name):
            raise ValueError("incomplete or stale run")
    save(folder/"manifest.json",dict(schema=2,priority="unresolved",
          baseline="66d2775dbe05fe3f7dd750790b159a336f8a7ef7",
          files={f:digest((folder/f).read_bytes()) for f in names}))


if __name__=="__main__":
    import sys
    seal(sys.argv[1])
