"""Prespecified populations. Indices start at one inside each open-left interval."""
from functools import lru_cache
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json
import tempfile

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT.parent / ".runs/cycle2"
RANGES = {"frozen": (2,100000,1), "holdout": (100000,500000,1),
          "large": (1000000,10000000,100)}


def digest(data):
    return sha256(data).hexdigest()


def encode(data):
    return (json.dumps(data, sort_keys=True, separators=(",",":"))+"\n").encode()


def save(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as out:
        out.write(data if isinstance(data,bytes) else encode(data))
    Path(out.name).replace(path)


@lru_cache(maxsize=10)
def primes(hi):
    flags = bytearray(b"\1")*(hi+1)
    flags[:2] = b"\0\0"
    for p in range(2,isqrt(hi)+1):
        if flags[p]:
            flags[p*p::p] = bytes((hi-p*p)//p+1)
    return tuple(i for i,yes in enumerate(flags) if yes)


def panel(name):
    lo,hi,stride = RANGES[name]
    return [p for p in primes(hi) if p>lo][stride-1::stride]


def descriptor(name):
    data = panel(name)
    return dict(interval=list(RANGES[name]), count=len(data), first=data[0], last=data[-1],
                sha256=digest(encode(data)))


if __name__=="__main__":
    print(encode({name:descriptor(name) for name in RANGES}).decode(),end="")
