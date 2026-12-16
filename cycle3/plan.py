"""Populations and immutable experiment design, independently of any search."""
import hashlib
import json
import os
from math import gcd,isqrt
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parent/".runs/cycle3"
BASE = "9bd9c3692a6d6ba127befa3edd3b479e5949a7f9"
RANGES = dict(frozen=(2,100000,1), holdout=(100000,500000,1),
              large=(1000000,10000000,100), prefix=(500000,1000000,1),
              prospective=(10000000,20000000,97))
PANELS = ("retrospective","prefix","prospective")
DESIGN = dict(version="conics-1", baseline=BASE, order="c,b,a; sigma + then -; increasing y",
              interval=[10000000,100000000], dense=[256,64], trials=[[64,3],[256,3],[256,12]],
              degree="37*even_ceiling^3 <= 1310^3*abs(m)", orbit=40, shard=1000,
              threshold=39, critical="219260872009", prospective_max_base=20000000)


def encode(x):
    return (json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def digest(b):
    return hashlib.sha256(b).hexdigest()


def save(path,data):
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
        f.write(data if isinstance(data,bytes) else encode(data))
    Path(f.name).replace(path)


def primes(n):
    a = bytearray(b"\1")*(n+1)
    a[:2] = bytes(2)
    for i in range(2,isqrt(n)+1):
        if a[i]:
            a[i*i::i] = bytes((n-i*i)//i+1)
    return [i for i in range(2,n+1) if a[i]]


def ids(name):
    if name=="retrospective":
        return sum((ids(k) for k in ("frozen","holdout","large")),[])
    lo,hi,step = RANGES[name]
    return [p for p in primes(hi) if p>lo][step-1::step]


def freeze():
    data = {}
    for name in RANGES:
        ps = ids(name)
        data[name] = dict(interval=list(RANGES[name]),count=len(ps),first=ps[0],last=ps[-1],
                          sha256=digest(encode(ps)))
    return dict(design=DESIGN,populations=data)


if __name__=="__main__":
    print(encode(freeze()).decode(),end="")
