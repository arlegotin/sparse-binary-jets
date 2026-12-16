"""Frozen ID controls and classification of the v0.3.0 primary square rows."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import gzip
import json
from math import isqrt
from time import perf_counter,process_time

from .core import classify,ratio,reflect,require
from .solver import METHODS,search


ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT/"cycle3"/"results"
PLAN = ("frozen","holdout","large","prefix","prospective")
BASELINE = "b2437594988b4ff05b24256fa8b0a6a3d0eae304fca4f54caf68509876ee1239"


def encode(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def digest(raw):
    return sha256(raw).hexdigest()


def inputs():
    raw = (OLD/"manifest.json").read_bytes()
    require(digest(raw)==BASELINE, "old manifest changed")
    files = json.loads(raw)["files"]

    def load(name):
        data = (OLD/name).read_bytes()
        if name.endswith(".gz"):
            data = gzip.decompress(data)
        require(files[name]==dict(bytes=len(data),sha256=digest(data)), "old file fingerprint")
        return data

    plan = json.loads(load("plan.json"))["populations"]
    limit = max(i["interval"][1] for i in plan.values())
    sieve = bytearray(b"\1")*(limit+1)
    for k in range(2,isqrt(limit)+1):
        if sieve[k]:
            sieve[k*k::k] = bytes(1+(limit-k*k)//k)
    shown = set()
    for file,names in (("retrospective",PLAN[:3]),("prefix",PLAN[3:4]),("prospective",PLAN[4:])):
        data = iter(load(file+".csv.gz").splitlines())
        for name in names:
            spec = plan[name]
            lo,hi,stride = spec["interval"]
            ids = [p for p in range(lo+1,hi+1) if sieve[p]][stride-1::stride]
            require(len(ids)==spec["count"] and digest(encode(ids))==spec["sha256"]
                    and not shown.intersection(ids), "population mismatch")
            shown.update(ids)
            squares = []
            for p in ids:
                for j in (1,2):
                    row = next(data,b"").split(b",")
                    require(len(row)==28 and list(map(int,row[:3]))==[p,j,p**j],
                            "missing or reordered row")
                    if j==2:
                        squares.append(tuple(map(int,row[8:16])))
            yield name,spec,ids,squares
        require(next(data,None) is None,"unexpected tail")


def measure(clocks,key,f):
    w,c = perf_counter(),process_time()
    result = f()
    bucket = clocks.setdefault(key,[0,0])
    bucket[0] += perf_counter()-w
    bucket[1] += process_time()-c
    return result


def primary(ids,squares):
    matched = []
    below = 0
    best = None
    for p,s in zip(ids,squares,strict=True):
        a,b = classify(p,s),classify(p,reflect(s),-1)
        require(a==b and len(set(a.values()))==1, "dichotomy")
        if a["matched"]:
            matched.append(p)
        below += s[-1]<p
        if best is None or s[-1]*best[1]<best[0]*p:
            best = s[-1],p
    return dict(matched=matched,unmatched=len(ids)-len(matched),
                below_base=below,min_ratio=ratio(Fraction(*best)))


def control(ids,method):
    trials = collisions = 0
    words = []
    for p in ids:
        row = search(p,method)
        trials += row["trials"]
        collisions += row["collisions"]
        if row["status"]=="verified_word":
            words.append(row)
    return dict(trials=trials,collisions=collisions,words=words,abstentions=len(ids)-len(words))


def panels(clocks):
    out = {}
    for name,spec,ids,squares in inputs():
        data = dict(inputs=spec,primary=measure(clocks,"primary",lambda:primary(ids,squares)))
        results = [measure(clocks,m,lambda:control(ids,m)) for m in METHODS]
        data.update(zip(METHODS,results))
        a,b,c = ({int(w["base"]) for w in d["words"]} for d in results)
        data["intersections"] = dict(both_ordinary=sorted(a&b),both_reciprocal=sorted(a&c),
                                     squares=sorted(b&c),pairs=sorted(a&(b|c)))
        out[name] = data
    return out
