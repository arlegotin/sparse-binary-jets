"""Independent finite evidence checker. No production imports. Fail also under -O."""
import argparse
import gzip
import hashlib
import json
import math
from math import comb, gcd, isqrt, prod
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
RECORD = struct.Struct("<9I")


def need(ok,message):
    if not ok:
        raise ValueError(message)


def dec(v):
    need(type(v) is str and v and v.isascii(),"decimal string")
    n = int(v)
    need(str(n)==v,"noncanonical number")
    return n


def encoded(data):
    return (json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def read(path):
    raw = path.read_bytes()
    obj = json.loads(raw)
    need(raw==encoded(obj),"noncanonical JSON or duplicate keys")
    return obj


def check(s,m,pattern=None):
    need(type(m) is int and m%2 and len(s)==8,"target or cardinality")
    need(all(type(k) is int for k in s) and s[0]>=0 and all(x<y for x,y in zip(s,s[1:])),
         "positions")
    odd = [k for k in s if k%2]
    even = [k for k in s if not k%2]
    need(len(odd)==4 and sum(odd)==sum(even) and
         sum(k*k for k in odd)==sum(k*k for k in even) and
         sum(k**3 for k in odd)-sum(k**3 for k in even)==6*m,"power moments")
    if pattern:
        a,b,c,sig = pattern
        need(all(type(x) is int for x in pattern) and sig in (-1,1),"pattern sign")
        gaps = sorted(sig*v for v in (a+b+c,a-b-c,b-a-c,c-a-b))
        from itertools import permutations
        need(any(sorted(x-y for x,y in zip(order,even))==gaps
                 for order in permutations(odd)),"paired differences")
    return s[-1]


def taylor(s,m):
    need([sum((1-2*((k-j)&1))*comb(k,j) for k in s) for j in range(4)]==[0,0,0,m],
         "binomial coefficients")


def both(s,m,sharp=True,pattern=None):
    d = check(s,m,pattern)
    R = d+(d&1)
    reverse = [R-x for x in reversed(s)]
    e = check(reverse,-m)
    taylor(s,m)
    taylor(reverse,-m)
    if sharp:
        need(37*R**3<=1310**3*abs(m),"even ceiling")
    return d,e


def binomial_stream(stream,limit):
    seen = bytearray((limit+1)//2)
    digest = hashlib.sha256()
    for _ in range(len(seen)):
        b = stream.read(36)
        need(len(b)==36,"truncated")
        digest.update(b)
        m,*s = RECORD.unpack(b)
        need(m%2 and m<=limit and not seen[m//2],"stream IDs")
        seen[m//2] = 1
        R = s[-1]+(s[-1]&1)
        need(all(x<y for x,y in zip(s,s[1:])) and 37*R**3<=1310**3*m,"stream word")
        taylor(s,m)
        taylor([R-x for x in s],-m)
    need(not stream.read(1) and all(seen),"coverage")
    return digest.hexdigest()
