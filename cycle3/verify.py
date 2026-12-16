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


# Independent enumeration for the hard exclusion. Use trial division, a
# quadratic extension for prime roots and symmetric CRT projections.
from functools import lru_cache
from itertools import product, permutations
from collections import Counter


@lru_cache(maxsize=1)
def primes():
    top=20000000
    composite=bytearray(top//2)
    for k in range(3,isqrt(top)+1,2):
        if not composite[k//2]:
            start=k*k//2
            composite[start::k]=b'\1'*len(range(start,len(composite),k))
    return [2]+[2*i+1 for i in range(1,len(composite)) if not composite[i]]


@lru_cache(maxsize=4096)
def trial(n):
    need(1<=n<=20000000**2,"trial range")
    rem=n
    fac={}
    for q in primes():
        if q*q>rem:
            break
        while rem%q==0:
            rem//=q
            fac[q]=fac.get(q,0)+1
    if rem>1:
        fac[rem]=1
    need(prod(p**e for p,e in fac.items())==n,"trial factors")
    return fac


def prime_roots(d,q):
    if q<64 or d%q==0:
        return [r for r in range(q) if (r*r-d)%q==0] if q<64 else [0]
    if pow(d,(q-1)//2,q)==q-1:
        return []
    a=0
    while pow((a*a-d)%q,(q-1)//2,q)!=q-1:
        a+=1
    z=(a*a-d)%q
    x,y=1,0
    for bit in bin((q+1)//2)[2:]:
        x,y=(x*x+z*y*y)%q,2*x*y%q
        if bit=="1":
            x,y=(a*x+z*y)%q,(a*y+x)%q
    need(not y and (x*x-d)%q==0,"extension root")
    return [x,q-x]


def all_middle(D,t):
    mod=4*abs(t)
    pieces=[]
    for q,e in trial(mod).items():
        local=prime_roots(D,q)
        power=q
        for _ in range(1,e):
            nxt=[]
            for r in local:
                if 2*r%q:
                    digit=((D-r*r)//power*pow(2*r,-1,q))%q
                    nxt.append(r+power*digit)
                elif (D-r*r)%(power*q)==0:
                    nxt.extend(range(r,power*q,power))
            local=nxt
            power*=q
        if not local:
            return []
        other=mod//power
        pieces.append([r*other*pow(other,-1,power) for r in local])
    ans=sorted({sum(v)%(mod//2) for v in product(*pieces)})
    need(2*len(ans)==prod(map(len,pieces)) and all((b*b-D)%mod==0 for b in ans),"CRT")
    return ans


def disc(h):
    a,b,c=h
    return (a*a+b*b+c*c)**2-4*(a*a*b*b+b*b*c*c+c*c*a*a)


def admissible(h,H,orbit):
    a,b,c=h
    D=disc(h)
    return (1<=a<=b<=c<=H and sum(h)%2 and gcd(prod(h),D)==1 and
            (not orbit or (a+b<c and isqrt(D)**2!=D)))


def initial(h):
    a,b,c=h
    g=gcd(a,b)
    i=next(i for i in range(b) if (c*g-i*a)%b==0)
    u,v=(b//g,-a//g,0),(i,(c*g-i*a)//b,-g)
    def pair(U,V):
        x,y,z=U
        l,m,n=V
        return a*(y*n+z*m)+b*(x*n+z*l)+c*(x*m+y*l)
    f=pair(u,u)//2,pair(u,v),pair(v,v)//2
    need(f[1]**2-4*f[0]*f[2]==disc(h) and gcd(*f)==1,"initial form")
    return f


def is_reduced(f,D):
    a,b,_=f
    return 0<b and b*b<D and (2*abs(a)+b)**2>D and (2*abs(a)-b)**2<D


def next_form(f,D):
    a,b,c=f
    end=max(isqrt(D),abs(c))
    middle=end-(end+b)%(2*abs(c))
    k,rem=divmod(middle+b,2*c)
    last,r=divmod(middle**2-D,4*c)
    need(not rem and not r and last==a-b*k+c*k*k,"improper neighbor")
    return c,middle,last


def start_form(f,D):
    while not is_reduced(f,D):
        f=next_form(f,D)
    return f


def complete_cycle(f,D):
    first=start_form(f,D)
    path=[first]
    while True:
        other=next_form(path[-1],D)
        if other==first:
            return path
        need(is_reduced(other,D) and other not in path,"open cycle")
        path.append(other)


def verify_negative(proof):
    m=468253**2
    need(dec(proof["m"])==m and proof["height"]==39 and proof["signs"]==[1,-1],
         "exclusion scope")
    hs=[(a,b,c) for c in range(1,40) for b in range(1,c) for a in range(1,b+1)
        if admissible((a,b,c),39,True)]
    need(len(hs)==803 and len(proof["patterns"])==len(hs),"family coverage")
    counts=Counter()
    for h,row in zip(hs,proof["patterns"],strict=True):
        label,f,period,pos,neg=row
        D=disc(h)
        F=initial(h)
        path=complete_cycle(F,D)
        a,b,c=h
        # A cyclic change of coordinates gives a second oriented basis.
        need(start_form(initial((b,c,a)),D) in path,"alternate lattice orientation")
        need(encoded(row[:3])==encoded([h,F,path]),"family, form or period")
        for raw,record in ((m,pos),(-m,neg)):
            counts.update(["cycles","signed","factorizations"])
            n=raw-prod(h)
            need(n!=0,"unexpected zero case")
            factors=trial(abs(n))
            gs=sorted(prod(v) for v in product(*[[q**i for i in range(1+e//2)]
                                                   for q,e in factors.items()]))
            need(encoded(sorted(r[0] for r in record))==encoded(gs),"square divisor list")
            for g,entries in record:
                counts["g"]+=1
                t=n//(g*g)
                roots=all_middle(D,t)
                need(encoded([e[0] for e in entries])==encoded(roots),"root list")
                for beta,cert in entries:
                    counts["roots"]+=1
                    G=t,beta,(beta*beta-D)//(4*t)
                    if gcd(*G)!=1:
                        counts["nonprimitive"]+=1
                        need(cert is None,"content")
                        continue
                    counts["primitive" if g==1 else "imprimitive_rep"]+=1
                    rep=start_form(G,D)
                    need(encoded(cert)==encoded(rep) and rep not in path,"proper equivalence")
    need(encoded(proof["stats"])==encoded(counts),"coverage counters")
    return dict(counts)


def decompress(path):
    blob=gzip.decompress(path.read_bytes())
    rec=json.loads(blob)
    need(blob==encoded(rec),"noncanonical evidence")
    return rec


RANGES=dict(frozen=(2,100000,1), holdout=(100000,500000,1),
            large=(1000000,10000000,100), prefix=(500000,1000000,1),
            prospective=(10000000,20000000,97))


@lru_cache(maxsize=6)
def population(name):
    if name=="retrospective":
        return sum((population(k) for k in ("frozen","holdout","large")),[])
    l,r,k=RANGES[name]
    return [p for p in primes() if l<p<=r][k-1::k]


def populations(folder):
    obj=read(folder/"plan.json")
    for name,I in RANGES.items():
        ps=population(name)
        need(obj["populations"][name]==dict(interval=list(I),count=len(ps),first=ps[0],
            last=ps[-1],sha256=sha(encoded(ps))),"panel fingerprint")
    return obj["design"]


def csv_rows(folder,name,stats):
    raw=gzip.decompress((folder/(name+".csv.gz")).read_bytes())
    need(sha(raw)==stats["sha256"] and raw.endswith(b"\n") and
         raw.count(b"\n")==stats["rows"],"record hash or cardinality")
    for line in raw.split(b"\n")[:-1]:
        yield line.decode("ascii").split(",")


def targets(panel):
    return ((p,j,p**j) for p in population(panel) for j in (1,2))


def verify_orbit(folder):
    report=read(folder/"orbit.json")
    design=populations(folder)
    code={n:sha((ROOT/n).read_bytes()) for n in ("orbit.py","orbit_run.py","model.py","plan.py")}
    ps=population("retrospective")
    need(code==report["code"] and sha(encoded([design,ps,code]))==report["key"],"orbit version")
    need(report["expected"]==report["completed"]==(len(ps)+999)//1000,"orbit shards")
    heights={}
    bits=[]
    for key,line in zip(targets("retrospective"),csv_rows(folder,"orbit",report),strict=True):
        p,j,m,a,b,c,sig,*s=map(dec,line)
        need(key==(p,j,m) and admissible((a,b,c),40,True),"orbit slot")
        both(s,m,False,(a,b,c,sig))
        bits.append(s[-1].bit_length())
        heights[p,j]=c
        if m==468253**2:
            need((a,b,c,sig)==(9,30,40,-1),"height 40 example")
    coverage={}
    for H in (8,12,16,20,24,28,32,36,39,40):
        A,B=({p for p in ps if heights[p,j]<=H} for j in (1,2))
        coverage[str(H)]=[len(A),len(B),len(A&B)]
    need(coverage==report["coverage"] and len(bits)==94794 and max(bits)==report["max_bits"]
         and sum(b>63 for b in bits)==report["wide"],"height statistics")
    return coverage
