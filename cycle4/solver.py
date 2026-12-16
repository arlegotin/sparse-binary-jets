"""Opt-in finite grid. No factoring, primality test, pilot data or rescue."""
from dataclasses import dataclass
from functools import lru_cache
from math import gcd

from .core import base, dec, exact, integer, normalize, require, sign
from .lines import Line


@dataclass(frozen=True)
class Parameters:
    t: int
    b: int
    d: int
    n: int
    u: int
    v: int
    H: int
    N: int
    alpha: int


def allowed(t):
    return integer(t) >= 7 and t % 4 == 3 and gcd(t,15) == 1


def parameters(t):
    require(allowed(t), "t must be at least 7, 3 mod 4 and coprime to 15")
    b = exact(t*t+3,4)
    d = b-2
    n = exact(b*b+1,2)
    u,v = exact((t-1)**2+4,8), exact((t+1)**2+4,4)
    N = exact(n*(t*t-1)*(b*b-t*t),4)
    H = 2*b*t*d
    a = u*pow(v,-1,2*t*d) % (2*t*d)
    a += 2*t*d*((-u-v*a)*pow(v*2*t*d,-1,b) % b)
    require(u*v==n and t*t+d*d==2*n and gcd(N,H)==2 and gcd(a,H)==1,
            "template invariants")
    return Parameters(t,b,d,n,u,v,H,N,a)


@lru_cache(maxsize=4096, typed=True)
def progression(t,ell):
    require(integer(ell)>0 and ell%2, "positive odd divisor")
    P = parameters(t)
    b,d,u,v = P.b,P.d,P.u,P.v
    T = P.H*ell
    a = (P.N+P.alpha*ell**2)%T
    K = exact(a-P.N,ell)
    x = exact(u*ell+v*K,2*b)
    y = exact(v*K-u*ell,2*t*d)
    z = exact(t*t*y-x,P.n)
    gaps = (1,b*b,-t*t,-d*d)
    E = tuple(j-(g+1)//2 for j,g in zip((z+2*x,z,2*y,0),gaps))
    O = tuple(e+g for e,g in zip(E,gaps))
    D = (2*t*(t+1)+2*v*t*d,2*t*(t+1),2*v*b,0)*2
    return P,Line(E+O,D,a,T)


METHODS = ("prime","ordinary_square","reciprocal")


def construct(p,t,ell,s=1,method="reciprocal",target_sign=1):
    """Invalid parameters raise. Ineligible triples and collisions return None."""
    base(p)
    sign(s)
    sign(target_sign)
    require(method in METHODS, "unknown method")
    P,line = progression(t,ell)
    m = p if method=="prime" else p*p
    if method=="reciprocal":
        if (p*line.a-s)%line.T:
            return None
        L,K = p*ell, exact(s-p*P.N,ell)
        raw, value = line.homogenize(s,p)
    else:
        if (s*m-line.a)%line.T:
            return None
        L,K = ell, exact(s*m-P.N,ell)
        raw, value = line.raw(exact(s*m-line.a,line.T)), s*m
    require(value==s*m and (K-P.alpha*L)%P.H==0, "factor congruence")
    if len(set(raw))<8:
        return None
    word,shift = normalize(raw,value,target_sign*m)
    return dict(status="verified_word",method=method,base=dec(p),target=dec(target_sign*m),
                t=dec(t),ell=dec(ell),sign=s,L=dec(L),K=dec(K),shift=dec(shift),
                weight=8,degree=dec(word[-1]),word=list(map(dec,word)))


def square(p,t,ell,s=1,target_sign=1):
    return construct(p,t,ell,s,"reciprocal",target_sign)


def order(row):
    # Unsigned canonical decimals sort by length, then lexicographically.
    def key(x):
        return len(x),x
    return (key(row["degree"]),tuple(map(key,row["word"])),
            key(row["t"]),key(row["ell"]),-row["sign"])


@lru_cache(maxsize=64)
def grid(bits):
    return tuple((t,ell,line.a,line.T)
                 for t in range(7,bits+1,4) if allowed(t)
                 for ell in range(1,bits+1,2)
                 for _,line in (progression(t,ell),))


def search(p,method="reciprocal",target_sign=1):
    B = base(p).bit_length()
    sign(target_sign)
    require(method in METHODS, "unknown method")
    best = None
    collisions = hits = 0
    for t,ell,a,T in grid(B):
        if method=="reciprocal":
            z = p*a
        else:
            z = p if method=="prime" else p*p
        for s in (1,-1):
            if (z-s if method=="reciprocal" else s*z-a)%T:
                continue
            row = construct(p,t,ell,s,method,target_sign)
            if row is None:
                collisions += 1
            else:
                hits += 1
                if best is None or order(row)<order(best):
                    best = row
    if best is None:
        best = dict(status="budget_exhausted",method=method,base=dec(p),
                    target=dec(target_sign*(p if method=="prime" else p*p)))
    best.update(bits=B,trials=2*len(grid(B)),collisions=collisions,hits=hits)
    return best
