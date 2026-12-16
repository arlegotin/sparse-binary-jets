"""Exact F6/F7 algebra. Signed targets refer to the final, translated word."""
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt

from jets.core import integer, jet, powers, word


def exact(a,b):
    q,r = divmod(a,b)
    if r:
        raise ValueError("nonintegral quotient")
    return q


@dataclass(frozen=True)
class Pattern:
    t: int
    b: int
    d: int
    n: int
    u: int
    v: int
    H: int
    N: int
    alpha: int


@lru_cache(maxsize=256,typed=True)
def pattern(t):
    if integer(t)<7 or t%4!=3 or gcd(t,15)!=1:
        raise ValueError("inadmissible template")
    b,d = exact(t*t+3,4), exact(t*t-5,4)
    n = exact(1+b*b,2)
    u,v = exact(t*t-2*t+5,8), exact(t*t+2*t+5,4)
    F = b*t*d
    N = exact(n*(t*t-1)*(b*b-t*t),4)
    # First fix the residue mod 2td, then solve the remaining equation mod b.
    r = u*pow(v,-1,2*t*d) % (2*t*d)
    alpha = r+2*t*d*((-u-r*v)*pow(2*t*d*v,-1,b)%b)
    if (u*v!=n or 1+b*b!=t*t+d*d or F*u*v%2!=1 or gcd(F,30)!=1
            or any(gcd(i,j)!=1 for i,j in combinations((b,t,d),2))
            or gcd(N,F)!=1 or N%2 or gcd(alpha,2*F)!=1
            or (v*alpha+u)%b or (v*alpha-u)%(t*d)):
        raise ArithmeticError("template identity")
    return Pattern(t,b,d,n,u,v,2*F,N,alpha)


def raw(a,L,K):
    if integer(L)<1 or integer(K)*L%2!=1 or (K-a.alpha*L)%a.H:
        raise ValueError("outside the divisor class")
    x = exact(a.u*L+a.v*K,2*a.b)
    y = exact(a.v*K-a.u*L,2*a.t*a.d)
    z = exact(a.t*a.t*y-x,a.n)
    D = (1,a.b*a.b,-a.t*a.t,-a.d*a.d)
    M = (z+2*x,z,2*y,0)
    E = tuple(j-exact(i+1,2) for i,j in zip(D,M))
    O = tuple(i+j for i,j in zip(E,D))
    if any(k%2 for k in E) or any(k%2!=1 for k in O):
        raise ArithmeticError("parity")
    return E+O


def moments(s):
    s = word(s)
    if len(s)!=8:
        raise ValueError("expected eight positions")
    return tuple(sum((2*(k%2)-1)*k**j for k in s) for j in range(4))


def construct(m,t,L,K,sigma=1):
    if integer(m)%2!=1 or integer(sigma) not in (-1,1):
        raise ValueError("expected odd target and sign")
    a = pattern(t)
    if a.N+integer(L)*integer(K)!=sigma*m:
        raise ValueError("wrong shifted product")
    xs = raw(a,L,K)
    if len(set(xs))!=8:
        raise ValueError("collision")
    shift = -min(xs)
    shift += (int(sigma<0)-shift)%2
    s = word(k+shift for k in xs)
    if (moments(s)!=(0,0,0,6*m) or powers(s)!=(0,0,0,m) or jet(s)!=(0,0,0,m)):
        raise ArithmeticError("failed reconstruction")
    return dict(m=str(m),t=t,H=str(a.H),N=str(a.N),alpha=str(a.alpha),
                L=str(L),K=str(K),sigma=sigma,translation=str(shift),
                support=list(map(str,s)),weight=8,degree=str(s[-1]),
                status="minimum_weight",proof="D1")


def order(hit):
    return (int(hit["degree"]),tuple(map(int,hit["support"])),hit["t"],
            int(hit["L"]),hit["sigma"])


def progression(t,L):
    a = pattern(t)
    if integer(L)<1 or L%2!=1:
        raise ValueError("positive odd divisor required")
    h = a.H*L
    first = (a.N+a.alpha*L**2)%h
    k = exact(first-a.N,L)
    base = raw(a,L,k)
    slopes = tuple(y-x for x,y in zip(base,raw(a,L,k+a.H)))
    bad = set()
    for i,j in combinations(range(8),2):
        if i//4 != j//4:
            continue
        num,den = base[j]-base[i],slopes[i]-slopes[j]
        if not den:
            raise ArithmeticError("equal slopes")
        if num%den==0:
            bad.add(num//den)
    return dict(t=t,L=str(L),first=str(first),step=str(h),base=list(map(str,base)),
                slopes=list(map(str,slopes)),collisions=list(map(str,sorted(bad))))


def proof(m):
    """The unbounded bit-budget algorithm. No primality or table calls."""
    B = abs(integer(m)).bit_length()
    return _grid(m,"proof",B,B)


def power_search(m):
    """Separate, more expensive algorithm for the degree theorem."""
    B = abs(integer(m)).bit_length()
    return _grid(m,"power",B,isqrt(isqrt(abs(m))))


def _grid(m,method,B,bound):
    if m%2!=1:
        raise ValueError("odd m required")
    best = None
    stats = dict(templates=0,trials=0,nondivisor=0,wrong_class=0,collisions=0,hits=0,unit_hits=0)
    sigma = 1 if m>0 else -1
    for t in range(7,B+1,4):
        if gcd(t,15)!=1:
            continue
        a = pattern(t)
        stats["templates"] += 1
        for L in range(1,bound+1,2):
            stats["trials"] += 1
            K,r = divmod(abs(m)-a.N,L)
            if r:
                stats["nondivisor"] += 1
                continue
            if (K-a.alpha*L)%a.H:
                stats["wrong_class"] += 1
                continue
            try:
                entry = construct(m,t,L,K,sigma)
            except ValueError as exc:
                if str(exc)!="collision":
                    raise
                stats["collisions"] += 1
                continue
            stats["hits"] += 1
            stats["unit_hits"] += int(gcd(L,a.H)==1)
            if best is None or order(entry)<order(best):
                best = entry
    return dict(method=method,budget=dict(t_max=B,L_max=bound),stats=stats,
                status="minimum_weight" if best else "attempted_without_hit",best=best)
