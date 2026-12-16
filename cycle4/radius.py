"""Literal positive degree caps for matched square words in prime density."""
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt,lcm,prod

from .core import dec,exact,integer,ratio,require,sign
from .lines import Line


FIRST = Fraction(14524538,85943)
EPS = Fraction(1,10**12)
CAPS = (169,FIRST-EPS,FIRST,FIRST+EPS,Fraction(84501,500),170,171)


class Incomplete(RuntimeError):
    """Stop before reporting any partial density."""


def roots(R):
    """B,D,C are the three largest odd roots in decreasing order."""
    for B in range(7,isqrt(R)+1,2):
        for D in range(3,B,2):
            for C in range(3,D,2):
                aa = C*C+D*D-B*B
                if aa <= 0:
                    continue
                A = isqrt(aa)
                q = (A,B,C,D)
                if A*A==aa and all(gcd(x,y)==1 for x,y in combinations(q,2)):
                    yield q


@dataclass(frozen=True)
class Split:
    roots: tuple
    delta: tuple
    H: int
    N: int
    n: int
    u: int
    v: int
    alpha: int


def split(q):
    A,B,C,D = q
    require(all(integer(i)>0 and i%2 for i in q) and A<C<D<B and
            A*A+B*B==C*C+D*D and all(gcd(x,y)==1 for x,y in combinations(q,2)),
            "primitive split roots")
    n = (A*A+B*B)//2
    N = exact(n*(C*C-A*A)*(B*B-C*C),4)
    H = 2*prod(q)
    u,v = gcd(n,B*C-A*D),gcd(n,B*C+A*D)
    a = -u*pow(v,-1,A*B) % (A*B)
    a += A*B*((u-a*v)*pow(A*B*v,-1,C*D) % (C*D))
    a += (1-a%2)*(H//2)
    require(u*v==n and gcd(a,H)==1 and N%90==0, "factor invariants")
    return Split(q,(A*A,B*B,-C*C,-D*D),H,N,n,u,v,a)


def raw(P,p,w,s,swap,h):
    require(integer(p)>0 and p%2 and integer(w)>0 and w%2 and type(swap) is bool,
            "positive odd base and divisor, binary orientation")
    sign(s)
    sign(h)
    A,B,C,D = P.roots
    L,K = h*p*w,h*exact(s-p*P.N,w)
    if swap:
        L,K = K,L
    require((K-P.alpha*L)%P.H==0, "full congruence")
    x = exact(P.u*L+P.v*K,2*A*B)
    y = exact(P.v*K-P.u*L,2*C*D)
    z = exact(C*C*y-A*A*x,P.n)
    mids = z+2*x,z,2*y,0
    E = tuple(j-p*((g+1)//2) for j,g in zip(mids,P.delta))
    return E+tuple(e+p*g for e,g in zip(E,P.delta))


def limiting(P,w,swap):
    """Span of the slopes. Clear the common denominator 2 ABCD n w.
    Reversing all midpoints negates and exchanges paired endpoints
    up to a common translation, hence preserves span.
    """
    A,B,C,D = P.roots
    L,K = w*w,-P.N
    if swap:
        L,K = K,L
    x = (P.u*L+P.v*K)*C*D
    y = (P.v*K-P.u*L)*A*B
    z = C*C*y-A*A*x
    m = (z+2*P.n*x,z,2*P.n*y,0)
    den = P.H*P.n*w
    r = tuple(abs(g)*(den//2) for g in P.delta)
    return Fraction(max(t+a for t,a in zip(m,r))-min(t-a for t,a in zip(m,r)),den)


def envelope(line,target_sign=1):
    """Return eventual degree slope and constant in k, plus a safe starting k."""
    pairs = sorted(zip(line.d,line.c))
    l,b = pairs[0]
    g,c = pairs[-1]
    k0 = max([0]+[1+abs(j-i)//(y-x) for (x,i),(y,j) in combinations(pairs,2) if y>x])
    return g-l,c-b+(b+int(line.tau!=sign(target_sign)))%2,k0


def oriented(P,w,swap,s,h):
    beta = pow(P.alpha,-1,P.H) if swap else P.alpha
    u = P.N+beta*w*w
    T = P.H*w
    if gcd(u,T)>1:
        return None
    a = s*pow(u,-1,T)%T
    c = raw(P,a,w,s,swap,h)
    d = tuple(j-i for i,j in zip(c,raw(P,a+T,w,s,swap,h)))
    if len(set(zip(c,d)))<8:
        return None
    return Line(c,d,a,T,2,s)


@lru_cache(maxsize=32)
def _slopes(P,wmax):
    return tuple((w,swap,limiting(P,w,swap))
                 for swap in (False,True) for w in range(1,wmax+1,2))


def rows(r,target_sign=1,budget=None):
    """Enumerate through the cap slope, including eventual offset failures."""
    sign(target_sign)
    require(type(r) in (int,Fraction) and r>=0, "nonnegative exact radius")
    if budget is not None:
        require(integer(budget)>0, "positive integer work budget")
    R = int(r)
    spent = 0
    for q in roots(R):
        P = split(q)
        spent += 2*((R*R+1)//2)
        if budget is not None and spent>budget:
            raise Incomplete("split orientation budget")
        for w,swap,slope in _slopes(P,R*R):
            if slope>r:
                continue
            for s in (1,-1):
                for h in (1,-1):
                    line = oriented(P,w,swap,s,h)
                    if line is None:
                        continue
                    a,T = line.a,line.T
                    j,b,k0 = envelope(line,target_sign)
                    require(j==slope*T, "inconsistent slope")
                    if j!=r*T:
                        k0 = max(k0,1+abs(b-r*a)//abs(j-r*T))
                    yield dict(roots=list(q),ell=w,swap=swap,sign=s,h=h,
                               a=dec(a),mod=dec(T),slope=ratio(slope),
                               offset=ratio(b-a*slope),k0=dec(k0),
                               accepted=(j,b)<=(r*T,r*a))


def combine(a,m,b,n):
    """Generalized CRT, with the canonical representative."""
    g = gcd(m,n)
    if (b-a)%g:
        return None
    k = (b-a)//g*pow(m//g,-1,n//g)%(n//g)
    return a+m*k,lcm(m,n)


@lru_cache(maxsize=4096)
def factors(n):
    d = 2
    out = []
    while d*d<=n:
        if n%d==0:
            power = 1
            while n%d==0:
                n //= d
                power *= d
            out.append((d,power))
        d += 1+(d%2)
    if n>1:
        out.append((n,n))
    return tuple(out)


def mass(classes,budget=None):
    """Merged inclusion-exclusion. Only factor original moduli."""
    weights = {}
    phi = {1:1}
    work = 0
    for a,m in sorted(set(classes),key=lambda x:(x[1],x[0])):
        require(0<=a<m and gcd(a,m)==1, "reduced residue")
        primes = factors(m)
        phi[m] = prod(u-u//p for p,u in primes)
        delta = defaultdict(int)
        delta[a,m] = 1
        work += len(weights)
        if budget is not None and work>budget:
            raise Incomplete("CRT intersection budget")
        for (b,n),weight in weights.items():
            joint = combine(b,n,a,m)
            if joint is not None:
                delta[joint] -= weight
                if joint[1] not in phi:
                    # phi(m)phi(n) = phi(lcm)phi(gcd)
                    g = gcd(n,m)
                    phi[joint[1]] = phi[m]*phi[n]//prod(
                        gcd(g,u)//p*(p-1) for p,u in primes if g%p==0)
        for key,v in delta.items():
            weights[key] = weights.get(key,0)+v
            if weights[key]==0:
                del weights[key]
    return sum((Fraction(w,phi[m]) for (_,m),w in weights.items()),Fraction())


def density(r,target_sign=1,budget=None):
    require(type(r) in (int,Fraction) and r>=0, "nonnegative exact radius")
    if budget is not None:
        require(integer(budget)>0, "positive integer work budget")
    if budget is not None and r>=169 and int(r)**2>budget:
        raise Incomplete("radius exceeds split enumeration budget")
    r = Fraction(r)
    records = list(rows(r,target_sign,budget))
    def classes(all_offsets):
        return sorted({(int(i["a"]),int(i["mod"])) for i in records
                       if all_offsets or i["accepted"]})
    literal,weak = classes(False),classes(True)
    return dict(radius=ratio(r),target_sign=target_sign,
                status="exact_density",scope="matched square, relative prime density",
                classes=[[dec(a),dec(m)] for a,m in literal],oriented=records,
                density=ratio(mass(literal,budget)),weak_cdf=ratio(mass(weak,budget)))
