"""Directed bounds for the tilted measure and a complete small progression."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product,combinations
from math import gcd,isqrt,prod

from .core import exact,require,ratio
from .radius import density


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def ceiling_root(a,b,k):
    lo,hi = 0,1
    while hi**k*b<a:
        hi *= 2
    while hi-lo>1:
        m = (lo+hi)//2
        if m**k*b<a:
            lo = m
        else:
            hi = m
    return hi


def bounded_roots():
    for C in range(7,1001,2):
        if gcd(C,30)>1:
            continue
        for A in range(1,C,2):
            if gcd(A,30*C)>1:
                continue
            g = (C*C-A*A)//4
            for x in range(1,C//4+1):
                if x*(x+C)>=g:
                    break
                if g%x:
                    continue
                D = g//x-x
                B = D+2*x
                if gcd(B*D,30*A*C)==1 and gcd(B,D)==1:
                    yield A,B,C,D


def exp_bounds(x):
    """Enclose exp for 0 < x < 8 by 31 terms and a geometric tail."""
    require(0<x<8,"exp range")
    term = total = Q(1)
    for i in range(1,31):
        term *= Q(x,i)
        total += term
    return total,total+term*x/(31-x)


def analytic():
    t = Q(12,11)
    b = Q(23,25)
    lo,hi = Q(6906,1000),Q(6907,1000)
    require(exp_bounds(lo)[1]<999<exp_bounds(hi)[0], "log 999")
    require(exp_bounds(Q(58,10))[1]<343 and exp_bounds(Q(6))[0]>343
            and exp_bounds(Q(7,10))[0]>2,
            "log 343 and log 2")
    # log 2 < 0.7 is enough only with the small factorial boundary term checked.
    require(11*Q(7,10)/2+Q(7,343)<Q(39,10), "logarithmic derivative")
    euler = Q(4,15)*(1+Q(5,29))*exp_bounds(Q(1,6)+1+Q(39,58))[1]
    require(euler<Q(197,100), "Euler estimate")
    def gain(q):
        return q*Q(q-1,q)**50
    require(gain(19)>1 and gain(344)>t**50 and
            prod(map(gain,(7,11,13,17)))>Q(4,5)**50, "tilted totient")
    a,c,d = Q(7065,1000),Q(1741,10**6),Q(824,100)
    require(6**12<a**11 and Q(1,999**23)<c**25 and hi**12<d**11,
            "fractional powers")
    require(b>(t+1)/lo, "integral convergence")
    tail = Q(5,8)*a*c*d*(1/(b-t/lo)+hi/(2*(b-(t+1)/lo)))
    require(tail<Q(44,100), "analytic tail")
    return ratio(tail)


@lru_cache(maxsize=1)
def barrier():
    W = [ceiling_root((21*j)**12,5**12,11) for j in range(1,11)]
    V = [ceiling_root(100**50*2**k,1,50) for k in range(1,61)]
    bins = Counter()
    for A,B,C,D in bounded_roots():
        F = A*B*C*D
        w = W[C.bit_length()-1]
        v = V[F.bit_length()-1]
        bins[C,"count"] += 1
        bins[C,"units"] += (10**12*w*v+20*F-1)//(20*F)
    rows = [[c,bins[c,"count"],bins[c,"units"]]
            for c in range(7,1001,2) if bins[c,"count"]]
    total = sum(v for _,_,v in rows)
    require(total<263*10**9, "finite sum")
    return dict(through=1000,W=W,V=V,bins=rows,count=sum(n for _,n,_ in rows),
                units=total,scale=10**12,tail_upper=analytic())


def small():
    """Both signs, using N=-1 after a simultaneous gap reversal if necessary."""
    a,m = 254,3025
    require(gcd(a,m)==1, "reduced")
    counts = Counter()
    for gaps in product((-3,-1,1,3),repeat=4):
        if sum(gaps):
            continue
        if any(gcd(i,j)>1 for i,j in combinations(gaps,2)):
            counts["only_3_possible"] += 1
        elif prod(gaps)==1:
            counts["all_one_collision"] += 1
        else:
            N = exact(sum(i**3 for i in gaps),24)
            require(prod(gaps)==-3 and abs(N)==1, "gap classification")
            counts["inert"] += 1
    local = []
    for s,q in ((1,5),(-1,11)):
        require(prime(q) and m%(q*q)==0 and pow(-3,(q-1)//2,q)==q-1,
                "inert prime")
        require((s+a)%q==0 and (s+a)%(q*q)!=0, "valuation one")
        local.append(dict(sign=s,N=-1,q=q,residue=a%(q*q)))
    return dict(radius=3,status="restricted_obstruction",scope="all matched words",
                residue=a,mod=m,ordered=dict(counts),inert=local)


def split_only():
    rows = density(170)["classes"]
    residues = sorted({int(a)%2002 for a,m in rows if int(m)%2002==0})
    require(all(int(m)%2002==0 for _,m in rows) and 1 not in residues,"split projection")
    return dict(radius=170,status="restricted_obstruction",scope="eventual split classes only",
                residue=1,mod=2002,projected=residues)
