"""Finite local densities. No assumptions on infinitude of prime triples."""
from fractions import Fraction
from itertools import count
from math import gcd,isqrt,prod,lcm

from .panels import save
from .split import pattern, progression, construct


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def factors(n):
    d = 2
    while d*d<=n:
        if n%d==0:
            yield d
            while n%d==0:
                n //= d
        d += 1
    if n>1:
        yield n


def chi(x,q):
    r = pow(x,(q-1)//2,q)
    return r if r<=1 else -1


def counts(a,q):
    common = q-2-chi(-a.alpha*a.N,q)
    return common//2,(common-chi(a.alpha,q)-chi(a.N,q))//2


def direct(a,mod):
    outputs = {(a.N+a.alpha*x*x)%mod for x in range(mod) if gcd(x,mod)==1}
    return tuple(sum(pow(r,j,mod) in outputs for r in range(mod) if gcd(r,mod)==1)
                 for j in (1,2))


def mass(a):
    rows = [(q,counts(a,q)) for n in (a.t,a.b,a.d) for q in factors(n)]
    return tuple(prod(Fraction(c[i],q-1) for q,c in rows) for i in range(2))


def rational(x):
    return [str(x.numerator), str(x.denominator)]


def certificate(size=80):
    if type(size) is not int or size<1:
        raise ValueError("positive size required")
    rows,seen = [],set()
    f,g = Fraction(1),Fraction(1)
    checkpoints = {}
    for t in count(7,4):
        if gcd(t,15)!=1 or not prime(t):
            continue
        a = pattern(t)
        qs = (t,a.b,a.d)
        if len(set(qs))!=3 or seen.intersection(qs) or not prime(a.b) or not prime(a.d):
            continue
        seen.update(qs)
        rho = mass(a)
        f *= 1-rho[0]
        g *= 1-rho[1]
        rows.append(dict(t=t,H=str(a.H),N=str(a.N),alpha=str(a.alpha),
                         primes=list(qs),counts=[list(counts(a,q)) for q in qs],
                         rho=list(map(rational,rho))))
        if len(rows) in (1,10,40,size):
            checkpoints[str(len(rows))] = dict(t=t,f1=rational(f),f2=rational(g))
        if len(rows)==size:
            break
    bound = 1-f-g
    if size==80 and bound<=Fraction(99994,100000):
        raise ArithmeticError("finite threshold failed")
    return dict(schema=1,status="local_eligibility",rows=rows,checkpoints=checkpoints,
                lower_bound=rational(bound))


def examples():
    p = 599983
    if not prime(p):
        raise ArithmeticError("prime")
    rows = []
    for j,L,K,s in ((1,53,9011,1),(2,31,-11612249119,-1)):
        h = construct(p**j,7,L,K,s)
        rows.append(dict(h,p=str(p),j=j,method="explicit",budget={"pairs":1},
                         family=progression(7,L)))
    H = lcm(*(int(h["family"]["step"]) for h in rows))
    return dict(rows=rows,modulus=str(H),old_gcd=str(gcd(H,102272038)),
                nonunit=construct(5927,7,7,-16639),collision=progression(7,1))


def generate(out,size=80):
    cert = certificate(size)
    save(out/"templates.json",cert)
    save(out/"examples.json",examples())
    return float(Fraction(*map(int,cert["lower_bound"])))
