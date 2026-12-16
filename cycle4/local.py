"""Finite two-sign bound. All three local signs must be synchronized."""
from fractions import Fraction
from math import gcd,prod

from .core import exact,ratio,require
from .obstruction import prime
from .solver import parameters


def chi(x,q):
    a = pow(x,(q-1)//2,q)
    return -1 if a==q-1 else a


def local():
    used = set()
    rows = []
    missed = Fraction(1)
    t = 3
    while len(rows)<80:
        t += 4
        if t in used or gcd(t,15)!=1 or not prime(t):
            continue
        P = parameters(t)
        Q = t,P.b,P.d
        if len(set(Q))<3 or used.intersection(Q) or not all(map(prime,Q[1:])):
            continue
        used.update(Q)
        counts = []
        for q in Q:
            require(chi(-P.alpha*P.N,q)==1,"local sign hypothesis")
            c = (q-3)//2
            e = exact(q-6-2*chi(2,q)-chi(-1,q),4)
            counts.append([q,c,e])
        mass = 2*prod(Fraction(c,q-1) for q,c,_ in counts)-prod(
            Fraction(e,q-1) for q,_,e in counts)
        missed *= 1-mass
        rows.append(dict(t=t,counts=counts,mass=ratio(mass)))
    return dict(templates=rows,missed=ratio(missed),joint_lower=ratio(1-2*missed))
