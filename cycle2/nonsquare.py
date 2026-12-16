"""Finite local checks for the fixed nonsquare obstruction. See docs/patterns.md."""
from math import gcd,isqrt,prod

from .certificate import chi, prime
from .split import integer


def discriminant(h):
    a,b,c = map(integer,h)
    D = (a+b+c,a-b-c,b-a-c,c-a-b)
    delta = (c*c-a*a-b*b)**2-4*a*a*b*b
    if prod(D)!=delta:
        raise ArithmeticError("wrong pairing")
    if not all(d%2 for d in D) or (delta>=0 and isqrt(delta)**2==delta):
        raise ValueError("outside odd nonsquare case")
    return delta


def local(h,q):
    delta = discriminant(h)
    abc = prod(h)
    if gcd(abc,delta)!=1:
        raise ValueError("common factor branch")
    if (not prime(integer(q)) or q%(8*abs(abc))!=1 or chi(delta,q)!=-1):
        raise ValueError("unsuitable auxiliary prime")
    counts = {}
    for j in (1,2):
        for sig in (-1,1):
            # Literal enumeration for small diagnostic primes only.
            counts[j,sig] = sum(x%q!=0 and (sig*x**j-abc)%q==0
                                and (sig*x**j-abc)%(q*q)!=0 for x in range(q*q))
    return counts
