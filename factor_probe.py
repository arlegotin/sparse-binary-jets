"""Supplement to F6. Factor a shifted cubic coefficient or fix a divisor."""
from math import gcd, isqrt
from jets.core import Laurent, powers
from jets.families import collisions, divisors, split_parameters
from jets.records import prime_targets


def positions(t, ell, k):
    _,_,(b,d,n,u,v,m0) = split_parameters(t)
    if ell*k%2 != 1 or (v*k+u*ell)%b or (v*k-u*ell)%(t*d):
        raise ValueError("outside the two congruences")
    x,y = (u*ell+v*k)//(2*b), (v*k-u*ell)//(2*t*d)
    if (t*t*y-x)%n:
        raise ArithmeticError("nonintegral midpoint")
    z = (t*t*y-x)//n
    diff = (1,b*b,-t*t,-d*d)
    even = tuple(j-(i-1)//2-1 for i,j in zip(diff,(z+2*x,z,2*y,0)))
    return even+tuple(i+j for i,j in zip(even,diff))


def family(t, ell):
    a,h,(_,_,_,_,_,m0) = split_parameters(t)
    step = h*ell
    first = (m0+ell*ell*(a-m0))%step
    k = (first-m0)//ell
    base = positions(t,ell,k)
    slopes = [b-a for a,b in zip(base,positions(t,ell,k+h))]
    bad = collisions(list(zip(base,slopes)))
    for i in set(range(4+len(bad)))-bad:
        s = Laurent(positions(t,ell,k+i*h)).public()
        if powers(s)!=(0,0,0,first+i*step):
            raise ArithmeticError("interpolation failed")
    return first,step,bad,base,slopes


def factors(t, m):
    a,h,(_,_,_,_,_,m0) = split_parameters(t)
    for ell in divisors(m-m0):
        k = (m-m0)//ell
        if (k-ell*(a-m0))%h:
            continue
        data = positions(t,ell,k)
        if len(set(data))!=8:
            continue
        s = Laurent(data).public()
        if powers(s)!=(0,0,0,m):
            raise ArithmeticError("wrong jet")
        yield s


def restricted_obstruction():
    """Necessary local conditions for ANY solution with these paired differences."""
    mod = 7*11*31*43
    for t,q in zip((7,11,23,31,43),(11,11,7,31,43)):
        _,_,(b,d,n,_,_,m0) = split_parameters(t)
        possible = {((b*x)**2-(t*d*y)**2)%q for x in range(q) for y in range(q)}
        if any(n*(sign*829-m0)%q in possible for sign in (-1,1)):
            raise ArithmeticError("local obstruction")
    if powers([0,97,143,294,742,857,1013,1074]) != (0,0,0,829):
        raise ArithmeticError("unrestricted witness")
    p = 652797589
    if (p%mod!=829 or p%10342!=207 or gcd(p,mod*10342)!=1
            or any(p%i==0 for i in range(2,isqrt(p)+1))):
        raise ArithmeticError("overlap progression")
    print("five fixed difference patterns exclude both signs of 829 modulo",mod)


def main():
    restricted_obstruction()
    first,step,bad,base,slopes = family(7,29)
    print(first, step, "collision parameters", sorted(bad), base, slopes)
    if (first,step)!=(30963,58058) or 1515**2%step != first or gcd(first,step)!=1:
        raise ArithmeticError("residue")
    p,mod = 42363935,102272038
    if (gcd(p,mod)!=1 or mod%19778 or mod%10342 or p%19778!=19237
            or p*p%10342!=207):
        raise ArithmeticError("simultaneous class")
    print("simultaneous prime and square class",p,mod)
    for t in (7,11,23,31,43):
        inputs = [m for m in prime_targets() if abs(m) not in (1,15)]
        print(t,len(inputs),"signed targets, hits",sum(bool(list(factors(t,m))) for m in inputs))


if __name__=="__main__":
    main()
