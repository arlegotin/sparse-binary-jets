"""Exact affine searches and collision tests. Parameters range over Z."""
from collections import defaultdict
from itertools import combinations, product as grid
from math import gcd, isqrt

from .construct import checked
from .core import Laurent, append, product
from .search import reconstruct

BENCHMARKS = (
    ((0,88,30,36,89,7,41,17), (0,118,76,42,112,6,90,28), 4003,5102),
    ((900,170,-48,60,901,121,121,-61), (0,2288,2618,2730)*2, 121739,2002))
FOUND = (207,10342,(47,55,105,37,93,79),(33,74,47,66))


def collisions(lines, absolute=False):
    bad = set()
    for (a,b), (c,d) in combinations(lines, 2):
        for sign in ((1,-1) if absolute else (1,)):
            num, den = sign*c-a, b-sign*d
            if den and num % den == 0:
                bad.add(num//den)
            if not den and not num:
                raise ValueError("permanent collision")
    return bad


def benchmark(index, k):
    base, slopes, m, d = BENCHMARKS[index]
    if index == 1 and k == 0:
        s = product([1,23,67*79])
    else:
        s = Laurent(tuple(a+k*b for a,b in zip(base,slopes))).public()
    return checked(s, (0,0,0,m+d*k), 8)


def divisors(n):
    n = abs(n)
    out = [1]
    d = 2
    while d*d <= n:
        if n % d == 0:
            power = d
            orig = out[:]
            while n % d == 0:
                out.extend(a*power for a in orig)
                n //= d
                power *= d
        d += 1
    if n > 1:
        out.extend(a*n for a in out[:])
    return out


def affine(limit=120):
    slopes = defaultdict(list)
    for p,q in combinations(range(1,limit+1), 2):
        slopes[p*p+q*q].append((p,q))
    for n,pairs in slopes.items():
        for (p,q),(r,s) in combinations(pairs,2):
            if gcd(p,q,r,s) > 1:
                continue
            g = gcd(p*q,r*s)
            a,b = r*s//g, p*q//g
            if (a*b) % 2 == 0:
                continue
            delta = n*(b*b-a*a)
            for l in divisors(delta):
                t = delta//l
                if (l-t) % 2:
                    continue
                w,z = (l+t)//2,(t-l)//2
                step = (b*(r*r-s*s)*z-a*(p*p-q*q)*w)//n
                if not step:
                    continue
                # Solve the four oddness congruences for the common dot product.
                h, period = 0,1
                for d,f in [(p,n+q*w),(q,n-p*w),(r,n+s*z),(s,n-r*z)]:
                    k = gcd(d*period,2*n)
                    if (f-d*h) % k:
                        break
                    mod = 2*n//k
                    h += period*((f-d*h)//k*pow(d*period//k,-1,mod) % mod)
                    period *= mod
                else:
                    x,y = (p*h-q*w)//n,(q*h+p*w)//n
                    u,v = (r*h-s*z)//n,(s*h+r*z)//n
                    m = (b*u*v-a*x*y)//2
                    if m%2 and gcd(m,step) == 1:
                        yield m, step, (a,x,y,b,u,v), (p,q,r,s)


def affine_bad(row):
    _,_,(a,x,y,b,u,v),(p,q,r,s) = row
    return (collisions([(a,0),(x,2*p),(y,2*q)], True) |
            collisions([(b,0),(u,2*r),(v,2*s)], True))


def instance(row, k):
    m,step,(a,x,y,b,u,v),(p,q,r,s) = row
    return checked(reconstruct((a,x+2*p*k,y+2*q*k),(b,u+2*r*k,v+2*s*k)),
                   (0,0,0,m+step*k), 8)


def squares(bound=9, speed=6):
    """Match norm polynomials, require the exact square coefficient identity."""
    buckets = defaultdict(list)
    odds = range(-bound,bound+1,2)
    for a,x,y in grid(odds, repeat=3):
        if len({abs(a),abs(x),abs(y)}) != 3:
            continue
        for p,q in combinations(range(1,speed+1),2):
            buckets[a*a+x*x+y*y, p*x+q*y, p*p+q*q].append((a,x,y,p,q))
    for group in buckets.values():
        for (a,x,y,p,q),(b,u,v,r,s) in grid(group, repeat=2):
            const, quad = (b*u*v-a*x*y)//2, 2*(b*r*s-a*p*q)
            if const <= 0 or quad <= 0:
                continue
            f,g = isqrt(const),isqrt(quad)
            middle = b*(u*s+v*r)-a*(x*q+y*p)
            if (f*f == const and g*g == quad and abs(middle) == 2*f*g
                    and gcd(f,g) == 1):
                yield f, g if middle > 0 else -g, (a,x,y,b,u,v), (p,q,r,s)


def split_parameters(t):
    """One primitive class for each admissible t, up to explicit collisions."""
    if t < 7 or t % 4 != 3 or gcd(t,15) > 1:
        raise ValueError("require t >=7, 3 mod 4, coprime to 15")
    b = (t*t+3)//4
    d = b-2
    n = (b*b+1)//2
    u, v = (t*t-2*t+5)//8, (t*t+2*t+5)//4
    m0 = n*(t*t-1)*(b*b-t*t)//4
    period = 2*b*t*d
    k = -u*pow(v,-1,b) % b
    k += b*((u-k*v)*pow(b*v,-1,t*d) % (t*d))
    k += period//2*(1-k%2)
    return (m0+k) % period, period, (b,d,n,u,v,m0)


def split_lines(t):
    a,step,(b,d,n,u,v,m0) = split_parameters(t)
    diff = (1,b*b,-t*t,-d*d)

    def even(m):
        k = m-m0
        x,y = (u+v*k)//(2*b), (v*k-u)//(2*t*d)
        z = (t*t*y-x)//n
        mid = (z+2*x,z,2*y,0)
        return tuple(j-(i-1)//2-1 for i,j in zip(diff,mid))

    e = even(a)
    both = e + tuple(i+j for i,j in zip(e,diff))
    slopes = tuple(i-j for i,j in zip(even(a+step),e))*2
    return both, slopes, a, step


def split(t, k):
    base, slopes, a, step = split_lines(t)
    s = Laurent(tuple(x+y*k for x,y in zip(base,slopes))).public()
    return checked(s, (0,0,0,a+step*k), 8)


def lookup(m):
    """Small proved classes and the supplied progressions, either sign."""
    for sign in (1,-1):
        a = sign*m
        if (a-207) % 10342 == 0:
            return append((), instance(FOUND, (a-207)//10342), sign<0)
        for i, (_,_,c,d) in enumerate(BENCHMARKS):
            if (a-c) % d == 0 and (i or a >= c):
                return append((), benchmark(i, (a-c)//d), sign<0)
        for t in (11,23,31,43):
            c,d,_ = split_parameters(t)
            if (a-c) % d == 0:
                try:
                    return append((), split(t,(a-c)//d), sign<0)
                except ValueError:
                    continue
    return None
