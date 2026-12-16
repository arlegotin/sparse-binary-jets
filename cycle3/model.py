"""Arbitrary precision reference arithmetic for the kernel, words and box search."""
from dataclasses import dataclass
from math import comb,gcd,isqrt,prod
from itertools import product
from decimal import Decimal
import re


class Limit(Exception):
    """Deterministic budget was exhausted before a decision."""


def integer(x):
    if type(x) is not int:
        raise ValueError("integer required")
    return x


def parse(s):
    if type(s) is not str or not re.fullmatch("0|-?[1-9][0-9]*",s):
        raise ValueError("canonical signed decimal required")
    return int(Decimal(s))


def decimal(n):
    return format(Decimal(integer(n)),"f")


def odd(m):
    if not integer(m)%2:
        raise ValueError("an odd cubic target is required, zero has the empty optimum")
    return m


def validate(s,m):
    odd(m)
    if len(s)!=8 or any(integer(k)<0 for k in s) or any(x>=y for x,y in zip(s,s[1:])):
        raise ValueError("eight increasing nonnegative exponents required")
    if tuple(sum((1-2*((k-j)%2))*comb(k,j) for k in s) for j in range(4))!=(0,0,0,m):
        raise ValueError("wrong Taylor data")
    return tuple(s)


def reflect(s):
    R = s[-1]+s[-1]%2
    return tuple(R-x for x in reversed(s))


def sharp(s,m):
    return 37*(s[-1]+s[-1]%2)**3<=1310**3*abs(m)


def cap(m):
    n = 1310**3*abs(odd(m))//37
    lo,hi = 0,1<<((n.bit_length()+2)//3)
    while hi-lo>1:
        k = (lo+hi)//2
        if k**3<=n:
            lo=k
        else:
            hi=k
    return lo


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def cross(u,v):
    a,b,c=u
    x,y,z=v
    return b*z-c*y,c*x-a*z,a*y-b*x


def lin(u,v,x=1,y=1):
    return tuple(x*a+y*b for a,b in zip(u,v,strict=True))


def Q(h,z):
    a,b,c=h
    x,y,w=z
    return a*y*w+b*x*w+c*x*y


def delta(h):
    a,b,c=h
    return (c*c-(a+b)**2)*(c*c-(a-b)**2)


def eligible(h,indefinite=False):
    a,b,c=map(integer,h)
    D=delta(h)
    return (1<=a<=b<=c and (a+b+c)%2==1 and gcd(a*b*c,D)==1
            and (not indefinite or (a+b<c and isqrt(D)**2!=D)))


def patterns(H,indefinite=False):
    if integer(H)<1:
        raise ValueError("positive height required")
    for c in range(1,H+1):
        for b in range(1,c+1):
            for a in range(1,b+1):
                h=(a,b,c)
                if eligible(h,indefinite):
                    yield h


def gauss(u,v):
    while True:
        if dot(u,u)>dot(v,v):
            u,v=v,u
        a,b = dot(u,v),dot(u,u)
        if 2*abs(a)<=b:
            return u,v
        k = (2*abs(a)+b)//(2*b)
        v = lin(v,u,1,-k if a>0 else k)


def basis(h,short=False):
    if not eligible(h):
        raise ValueError("outside primitive pattern family")
    a,b,c=h
    g=gcd(a,b)
    i=c*pow(a//g,-1,b//g)%(b//g)
    u,v=(b//g,-a//g,0),(i,(c*g-a*i)//b,-g)
    if short:
        u,v=gauss(u,v)
        if abs(Q(h,u))<abs(Q(h,v)):
            u,v=v,u
    if cross(u,v)!=h and (not short or cross(v,u)!=h):
        raise ArithmeticError("lattice index")
    return u,v


def form(h,u,v):
    A,C=Q(h,u),Q(h,v)
    B=Q(h,lin(u,v))-A-C
    if B*B-4*A*C!=delta(h) or gcd(A,B,C)!=1:
        raise ArithmeticError("discriminant or content")
    return A,B,C


def parity(h,u,v):
    pairs=[(x,y) for x,y in product(range(2),repeat=2)
           if all((t+r)%2 for t,r in zip(lin(u,v,x,y),h))]
    if len(pairs)!=1:
        raise ArithmeticError("parity")
    return pairs[0]


def offsets(x):
    a,b,c=x
    return a+b+c,a-b-c,b-a-c,c-a-b


def reconstruct(h,z,sig,m):
    if integer(sig) not in (-1,1) or dot(h,z)!=0 or Q(h,z)!=sig*m-prod(h):
        raise ArithmeticError("representation")
    x,y=lin(z,h,1,-sig),lin(z,h,1,sig)
    if not all(t%2 for t in x+y) or dot(x,x)!=dot(y,y) or prod(y)-prod(x)!=2*m:
        raise ArithmeticError("triple identity")
    if any(len({abs(i) for i in triple})<3 for triple in (x,y)):
        return None
    w=offsets(x)+offsets(y)
    t=-min(w)
    t+=(-t-sum(x))%4
    if any((t+k)%4!=2*(i//4) for i,k in enumerate(w)):
        raise ArithmeticError("parity")
    return validate(sorted((t+k)//2 for k in w),m)


def box(m,h,scale,*,orient=True):
    """Unfiltered stream for a single pattern. Include collisions as None."""
    odd(m)
    if integer(scale)<1:
        raise ValueError("positive multiplier")
    u,v=basis(h,True)
    A,B,C=form(h,u,v)
    if not A:
        return
    D=delta(h)
    x0,y0=parity(h,u,v)
    for sig in (1,-1):
        n=sig*m-prod(h)
        t=4*A*n
        if D<0 and t<0:
            continue
        ymax=isqrt(t//-D) if D<0 else scale*(1+isqrt(abs(n)//h[2]**2))
        for y in range(y0,ymax+1,2):
            rad=D*y*y+t
            if rad<0:
                continue
            root=isqrt(rad)
            if root*root!=rad:
                continue
            for r in ((root,-root) if root else (0,)):
                x,rem=divmod(r-B*y,2*A)
                if rem or x%2!=x0:
                    continue
                for direction in ((1,-1) if orient else (1,)):
                    z=lin(u,v,direction*x,direction*y)
                    yield reconstruct(h,z,sig,m),sig,z


def bounded(m,H=64,scale=3,degree=None,*,best=False,max_steps=5000000):
    """Reference query with a deterministic cap on potential y slots."""
    odd(m)
    if integer(scale)<1 or (degree is not None and integer(degree)<0):
        raise ValueError("invalid box or cap")
    stats=dict(patterns=0,y_bound=0,collisions=0,candidates=0,over=0)
    winner=None
    for h in patterns(H):
        D=delta(h)
        a=abs(form(h,*basis(h,True))[0])
        maxn=abs(m)+prod(h)
        ymax=isqrt(4*a*maxn//-D) if D<0 else scale*(1+isqrt(maxn//h[2]**2))
        stats["y_bound"]+=ymax+2
        if stats["y_bound"]>max_steps:
            stats["cutoff"]="y_bound"
            break
        stats["patterns"]+=1
        for s,sig,z in box(m,h,scale):
            if s is None:
                stats["collisions"]+=1
                continue
            stats["candidates"]+=1
            stats["over"]+=degree is not None and s[-1]>degree
            key=(s[-1],s,h,sig)
            if winner is None or key<winner:
                winner=key
            if not best and (degree is None or s[-1]<=degree):
                return winner,stats
    return winner,stats
