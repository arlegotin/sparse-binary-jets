"""Exact degree inside a finite menu of primitive indefinite nonsquare forms."""
from collections import Counter
from functools import lru_cache
from math import gcd,isqrt,prod

from .model import (basis,delta,dot,eligible,integer,lin,odd,patterns,reconstruct)
from .orbit import (cycle,divisors,inverse,mul,reduce_form,reject,roots,
                    transform,value)


def smallest_unit(D):
    """Minimize s>0 in r^2 - D*s^2 = 4 by regular convergents of sqrt(D)."""
    root=isqrt(D)
    if D<=16 or root*root==D:
        raise ValueError("outside unit algorithm range")
    a,b,k=0,1,root
    p,q,P,Q=0,1,1,0
    best=None
    while True:
        p,P=P,p+k*P
        q,Q=Q,q+k*Q
        if best and Q>=best[1]:
            return best
        gap=P*P-D*Q*Q
        if gap==4:
            return P,Q
        if gap==1:
            best=2*P,2*Q
        a=k*b-a
        b,rem=divmod(D-a*a,b)
        if rem or b<1:
            raise ArithmeticError("continued fraction")
        k=(root+a)//b


@lru_cache(maxsize=2048)
def generator(f):
    A,B,C=f
    D=B*B-4*A*C
    r,s=smallest_unit(D)
    T=((r-B*s)//2,-C*s,A*s,(r+B*s)//2)
    inverse(T)
    if transform(f,T)!=f or r*r-D*s*s!=4:
        raise ArithmeticError("stabilizer")
    return T


def representatives(n,h,stats):
    """Yield a point in every proper representation orbit, without sign merging."""
    D=delta(h)
    f,path,_=cycle(h)
    stats["cycles"]+=1
    stats["factorizations"]+=1
    for g,t,factors in divisors(n):
        stats["g"]+=1
        for b in roots(D,factors):
            stats["roots"]+=1
            c,rem=divmod(b*b-D,4*t)
            if rem:
                raise ArithmeticError("form from root")
            if gcd(t,b,c)!=1:
                stats["nonprimitive"]+=1
                continue
            G=t,b,c
            target,V=reduce_form(G,isqrt(D))
            if target not in path:
                continue
            stats["equivalent"]+=1
            W=mul(path[target],inverse(V))
            inverse(W)
            point=g*W[0],g*W[2]
            if transform(f,W)!=G or value(f,*point)!=n:
                raise ArithmeticError("orbit representative")
            yield point,generator(f)


def apply(T,p):
    a,b,c,d=T
    x,y=p
    return a*x+b*y,c*x+d*y


def near_points(h,point,T,cap,stats):
    """Shrink a strictly convex squared norm, then walk both tails."""
    u,v=basis(h)
    def norm(p):
        z=lin(u,v,*p)
        return dot(z,z)
    steps=T,inverse(T)
    while True:
        other=min((apply(t,point) for t in steps),key=norm)
        if norm(other)>=norm(point):
            break
        stats["descent"]+=1
        point=other
    for direction,t in enumerate(steps):
        p=point if direction==0 else apply(t,point)
        while cap() is None or norm(p)<=3*cap()**2:
            stats["iterates"]+=1
            for sign in (1,-1):
                yield lin(u,v,sign*p[0],sign*p[1])
            p=apply(t,p)
        stats["tails"]+=1


def minimize(m,H=40,filters=True,selected=None):
    """Return the least degree and lexicographic support within the named family."""
    odd(m)
    if not 1<=integer(H)<=256:
        raise ValueError("height 1 to 256")
    stats=Counter()
    best=None

    def cap():
        return best[0] if best else None

    def consider(h,sig,z):
        nonlocal best
        s=reconstruct(h,z,sig,m)
        if s is None:
            stats["collisions"]+=1
            return
        stats["candidates"]+=1
        key=(s[-1],s,h,sig)
        if best is None or key<best:
            best=key

    for h in (patterns(H,True) if selected is None else selected):
        if not eligible(h,True) or h[2]>H:
            raise ValueError("inadmissible pattern")
        stats["patterns"]+=1
        for sig in (1,-1):
            stats["signed"]+=1
            n=sig*m-prod(h)
            if n==0:
                stats["zero"]+=1
                consider(h,sig,(0,0,0))
                continue
            reason=reject(h,sig*m,n) if filters else None
            if reason:
                stats[reason]+=1
                continue
            for point,T in representatives(n,h,stats):
                for z in near_points(h,point,T,cap,stats):
                    consider(h,sig,z)
    return (best[1:] if best else None),stats


def threshold_certificate():
    """Compact extension of the height 39 exclusion for the critical square."""
    from .model import decimal
    m=468253**2
    forms=[]
    for h in patterns(40,True):
        if h[2]!=40:
            continue
        D=delta(h)
        f,path,_=cycle(h)
        u,v=basis(h)
        for sig in (1,-1):
            n=sig*m-prod(h)
            for g,t,factors in divisors(n):
                for b in roots(D,factors):
                    G=t,b,(b*b-D)//(4*t)
                    if gcd(*G)!=1:
                        continue
                    target,V=reduce_form(G,isqrt(D))
                    if target not in path:
                        continue
                    W=mul(path[target],inverse(V))
                    T=generator(f)
                    def norm(w):
                        z=lin(u,v,g*w[0],g*w[2])
                        return dot(z,z)
                    while True:
                        step=min((W,mul(T,W),mul(inverse(T),W)),key=norm)
                        if W==step:
                            break
                        W=step
                    forms.append(dict(h=h,sigma=sig,g=g,beta=decimal(b),
                                      matrix=list(map(decimal,W)),
                                      unit=list(map(decimal,smallest_unit(D)))))
    best={}
    for target in (m,-m):
        (s,h,sig),counts=minimize(target,40,False)
        best[decimal(target)]=dict(support=list(map(decimal,s)),degree=decimal(s[-1]),
                                   h=h,sigma=sig,stats=dict(counts))
    return dict(height=40,m=decimal(m),orbits=forms,best=best)


if __name__=="__main__":
    from .plan import WORK,save
    save(WORK/"minimum.json",threshold_certificate())
