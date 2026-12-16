"""Proper equivalence for one primitive indefinite form. Unbounded output indices."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import gcd,isqrt,prod

from .model import (basis,delta,eligible,form,integer,lin,odd,patterns,
                    reconstruct,Limit)

ID=(1,0,0,1)


def mul(p,q):
    a,b,c,d=p
    e,f,g,h=q
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h


def inverse(p):
    a,b,c,d=p
    if a*d-b*c!=1:
        raise ArithmeticError("not SL2")
    return d,-b,-c,a


def value(f,x,y):
    a,b,c=f
    return a*x*x+b*x*y+c*y*y


def transform(f,M):
    a,b,c,d=M
    u,v=value(f,a,c),value(f,b,d)
    return u,value(f,a+b,c+d)-u-v,v


def reduced(f,r):
    a,b,_=f
    return b<=r and b+2*abs(a)>r and 2*abs(a)-b<=r


def step(f,M,r):
    a,b,c=f
    k=(b+max(r,abs(c)))//(2*abs(c))
    if c<0:
        k=-k
    u,v,w,x=M
    return (c,2*k*c-b,a-k*b+k*k*c),(v,k*v-u,x,k*x-w)


def reduce_form(f,r):
    M=ID
    g=f
    while not reduced(g,r):
        g,M=step(g,M,r)
    if transform(f,M)!=g or M[0]*M[3]-M[1]*M[2]!=1:
        raise ArithmeticError("reduction")
    return g,M


@lru_cache(maxsize=2048)
def cycle(h):
    if not eligible(h,True):
        raise ValueError("outside indefinite nonsquare family")
    u,v=basis(h)
    f=form(h,u,v)
    r=isqrt(delta(h))
    start,M=reduce_form(f,r)
    g=start
    matrices={}
    while g not in matrices:
        if not reduced(g,r) or transform(f,M)!=g:
            raise ArithmeticError("bad period")
        inverse(M)
        matrices[g]=M
        g,M=step(g,M,r)
    T=mul(M,inverse(matrices[start]))
    if (g!=start or transform(f,T)!=f or abs(T[0]+T[-1])<=2):
        raise ArithmeticError("wrong cycle closure")
    inverse(T)
    return f,matrices,T


def prime(n):
    if n<2:
        return False
    if n>=2**64:
        raise Limit("factor range")
    d=n-1
    s=(d&-d).bit_length()-1
    d>>=s
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0:
            return n==a
        x=pow(a,d,n)
        if x==1 or x==n-1:
            continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:
                break
        else:
            return False
    return True


def split(n):
    # Deterministic batched rho. No primality inference from failure.
    for c in (1,3,5,7,11,13,17):
        y=2
        k=1
        while k<=65536:
            x=y
            for _ in range(k):
                y=(y*y+c)%n
            for i in range(0,k,32):
                z=y
                p=1
                for _ in range(min(k,32)):
                    y=(y*y+c)%n
                    p=p*(y-x)%n
                d=gcd(p,n)
                if d==n:
                    for _ in range(min(k,32)):
                        z=(z*z+c)%n
                        d=gcd(z-x,n)
                        if d!=1:
                            break
                if 1<d<n:
                    return d
                if d==n:
                    break
            if d==n:
                break
            k*=2
    raise Limit("factor work")


SMALL=tuple(q for q in range(2,200) if all(q%i for i in range(2,isqrt(q)+1)))


@lru_cache(maxsize=32768)
def factor(n):
    if not 1<=integer(n)<2**64:
        raise Limit("factor range")
    rem=n
    fac=Counter()
    for q in SMALL:
        if q*q>rem:
            break
        while rem%q==0:
            rem//=q
            fac[q]+=1
    queue=[rem]
    while queue:
        v=queue.pop()
        if v==1:
            continue
        if prime(v):
            fac[v]+=1
        else:
            d=split(v)
            queue.extend([d,v//d])
    if prod(q**e for q,e in fac.items())!=n:
        raise ArithmeticError("factorization")
    return tuple(sorted(fac.items()))


def sqrt_prime(d,p):
    d%=p
    if not d:
        return 0
    if p==2:
        return d
    if pow(d,(p-1)//2,p)!=1:
        return None
    if p%4==3:
        return pow(d,(p+1)//4,p)
    q=p-1
    e=(q&-q).bit_length()-1
    q>>=e
    z=2
    while pow(z,(p-1)//2,p)==1:
        z+=1
    x,t,c=pow(d,(q+1)//2,p),pow(d,q,p),pow(z,q,p)
    while t!=1:
        i,v=0,t
        while v!=1:
            i+=1
            v=v*v%p
        b=pow(c,1<<(e-i-1),p)
        c=b*b%p
        x,t,e=x*b%p,t*c%p,i
    return x


def roots_power(d,p,e):
    if not e:
        return (0,)
    r=sqrt_prime(d,p)
    if r is None:
        return ()
    roots={r,-r%p}
    scale=p
    for _ in range(e-1):
        more=set()
        for x in roots:
            rhs=((d-x*x)//scale)%p
            if 2*x%p:
                more.add(x+scale*(rhs*pow(2*x,-1,p)%p))
            elif rhs==0:
                if len(more)+p>100000:
                    raise Limit("singular lifts")
                more.update(x+scale*k for k in range(p))
        scale*=p
        roots=more
    return tuple(sorted(roots))


def roots(D,factors):
    values=[0]
    mod=1
    for p,e in factors:
        q=p**e
        local=roots_power(D,p,e)
        if not local:
            return []
        if len(values)*len(local)>100000:
            raise Limit("root count")
        inv=pow(mod,-1,q)
        values=[x+mod*((y-x)*inv%q) for x in values for y in local]
        mod*=q
    if mod%4:
        raise ArithmeticError("missing factor four")
    return sorted({x%(mod//2) for x in values})


def divisors(n):
    factors=factor(abs(n))
    choices=product(*(range(e//2+1) for p,e in factors))
    for powers in choices:
        g=prod(p**k for (p,e),k in zip(factors,powers))
        fs={p:e-2*k for (p,e),k in zip(factors,powers) if e>2*k}
        fs[2]=fs.get(2,0)+2
        yield g,n//(g*g),tuple(sorted(fs.items()))


@lru_cache(maxsize=2048)
def tests(h):
    D,N=delta(h),prod(h)
    ram=[(q,frozenset((N+pow(-4*N,-1,q)*i*i)%q for i in range(q//2+1)))
         for q,e in factor(D)]
    inert=[p for p in SMALL if p>2 and p<60 and N%p and pow(D,(p-1)//2,p)==p-1]
    if N%2:
        inert.insert(0,2)
    return ram,inert


def reject(h,raw,n):
    if not n:
        return None
    ram,inert=tests(h)
    for p,s in ram:
        if raw%p not in s:
            return "ramified"
    for p in inert:
        if n%p==0:
            x=n//p
            v=1
            while x%p==0:
                v+=1
                x//=p
            if v%2:
                return "inert"
    return None


def recover(h,m,sig,g,W,T,stats):
    x,y=g*W[0],g*W[2]
    u,v=basis(h)
    for _ in range(25):
        s=reconstruct(h,lin(u,v,x,y),sig,m)
        if s is not None:
            return s
        stats["collisions"]+=1
        a,b,c,d=T
        x,y=a*x+b*y,c*x+d*y
    raise ArithmeticError("25 distinct iterates collided")


def decision(m,h,sig,stats,filters=True,evidence=None):
    """None certifies absence only for this signed pattern if the call completes."""
    if integer(sig) not in (-1,1) or not eligible(h,True):
        raise ValueError("sign or pattern")
    raw=sig*odd(m)
    n=raw-prod(h)
    stats["signed"]+=1
    if n==0:
        stats["zero"]+=1
        return reconstruct(h,(0,0,0),sig,m)
    if filters:
        reason=reject(h,raw,n)
        if reason:
            stats[reason]+=1
            return None
    D=delta(h)
    f,lookup,T=cycle(h)
    stats["cycles"]+=1
    stats["factorizations"]+=1
    for g,t,fs in divisors(n):
        stats["g"]+=1
        entries=[]
        if evidence is not None:
            evidence.append([g,entries])
        for beta in roots(D,fs):
            stats["roots"]+=1
            C,r=divmod(beta*beta-D,4*t)
            if r:
                raise ArithmeticError("bad root")
            G=(t,beta,C)
            if gcd(t,beta,C)!=1:
                stats["nonprimitive"]+=1
                entries.append([beta,None])
                continue
            stats["primitive" if g==1 else "imprimitive_rep"]+=1
            reduced_G,V=reduce_form(G,isqrt(D))
            entries.append([beta,list(reduced_G)])
            if reduced_G in lookup:
                W=mul(lookup[reduced_G],inverse(V))
                inverse(W)
                if transform(f,W)!=G or value(f,g*W[0],g*W[2])!=n:
                    raise ArithmeticError("equivalence matrix")
                stats["equivalent"]+=1
                return recover(h,m,sig,g,W,T,stats)
    return None


def solve(m,H=40,filters=True,selected=None):
    odd(m)
    stats=Counter()
    if not 1<=integer(H)<=256:
        raise ValueError("height 1 to 256")
    for h in (patterns(H,True) if selected is None else selected):
        if not eligible(h,True) or h[2]>H:
            raise ValueError("pattern outside requested family")
        stats["patterns"]+=1
        for sig in (1,-1):
            s=decision(m,h,sig,stats,filters)
            if s:
                return (s,h,sig),stats
    return None,stats


def exclusion(m=468253**2,H=39):
    stats=Counter()
    proof=[]
    for h in patterns(H,True):
        f,lookup,T=cycle(h)
        record=[list(h),list(f),list(map(list,lookup))]
        for sig in (1,-1):
            evidence=[]
            hit=decision(m,h,sig,stats,False,evidence)
            if hit:
                raise ValueError(("counterexample",h,sig,hit))
            record.append(evidence)
        proof.append(record)
    return dict(m=str(m),height=H,signs=[1,-1],patterns=proof,stats=dict(stats))
