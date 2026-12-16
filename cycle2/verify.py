"""Standalone evidence checker. Python -I -O is supported. No project imports."""
from fractions import Fraction
from itertools import combinations
from math import gcd,isqrt,lcm,prod
from hashlib import sha256
from pathlib import Path
import json
import sys


def require(cond, label):
    if not cond:
        raise ValueError(label)


def number(s):
    require(type(s) is str and str(int(s))==s,"expected canonical decimal string")
    return int(s)


def small(i):
    require(type(i) is int,"expected integer")
    return i


def parameters(t):
    require(small(t)>=7 and t%4==3 and gcd(t,15)==1,"inadmissible")
    b,d = (t*t+3)//4,(t*t-5)//4
    u,v = ((t-1)**2+4)//8,((t+1)**2+4)//4
    n = u*v
    F = b*t*d
    N = (1+b**6-t**6-d**6)//24
    coeff = u*pow(v,-1,F)
    r = (coeff-2*coeff*(t*d)*pow(t*d,-1,b))%F
    alpha = r if r%2 else r+F
    require(2*n==1+b*b==t*t+d*d and gcd(N,2*F)==2 and N>0,"parameters")
    require((v*alpha+u)%b==0 and (v*alpha-u)%(t*d)==0 and gcd(alpha,2*F)==1,"CRT")
    return b,d,n,u,v,2*F,N,alpha


def reconstruct(t,L,K):
    b,d,n,u,v,H,N,alpha = parameters(t)
    require(L>0 and L*K%2==1 and (K-alpha*L)%H==0,"factor class")
    twox,r = divmod(u*L+v*K,b)
    twoy,s = divmod(v*K-u*L,t*d)
    z,w = divmod(t*t*twoy-twox,2*n)
    require(not (r or s or w or twox%2 or twoy%2),"nonintegral")
    even,odd = [],[]
    for mid,diff in zip((z+twox,z,twoy,0),(1,b*b,-t*t,-d*d)):
        lo,hi = (2*mid-1-diff)//2,(2*mid-1+diff)//2
        require(lo%2==0 and hi%2==1,"raw parity")
        even.append(lo)
        odd.append(hi)
    return even+odd


def moments(xs):
    return [sum((1 if x%2 else -1)*x**j for x in xs) for j in range(4)]


def check_word(row,m):
    require(type(row["support"]) is list,"array")
    s = list(map(number,row["support"]))
    require(len(s)==small(row["weight"])==8 and s==sorted(set(s)) and min(s)>=0,"binary")
    require(number(row["degree"])==s[-1] and number(row["m"])==m and m%2,"target")
    require(moments(s)==[0,0,0,6*m],"moments")
    require(row["status"]=="minimum_weight" and row["proof"]=="D1","status")
    return s


def check_split(row,m):
    s = check_word(row,m)
    t = small(row["t"])
    _,_,_,_,_,H,N,alpha = parameters(t)
    require([number(row[k]) for k in ("H","N","alpha")]==[H,N,alpha],"parameter fields")
    L,K,shift = [number(row[k]) for k in ("L","K","translation")]
    sig = small(row["sigma"])
    require(sig in (-1,1) and L>0 and divmod(sig*m-N,L)==(K,0),"divisibility")
    xs = reconstruct(t,L,K)
    require(moments(xs)==[0,0,0,6*sig*m] and len(set(xs))==8,"raw moments")
    require(shift%2==(sig<0) and s[0]<2 and s==sorted(x+shift for x in xs),"translation")
    return s


def family(row):
    t = small(row["t"])
    L,f,h = map(number,(row["L"],row["first"],row["step"]))
    _,_,_,_,_,H,N,alpha = parameters(t)
    require(h==H*L and f==(N+alpha*L*L)%h,"progression")
    x,d = (list(map(number,row[k])) for k in ("base","slopes"))
    require(len(x)==len(d)==8 and all(v%2==0 for v in d),"affine shape")
    for k in (-2,-1,0,1):
        xs = [a+k*b for a,b in zip(x,d)]
        require(xs==reconstruct(t,L,(f+k*h-N)//L),"affine parameters")
        require(moments(xs)==[0,0,0,6*(f+k*h)],"interpolation")
    roots = set()
    for i,j in combinations(range(8),2):
        if (x[i]-x[j])%2:
            continue
        require(d[i]!=d[j],"slope")
        k,r = divmod(x[j]-x[i],d[i]-d[j])
        if not r:
            roots.add(k)
    require(list(map(number,row["collisions"]))==sorted(roots),"collision list")
    return roots


def examples(data):
    p = 599983
    require(all(p%i for i in range(2,isqrt(p)+1)),"sample prime")
    require(len(data["rows"])==2,"two targets")
    for j,row in enumerate(data["rows"],1):
        require((number(row["p"]),small(row["j"]))==(p,j),"wrong exponent")
        check_split(row,p**j)
        f = row["family"]
        require(f["L"]==row["L"] and f["t"]==row["t"] and not family(f),"exceptions")
        require((row["sigma"]*p**j-number(f["first"]))%number(f["step"])==0,"residue")
    H = lcm(*(number(row["family"]["step"]) for row in data["rows"]))
    g = gcd(H,102272038)
    require(H==number(data["modulus"])==3289286 and gcd(H,p)==1,"joint class")
    require(g==number(data["old_gcd"]) and (p-42363935)%g!=0,"overlap")
    require(family(data["collision"])=={60},"collision regression")
    check_split(data["nonunit"],5927)


def symbol(a,p):
    """Jacobi by reciprocity. Inputs use independently checked odd primes."""
    a %= p
    sign = 1
    while a:
        while a%2==0:
            a //= 2
            if p%8 in (3,5):
                sign *= -1
        if a%4==p%4==3:
            sign *= -1
        a,p = p%a,a
    return sign if p==1 else 0


def frac(data):
    require(type(data) is list and len(data)==2,"fraction")
    a,b = map(number,data)
    require(b>0 and gcd(a,b)==1,"normal form")
    return Fraction(a,b)


def templates(data):
    require(data["status"]=="local_eligibility" and len(data["rows"])==80,"size")
    # Trial-divide by a separate Eratosthenes list through sqrt(max b).
    limit = 17000
    candidates = set(range(2,limit+1))
    for q in range(2,isqrt(limit)+1):
        if q in candidates:
            candidates.difference_update(range(q*q,limit+1,q))
    primes = sorted(candidates)

    def prime(a):
        require(2<=a<=limit**2,"trial range")
        for p in primes:
            if p*p>a:
                return True
            if a%p==0:
                return False
        return True

    t = 3
    used = set()
    fails = [Fraction(1),Fraction(1)]
    for i,row in enumerate(data["rows"],1):
        while True:
            t += 4
            if not prime(t):
                continue
            b,d,_,_,_,H,N,A = parameters(t)
            qs = [t,b,d]
            if len(set(qs))==3 and not used.intersection(qs) and prime(b) and prime(d):
                break
        require(t==small(row["t"]) and qs==list(map(small,row["primes"])),"greedy order")
        used.update(qs)
        require([H,N,A]==[number(row[k]) for k in ("H","N","alpha")],"parameters")
        pairs = []
        for q in qs:
            # Remove the x=0 fibre from all square images. Count quadratic
            # solutions by (x-y)(x+y)=N and discard zero coordinates.
            removed = (1+symbol(-N*A,q))//2
            linear = (q-1)//2-removed
            quadratic = (q-symbol(A,q)-(1+symbol(N,q)))//2-removed
            if q<500:
                values = {(N+A*h*h)%q for h in range(1,q)}
                require(linear==len(values-{0}) and
                        quadratic==sum(x*x%q in values for x in range(1,q)),"direct count")
            pairs.append([linear,quadratic])
        require(row["counts"]==pairs and all(type(x) is int for c in row["counts"] for x in c),"counts")
        for j in range(2):
            v = prod(Fraction(c[j],q-1) for c,q in zip(pairs,qs))
            require(frac(row["rho"][j])==v,"rho")
            fails[j] *= 1-v
        if i in (1,10,40,80):
            cp = data["checkpoints"][str(i)]
            require(cp["t"]==t and fails==[frac(cp["f1"]),frac(cp["f2"])],"product")
    lower = frac(data["lower_bound"])
    require(lower==1-sum(fails) and lower>Fraction(99994,100000),"threshold")
    return lower
