"""Independent Cycle 4 checker, runnable under -I -B -O with Python 3.11+."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations,product
import json
from math import comb,factorial,gcd,isqrt,lcm,prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"cycle3"/"results"
SEAL = "b2437594988b4ff05b24256fa8b0a6a3d0eae304fca4f54caf68509876ee1239"


def need(ok,why):
    if not ok:
        raise ValueError(why)


def canonical(o):
    return (json.dumps(o,separators=(",",":"),sort_keys=True,allow_nan=False)+"\n").encode()


def same(a,b,why):
    need(canonical(a)==canonical(b),why)


def sha(data):
    return sha256(data).hexdigest()


def pair(q):
    return [str(q.numerator),str(q.denominator)]


def div(x,y):
    need(y and x%y==0,"division")
    return x//y


def isprime(n):
    return n>1 and all(n%d for d in range(2,1+isqrt(n)))


def moments(s,m):
    need(len(s)==8 and all(type(i) is int and i>=0 for i in s)
         and all(x<y for x,y in zip(s,s[1:])),"word order")
    e,o = ([i for i in s if i%2==r] for r in (0,1))
    need(len(e)==4 and sum(e)==sum(o) and sum(x*x for x in e)==sum(x*x for x in o)
         and sum(x**3 for x in o)-sum(x**3 for x in e)==6*m,"signed moments")
    return e,o


def matched(s,p,sgn=1):
    e,o = moments(s,sgn*p*p)
    a = Counter(i%p for i in e)
    b = Counter(i%p for i in o)
    need((a==b)==bool(a&b)==((prod(e)-prod(o))%p==0),"residue test")
    return a==b


def independent_mass(classes):
    """Inverse coordinate, branching over prime powers rather than inclusion-exclusion."""
    facts = {}
    for a,m in classes:
        need(0<=a<m and gcd(a,m)==1,"class")
        q = 2
        n = m
        while n>1:
            if q*q>n:
                q = n
            if n%q==0:
                u = 1
                while n%q==0:
                    u *= q
                    n //= q
                facts[q] = max(facts.get(q,1),u)
            q += 1
    inv = tuple(sorted(set((pow(a,-1,m),m) for a,m in classes)))

    @lru_cache(None)
    def visit(items):
        if not items:
            return Q()
        if any(m==1 for a,m in items):
            return Q(1)
        chosen = min(m for _,m in items)
        q = max((p for p in facts if chosen%p==0),
                key=lambda p: sum(m%p==0 for _,m in items))
        constraints = defaultdict(set)
        free = set()
        for a,m in items:
            u = gcd(facts[q],m)
            if u==1:
                free.add((a,m))
            else:
                constraints[u,a%u].add((a%(m//u),m//u))
        # Nodes are nested or disjoint. Subtract the immediate children's masses.
        probs = {(1,0):Q(1)}
        conditional = {(1,0):free}
        for u,x in sorted(constraints):
            parent = max((v,b) for v,b in conditional if x%v==b)
            probs[u,x] = Q(q,u*(q-1))
            probs[parent] -= probs[u,x]
            conditional[u,x] = constraints[u,x] | conditional[parent]
        return sum((v*visit(tuple(sorted(conditional[k]))) for k,v in probs.items() if v),Q())
    return visit(inv)


def buckets(R):
    sums = defaultdict(list)
    for i,j in combinations(range(1,isqrt(R)+1,2),2):
        sums[i*i+j*j].append((i,j))
    for k in sorted(sums):
        for (A,B),(C,D) in combinations(sums[k],2):
            if all(gcd(x,y)==1 for x,y in combinations((A,B,C,D),2)):
                yield A,B,C,D


def coefficient(q):
    """Derive K/L modulo H directly from the two required divisions."""
    A,B,C,D = q
    n = (C*C+D*D)//2
    N = div(A**6+B**6-C**6-D**6,24)
    u = gcd(n,B*C-A*D)
    v = div(n,u)
    need(v==gcd(n,B*C+A*D),"factorization")
    # K/L must equal U modulo 2CD and -U modulo 2AB.
    H = 2*A*B*C*D
    U = u*pow(v,-1,H)%H
    beta = (U-2*C*D*(U*pow(C*D,-1,A*B)%(A*B)))%H
    need((v*beta+u)%(2*A*B)==(v*beta-u)%(2*C*D)==0,"both divisions")
    return n,N,u,v,H,beta


def positions(q,p,L,K):
    A,B,C,D = q
    n,_,u,v,_,_ = coefficient(q)
    x = div(u*L+v*K,2*A*B)
    y = div(v*K-u*L,2*C*D)
    z = div(C*C*y-A*A*x,n)
    mid = [z+2*x,z,2*y,0]
    gaps = [p*i for i in (A*A,B*B,-C*C,-D*D)]
    raw = [div(2*t-p+side*d,2) for side in (-1,1) for t,d in zip(mid,gaps)]
    need(all(x%2==i//4 for i,x in enumerate(raw)),"raw parity")
    return raw


def verify_caps(payload):
    T = Q(14524538,85943)
    caps = [Q(169),T-Q(1,10**12),T,T+Q(1,10**12),Q(84501,500),Q(170),Q(171)]
    need(len(payload)==len(caps),"cap count")
    rows = []
    # In the independent enumeration, sample the actual affine functions
    # at two high inputs. No slope pruning before solving the congruence.
    for q in buckets(171):
        n,N,u,v,H,beta = coefficient(q)
        for w in range(1,171**2+1,2):
            m = H*w
            for swap in (False,True):
                rev = N+w*w*(pow(beta,-1,H) if swap else beta)
                if gcd(rev,m)>1:
                    continue
                for s in (-1,1):
                    a = pow((s*rev)%m,-1,m)
                    def points(k):
                        p = a+k*m
                        L,K = p*w,div(s-N*p,w)
                        return positions(q,p,K,L) if swap else positions(q,p,L,K)
                    left,right = points(3),points(4)
                    slopes = [j-i for i,j in zip(left,right)]
                    need(all(x%2==0 for x in slopes),"slope parity")
                    width = max(slopes)-min(slopes)
                    if width>171*m:
                        continue
                    # At -h all paired endpoints become -p minus the opposite one.
                    for h in (1,-1):
                        def invert(line,k):
                            if h==1:
                                return line
                            return [-a-k*m-x for x in line[4:]+line[:4]]
                        L,R = invert(left,3),invert(right,4)
                        funcs = [(y-x,4*x-3*y) for x,y in zip(L,R)]
                        if len(set(funcs))<8:
                            continue
                        k0 = max([0]+[1+abs(i-j)//abs(b-c) for (b,i),(c,j)
                                      in combinations(funcs,2) if b!=c])
                        def degree(k):
                            raw = [b*k+i for b,i in funcs]
                            shift = -min(raw)
                            if (-1)**(shift%2)!=s:
                                shift += 1
                            word = sorted(x+shift for x in raw)
                            need(matched(word,a+k*m),"matched square")
                            return word[-1]
                        slope = Q(degree(k0+1)-degree(k0),m)
                        offset = degree(k0)-slope*(a+k0*m)
                        need(slope*m==width,"envelope")
                        rows.append((q,w,swap,s,h,a,m,slope,offset,k0))

    def key(r):
        return r["roots"],r["ell"],r["sign"],r["swap"],r["h"]
    for cap,data in zip(caps,payload,strict=True):
        expected = []
        literal,weak = set(),set()
        for q,w,swap,s,h,a,m,r,b,k0 in rows:
            if w>int(cap)**2 or r>cap or q[1]**2>cap:
                continue
            if r!=cap:
                k0 = max(k0,1+int(abs((b+(r-cap)*a)/((r-cap)*m))))
            accepted = r<cap or b<=0
            weak.add((a,m))
            if accepted:
                literal.add((a,m))
            expected.append(dict(roots=list(q),ell=w,swap=swap,sign=s,h=h,a=str(a),mod=str(m),
                                 slope=pair(r),offset=pair(b),k0=str(k0),accepted=accepted))
        same(sorted(data["oriented"],key=key),sorted(expected,key=key),"oriented records")
        same(data["classes"],[[str(a),str(m)] for a,m in sorted(literal)],"full union list")
        same(data,dict(radius=pair(cap),target_sign=1,status="exact_density",
                       scope="matched square, relative prime density",classes=data["classes"],
                       oriented=data["oriented"],density=pair(independent_mass(literal)),
                       weak_cdf=pair(independent_mass(weak))),"density")
    need(payload[2]["density"]==["1","432000"],"first density")
    need(payload[5]["density"]==["31045022604352326424553939",
                                  "184723550753999087593867104000"],"170 density")


def verify_barrier(record):
    d = record["barrier"]
    W,V = d["W"],d["V"]
    need(len(W)==10 and len(V)==60 and all(type(i) is int for i in W+V),"table lengths")
    for j,w in enumerate(W,1):
        need((w-1)**11*5**12<(21*j)**12<=w**11*5**12,"log upper bound")
    for k,v in enumerate(V,1):
        need((v-1)**50<100**50*2**k<=v**50,"root upper bound")
    bins = defaultdict(list)
    # First fix x. Bucket admissible A by A^2 mod 4x, then join on C.
    for x in range(1,251):
        residues = defaultdict(list)
        for c in range(1,1001,2):
            if c%3==0 or c%5==0:
                continue
            group = residues[c*c%(4*x)]
            for a in group:
                y = (c*c-a*a)//(4*x)
                if y-x<=c:
                    break
                b,d0 = y+x,y-x
                if gcd(b*d0,30)>1 or any(gcd(i,j)>1 for i,j in
                                         combinations((a,b,c,d0),2)):
                    continue
                need(c>=7 and 4*x<c and a*a+b*b==c*c+d0*d0,"root range")
                f = a*b*c*d0
                val = 10**12*W[c.bit_length()-1]*V[f.bit_length()-1]
                bins[c].append(-(-val//(20*f)))
            group.append(c)
    rows = [[c,len(v),sum(v)] for c,v in sorted(bins.items())]
    count = sum(x[1] for x in rows)
    units = sum(x[2] for x in rows)
    need((count,units)==(222812,262231471352) and units<263*10**9,"finite barrier")
    for x,num,side in ((Q(7,10),2,1),(Q(58,10),343,-1),(Q(6),343,1),
                       (Q(6906,1000),999,-1),(Q(6907,1000),999,1),
                       (Q(7,6)+Q(39,58),Q(197,100)*Q(15,4)*Q(29,34),-1)):
        lo = sum(x**i/factorial(i) for i in range(50))
        # successive ratios after term 50 below 1/5
        need(lo>num if side==1 else lo+Q(5,4)*x**50/factorial(50)<num,"exp bounds")
    need(77*343+140 < 78*343,"3.9")  # 3.85 + 7/343 < 3.9
    for primes,threshold in (((7,11,13,17),Q(4,5)),((344,),Q(12,11)),((19,),1)):
        need(prod(primes)*prod(p-1 for p in primes)**50 >
             (prod(primes)*threshold)**50,"tilted phi")
    need(7065**11>6**12*1000**11 and 1741**25*999**23>10**150 and
         8240**11*1000>6907**12,"tail powers")
    u = Q(23,25)-Q(12000,11*6906)
    v = u-Q(1000,6906)
    tail = Q(5*7065*1741*824,8*10**11)*(1/u+Q(6907,2000)/v)
    need(u>v>0 and tail<Q(44,100),"integral")
    same(d,dict(W=W,V=V,bins=rows,through=1000,count=count,units=units,
                scale=10**12,tail_upper=pair(tail)),"bound payload")


def verify_obstruction(record,caps):
    verify_barrier(record)
    counts = Counter()
    for a,b,c in product(range(-3,4,2),repeat=3):
        d = -a-b-c
        if abs(d)>3:
            continue
        gaps = [a,b,c,d]
        if gaps.count(3)+gaps.count(-3)>=2:
            counts["only_3_possible"] += 1
        elif prod(gaps)>0:
            need(all(abs(x)==1 for x in gaps),"degenerate")
            counts["all_one_collision"] += 1
        else:
            need(prod(gaps)==-3 and abs(sum(x**3 for x in gaps))==24,"non-split")
            counts["inert"] += 1
    locals_ = []
    for q,s in ((5,1),(11,-1)):
        need(isprime(q) and all((i*i+3)%q for i in range(q)),"inert")
        b = 254%(q*q)
        need(gcd(b+s,q*q)==q and gcd(254,q)==1,"valuation")
        locals_.append(dict(sign=s,N=-1,q=q,residue=b))
    proj = sorted(set(int(a)%2002 for a,m in caps[5]["classes"]))
    need(len(proj)==48 and 1 not in proj and all(int(m)%2002==0 for _,m in caps[5]["classes"]),
         "projection")
    same(record,dict(barrier=record["barrier"],
        small=dict(radius=3,status="restricted_obstruction",scope="all matched words",
                   residue=254,mod=3025,ordered=dict(counts),inert=locals_),
        split_only=dict(radius=170,status="restricted_obstruction",
                        scope="eventual split classes only",residue=1,mod=2002,projected=proj)),
        "obstruction")


def constants(t):
    b = (t*t+3)//4
    d = b-2
    n = (b*b+1)//2
    u,v = (t*t-2*t+5)//8,(t*t+2*t+5)//4
    N = div(1+b**6-t**6-d**6,24)
    H = 2*b*d*t
    a = (-u*pow(v,-1,b))%b
    a += b*((u-v*a)*pow(v*b,-1,t*d)%(t*d))
    if a%2==0:
        a += H//2
    need(u*v==n and gcd(N,H)==2 and a%2==1 and gcd(a,H)==1,"parameters")
    return b,d,n,u,v,N,H,a


def verify_local(record):
    taken = set()
    rows = []
    miss = Q(1)
    for t in range(7,32372,4):
        if gcd(t,15)!=1 or not isprime(t):
            continue
        b,d,n,u,v,N,H,a = constants(t)
        if taken.intersection((b,d,t)) or not isprime(d) or not isprime(b):
            continue
        need(t<b and t<d,"distinct primes")
        taken.update((b,d,t))
        counts = []
        single = common = Q(1)
        for q in (t,b,d):
            need(pow(-N*a,(q-1)//2,q)==1,"character")
            # Normalize by N. Eligible iff 1-x is a nonzero square.
            if q<50000:
                eligible = {(1-i*i)%q for i in range(1,q)}-{0}
                c = len(eligible)
                e = sum((-i)%q in eligible for i in eligible)
            else:
                c = (q-3)//2
                e = div(q-6-(-1)**((q-1)//2)-2*(-1)**((q*q-1)//8),4)
            single *= Q(c,q-1)
            common *= Q(e,q-1)
            counts.append([q,c,e])
        mass = 2*single-common
        miss *= 1-mass
        rows.append(dict(t=t,counts=counts,mass=pair(mass)))
    need(len(rows)==80 and 2*miss<Q(14,10**10),"80 templates")
    same(record,dict(templates=rows,missed=pair(miss),joint_lower=pair(1-2*miss)),
         "local bound")


METHODS = ("prime","ordinary_square","reciprocal")
POP = [("frozen",2,100000,1),("holdout",100000,500000,1),("large",1000000,10000000,100),
       ("prefix",500000,1000000,1),("prospective",10000000,20000000,97)]


def direct(p,t,ell,s,name,target_sign=1):
    """Midpoint reconstruction, without the affine generator."""
    b,d,n,u,v,N,H,a = constants(t)
    m = p if name=="prime" else p*p
    factor = p if name=="reciprocal" else 1
    L = factor*ell
    K = div(s-p*N if name=="reciprocal" else s*m-N,ell)
    need((K-a*L)%H==0 and factor**3*N+factor*L*K==s*m,"factor condition")
    x = div(u*L+v*K,2*b)
    y = div(v*K-u*L,2*t*d)
    z = div(t*t*y-x,n)
    mid = [z+2*x,z,2*y,0]
    gaps = [factor*k for k in (1,b*b,-t*t,-d*d)]
    coords = [j-div(factor+i,2) for i,j in zip(gaps,mid)]
    coords += [i+j for i,j in zip(gaps,coords)]
    need(all(x%2==i//4 for i,x in enumerate(coords)),"parity")
    if len(set(coords))<8:
        return None
    h = -min(coords)
    h += (s*target_sign != (-1)**(h%2))
    S = sorted(x+h for x in coords)
    moments(S,target_sign*m)
    if name=="reciprocal":
        need(matched(S,p,target_sign),"matching")
    return dict(status="verified_word",method=name,base=str(p),target=str(target_sign*m),
                t=str(t),ell=str(ell),sign=s,L=str(L),K=str(K),shift=str(h),
                weight=8,degree=str(S[-1]),word=list(map(str,S)))


def controls(ids):
    out = {m:dict(trials=0,collisions=0,words=[],abstentions=0) for m in METHODS}
    masks = [set() for m in METHODS]
    for p in ids:
        bits = p.bit_length()
        rows = [[],[],[]]
        collisions = [0,0,0]
        trials = 0
        for t in range(7,bits+1,4):
            if t%3==0 or t%5==0:
                continue
            b,d,n,u,v,N,H,a = constants(t)
            for s in (-1,1):
                for i,(z,scale) in enumerate(((s*p-N,1),(s*p*p-N,1),(s-p*N,p))):
                    for ell in range(1,bits+1,2):
                        trials += (i==0)
                        if z%ell or (z//ell-a*scale*ell)%H:
                            continue
                        w = direct(p,t,ell,s,METHODS[i])
                        if w is None:
                            collisions[i] += 1
                        else:
                            word = tuple(map(int,w["word"]))
                            rows[i].append((word[-1],word,t,ell,-s,w))
        for i,name in enumerate(METHODS):
            group = out[name]
            group["trials"] += trials
            group["collisions"] += collisions[i]
            if rows[i]:
                best = min(rows[i])[-1]
                best.update(bits=bits,trials=trials,hits=len(rows[i]),collisions=collisions[i])
                group["words"].append(best)
                masks[i].add(p)
            else:
                group["abstentions"] += 1
    a,b,c = masks
    out["intersections"] = dict(both_ordinary=sorted(a&b),both_reciprocal=sorted(a&c),
                                pairs=sorted(a&(b|c)),squares=sorted(b&c))
    return out


def verify_panels(data,full):
    saved = (OLD/"manifest.json").read_bytes()
    need(sha(saved)==SEAL,"cycle 3 manifest")
    files = json.loads(saved)["files"]
    def load(name):
        buf = (OLD/name).read_bytes()
        if name.endswith(".gz"):
            buf = gzip.decompress(buf)
        same(files[name],dict(bytes=len(buf),sha256=sha(buf)),"v0.3.0 "+name)
        return buf

    plans = json.loads(load("plan.json"))["populations"]
    need(set(data)==set(plans),"panel set")
    # Odd-only sieve. Entry i stands for 2i+1.
    N = 10**7
    sieve = bytearray(N)
    for i in range(1,isqrt(2*N)//2+1):
        if not sieve[i]:
            q = 2*i+1
            j = q*q//2
            sieve[j::q] = b"\1"*((N-j+q-1)//q)
    seen = set()
    for prefix,pop in (("retrospective",POP[:3]),("prefix",POP[3:4]),("prospective",POP[4:])):
        lines = iter(load(prefix+".csv.gz").splitlines())
        for name,lo,hi,stride in pop:
            eligible = (2*i+1 for i in range(lo//2,hi//2) if not sieve[i])
            ids = [p for i,p in enumerate(eligible,1) if i%stride==0]
            need(not seen.intersection(ids),"duplicate ID")
            seen.update(ids)
            spec = dict(count=len(ids),interval=[lo,hi,stride],sha256=sha(canonical(ids)),
                        first=ids[0],last=ids[-1])
            same(plans[name],spec,"panel hash")
            match = []
            below = 0
            low = None
            for p in ids:
                for j in (1,2):
                    row = next(lines,b"").split(b",")
                    need(len(row)==28 and row[:3]==[str(x).encode() for x in (p,j,p**j)],
                         "primary ID")
                S = list(map(int,row[8:16]))
                yes = matched(S,p)
                if full:
                    r = S[-1]+S[-1]%2
                    need(matched([r-i for i in reversed(S)],p,-1)==yes,"negative")
                if yes:
                    match.append(p)
                below += S[-1]<p
                low = min(Q(S[-1],p),low) if low is not None else Q(S[-1],p)
            primary = dict(matched=match,unmatched=len(ids)-len(match),
                           below_base=below,min_ratio=pair(low))
            same(data[name],dict(inputs=spec,primary=primary,**controls(ids)),name+" coverage")
        need(next(lines,None) is None,"extra ID")
    need(len(seen)==90604,"panel total")


def divisors(x):
    answer = [1]
    d = 2
    while d*d<=x:
        if x%d==0:
            power = 1
            prev = tuple(answer)
            while x%d==0:
                x //= d
                power *= d
                answer.extend(k*power for k in prev)
        d += 2 if d%2 else 1
    if x>1:
        answer.extend([k*x for k in answer])
    return answer


def independent_lines():
    yield [0,88,30,36,89,7,41,17],[0,118,76,42,112,6,90,28],4003,5102
    yield [900,170,-48,60,901,121,121,-61],[0,2288,2618,2730]*2,121739,2002
    # Solve the two coordinates of each pair together by Bezout.
    def dot(p,q,w,n):
        g = gcd(p,q)
        i = pow(p//g,-1,q//g)
        j = (g-i*p)//q
        z = (i*(n+q*w)+j*(n-p*w))
        if z%g:
            return None
        h = (z//g)%(2*n//g)
        if (p*h-q*w-n)%(2*n) or (q*h+p*w-n)%(2*n):
            return None
        return h,2*n//g
    for p,q in combinations(range(1,121),2):
        n = p*p+q*q
        for r in range(p+1,q):
            s = isqrt(n-r*r)
            if s<=r or r*r+s*s!=n or gcd(p,q,r,s)!=1:
                continue
            least = lcm(p*q,r*s)
            a,b = least//(p*q),least//(r*s)
            if (a*b)%2==0:
                continue
            delta = n*(b*b-a*a)
            for k in divisors(abs(delta)):
                j = delta//k
                if (j+k)%2:
                    continue
                W,Z = (j+k)//2,(j-k)//2
                first = dot(p,q,W,n)
                second = dot(r,s,Z,n)
                if first is None or second is None:
                    continue
                i,l = first
                u,v = second
                g = gcd(l,v)
                if (u-i)%g:
                    continue
                h = i+l*((u-i)//g*pow(l//g,-1,v//g)%(v//g))
                x,y = div(p*h-q*W,n),div(q*h+p*W,n)
                z,w = div(r*h-s*Z,n),div(s*h+r*Z,n)
                m = div(b*z*w-a*x*y,2)
                T = b*(r*w+s*z)-a*(p*y+q*x)
                if T and m%2 and gcd(m,T)==1:
                    # Inverse Hadamard, common offset fixed by the first position.
                    f = div(b+z+w-a-x-y,2)
                    c = [0,-x-y,-a-y,-a-x,f,f-z-w,f-b-w,f-b-z]
                    h0 = r+s-p-q
                    d = [0,-2*(p+q),-2*q,-2*p,h0,h0-2*(r+s),h0-2*s,h0-2*r]
                    yield c,d,m,T


def line_test(c,d,a,T,j,s):
    need(all(x%2==i//4 for i,x in enumerate(c)) and all(x%2==0 for x in d),"line parity")
    for e in range(1,4):
        for k in range(e+1):
            actual = comb(e,k)*sum((-1 if i<4 else 1)*x**(e-k)*y**k
                                     for i,(x,y) in enumerate(zip(c,d)))
            expected = 6*s*comb(j,k)*a**(j-k)*T**k if e==3 and k<=j else 0
            need(expected==actual,"moment coefficient")
    bad = set()
    for i,k in combinations(range(8),2):
        u,v = c[i]-c[k],d[k]-d[i]
        need(u!=0 or v!=0,"permanent collision")
        if v and u%v==0:
            bad.add(a+(u//v)*T)
    return list(map(str,sorted(bad)))


def verify_catalogue(data):
    classes = [set(),set()]
    short = {33:set(),169:set()}
    rows = []
    for c,d,m,T in independent_lines():
        a = m%abs(T)
        c = [x+(a-m)//T*y for x,y in zip(c,d)]
        d = [i if T>0 else -i for i in d]
        T = abs(T)
        same_slopes = Counter(d[4:])==Counter(d[:4])
        if not same_slopes:
            need(not set(d[4:]).intersection(d[:4]),"shared slope")
            for cap in short:
                if all(abs(T*(c[i]-c[j])-a*(d[i]-d[j]))<cap*T
                       for i,j in combinations(range(8),2)):
                    short[cap].update((k*pow(a,-1,T)%T,T) for k in (-1,1))
        bad = line_test(c,d,a,T,1,1)
        duals = []
        for s in (1,-1):
            r = pow(s*a,-1,T)
            classes[int(same_slopes)].add((r,T))
            X = [r*i+div(s-a*r,T)*j for i,j in zip(c,d)]
            Y = [T*i-a*j for i,j in zip(c,d)]
            exc = line_test(X,Y,r,T,2,s)
            duals.append(dict(x=s,a=str(r),bases=exc))
        rows.append(dict(c=list(map(str,c)),d=list(map(str,d)),a=str(a),T=str(T),
                         matched=same_slopes,original=bad,transfers=duals))
    rows.sort(key=lambda i:(i["T"],i["a"],i["c"],i["d"]))
    esc,match = classes
    def lst(cl):
        return [[str(a),str(m)] for a,m in sorted(cl)]
    need(all(a!=1 for a,m in esc|match),"escape class")
    total = independent_mass(esc|match)
    both = independent_mass(match)
    controls = [dict(cap=r,classes=lst(cl),lower=pair(independent_mass(cl)))
                for r,cl in short.items()]
    same(data,dict(bound=120,lines=rows,matched=lst(match),unmatched=lst(esc),
                   strict_slope_controls=controls,
                   period=str(lcm(*(m for a,m in esc|match))),miss="1",
                   matched_mass=pair(both),unmatched_mass=pair(independent_mass(esc)),
                   total=pair(total),marginal=pair(total-both)),"catalogue")



def verify_examples(data):
    words = []
    for p,w,name in ((3889,1,METHODS[2]),(10889,13,METHODS[2]),(10987,547,METHODS[2]),
                     (129404911,59,METHODS[0]),(129404911,487,METHODS[2])):
        need(isprime(p),"example prime")
        for s in (1,-1):
            words.append(direct(p,7,w,1,name,s))
    for p in (8737,3096461):
        need(isprime(p),"example prime")
        if p==8737:
            c,d,a,T = next(independent_lines())
            k = div(1-p*a,T)
            raw = [x*p+y*k for x,y in zip(c,d)]
        else:
            raw = positions((1,13,7,11),p,p*601,div(1-122400*p,601))
        for s in (1,-1):
            start = -min(raw)
            h = start+int((-1)**(start%2)!=s)
            S = sorted(x+h for x in raw)
            yes = matched(S,p,s)
            need(yes==(p==3096461),"example class")
            if yes:
                need(85943*S[-1]==14524538*p-8+(0 if s==1 else 85943),"exact offset")
            else:
                need(S[-1]<33*p,"escape degree")
            words.append(dict(base=str(p),target=str(s*p*p),shift=str(h),word=list(map(str,S)),
                              degree=str(S[-1]),weight=8,matched=yes,shared=yes,constant=yes,
                              method="first_threshold" if yes else "unmatched_line",
                              status="verified_word"))
    # Check that every parameter of both joint progressions avoids all collisions.
    p = 129404911
    T = 2002*lcm(59,487)
    need(T==57523466 and p%T==14357979,"joint progression")
    for ell,j in ((59,1),(487,2)):
        mod = 2002*ell
        a = p%mod
        def at(x):
            L,K = (ell,div(x-122400,ell)) if j==1 else (ell*x,div(1-122400*x,ell))
            need((K-1341*L)%2002==0,"joint congruence")
            return positions((1,13,7,11),1 if j==1 else x,L,K)
        c = at(a)
        d = [x-y for x,y in zip(at(a+mod),c)]
        need(not line_test(c,d,a,mod,j,1),"unexpected exception")
    same(data,dict(words=words,joint=[p%T,T],collision_parameters=[[],[]]),"example witnesses")


FILES = {"local.json","obstruction.json","examples.json","catalogue.json","caps.json",
         *(name+".json" for name,*_ in POP)}


def read(path):
    raw = path.read_bytes()
    obj = json.loads(raw)
    need(raw==canonical(obj),"noncanonical or duplicate JSON keys")
    return obj


def load_manifest(path):
    manifest = read(path)
    sources = {"cycle4/"+f.name:sha(f.read_bytes()) for f in HERE.glob("*.py")}
    sources["jets/families.py"] = sha((HERE.parent/"jets"/"families.py").read_bytes())
    same(manifest,dict(schema=1,cycle=4,baseline=SEAL,source=sources,status="complete",
                       grid="base bit length, both signs, no fallback",files=manifest["files"]),
         "manifest header or source")
    need(set(manifest["files"])==FILES,"missing or unexpected shard")
    out = {}
    for name in sorted(FILES):
        item = read(path.parent/name)
        buf = canonical(item)
        same(manifest["files"][name],dict(bytes=len(buf),sha256=sha(buf)),name+" fingerprint")
        out[name] = item
    return out


def verify(path,full=False,compare=None):
    records = load_manifest(path)
    if compare is not None:
        other = compare/"manifest.json"
        same(read(path),read(other),"replay manifest")
        same(records,load_manifest(other),"replay files")
    verify_examples(records["examples.json"])
    verify_caps(records["caps.json"])
    verify_obstruction(records["obstruction.json"],records["caps.json"])
    verify_local(records["local.json"])
    verify_catalogue(records["catalogue.json"])
    verify_panels({k:records[k+".json"] for k,*_ in POP},full)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest",type=Path)
    parser.add_argument("--compare",type=Path,help="independently regenerated directory")
    parser.add_argument("--full",action="store_true",help="also verify reflected Cycle 3 primaries")
    args = parser.parse_args()
    try:
        verify(args.manifest,args.full,args.compare)
    except (Exception,KeyboardInterrupt) as exc:
        print("INCOMPLETE OR INVALID",type(exc).__name__,exc,file=sys.stderr)
        return 1
    print("PASS | 90604 IDs | three grids | 7 caps | 80 templates | 222812 quadruples | 32 lines")
    return 0


if __name__=="__main__":
    sys.exit(main())
