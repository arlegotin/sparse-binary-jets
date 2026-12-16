"""Independent finite evidence checker. No production imports. Fail also under -O."""
import argparse
import gzip
import hashlib
import json
import math
from math import comb, gcd, isqrt, prod
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
RECORD = struct.Struct("<9I")


def need(ok,message):
    if not ok:
        raise ValueError(message)


def dec(v):
    need(type(v) is str and v and v.isascii(),"decimal string")
    digits=v[1:] if v.startswith("-") else v
    need(digits.isdecimal() and (v=="0" or digits[0]!="0"),"noncanonical number")
    if len(digits)<600:
        return int(v)
    from decimal import Decimal
    return int(Decimal(v))


def encoded(data):
    return (json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def read(path):
    raw = path.read_bytes()
    obj = json.loads(raw)
    need(raw==encoded(obj),"noncanonical JSON or duplicate keys")
    return obj


def check(s,m,pattern=None):
    need(type(m) is int and m%2 and len(s)==8,"target or cardinality")
    need(all(type(k) is int for k in s) and s[0]>=0 and all(x<y for x,y in zip(s,s[1:])),
         "positions")
    odd = [k for k in s if k%2]
    even = [k for k in s if not k%2]
    need(len(odd)==4 and sum(odd)==sum(even) and
         sum(k*k for k in odd)==sum(k*k for k in even) and
         sum(k**3 for k in odd)-sum(k**3 for k in even)==6*m,"power moments")
    if pattern:
        a,b,c,sig = pattern
        need(all(type(x) is int for x in pattern) and sig in (-1,1),"pattern sign")
        gaps = sorted(sig*v for v in (a+b+c,a-b-c,b-a-c,c-a-b))
        from itertools import permutations
        need(any(sorted(x-y for x,y in zip(order,even))==gaps
                 for order in permutations(odd)),"paired differences")
    return s[-1]


def taylor(s,m):
    need([sum((1-2*((k-j)&1))*comb(k,j) for k in s) for j in range(4)]==[0,0,0,m],
         "binomial coefficients")


def both(s,m,sharp=True,pattern=None):
    d = check(s,m,pattern)
    R = d+(d&1)
    reverse = [R-x for x in reversed(s)]
    e = check(reverse,-m)
    taylor(s,m)
    taylor(reverse,-m)
    if sharp:
        need(37*R**3<=1310**3*abs(m),"even ceiling")
    return d,e


def binomial_stream(stream,limit):
    seen = bytearray((limit+1)//2)
    digest = hashlib.sha256()
    for _ in range(len(seen)):
        b = stream.read(36)
        need(len(b)==36,"truncated")
        digest.update(b)
        m,*s = RECORD.unpack(b)
        need(m%2 and m<=limit and not seen[m//2],"stream IDs")
        seen[m//2] = 1
        R = s[-1]+(s[-1]&1)
        need(all(x<y for x,y in zip(s,s[1:])) and 37*R**3<=1310**3*m,"stream word")
        taylor(s,m)
        taylor([R-x for x in s],-m)
    need(not stream.read(1) and all(seen),"coverage")
    return digest.hexdigest()


# Independent enumeration for the hard exclusion. Use trial division, a
# quadratic extension for prime roots and symmetric CRT projections.
from functools import lru_cache
from itertools import product, permutations
from collections import Counter


@lru_cache(maxsize=1)
def primes():
    top=20000000
    composite=bytearray(top//2)
    for k in range(3,isqrt(top)+1,2):
        if not composite[k//2]:
            start=k*k//2
            composite[start::k]=b'\1'*len(range(start,len(composite),k))
    return [2]+[2*i+1 for i in range(1,len(composite)) if not composite[i]]


@lru_cache(maxsize=4096)
def trial(n):
    need(1<=n<=20000000**2,"trial range")
    rem=n
    fac={}
    for q in primes():
        if q*q>rem:
            break
        while rem%q==0:
            rem//=q
            fac[q]=fac.get(q,0)+1
    if rem>1:
        fac[rem]=1
    need(prod(p**e for p,e in fac.items())==n,"trial factors")
    return fac


def prime_roots(d,q):
    if q<64 or d%q==0:
        return [r for r in range(q) if (r*r-d)%q==0] if q<64 else [0]
    if pow(d,(q-1)//2,q)==q-1:
        return []
    a=0
    while pow((a*a-d)%q,(q-1)//2,q)!=q-1:
        a+=1
    z=(a*a-d)%q
    x,y=1,0
    for bit in bin((q+1)//2)[2:]:
        x,y=(x*x+z*y*y)%q,2*x*y%q
        if bit=="1":
            x,y=(a*x+z*y)%q,(a*y+x)%q
    need(not y and (x*x-d)%q==0,"extension root")
    return [x,q-x]


def all_middle(D,t):
    mod=4*abs(t)
    pieces=[]
    # Factor the odd part only. In the largest panel 4|t| can exceed
    # the square of our sieve range, whereas its odd part cannot.
    two=mod&-mod
    factors={2:two.bit_length()-1,**trial(mod//two)}
    need(prod(p**e for p,e in factors.items())==mod,"root modulus")
    for q,e in factors.items():
        local=prime_roots(D,q)
        power=q
        for _ in range(1,e):
            nxt=[]
            for r in local:
                if 2*r%q:
                    digit=((D-r*r)//power*pow(2*r,-1,q))%q
                    nxt.append(r+power*digit)
                elif (D-r*r)%(power*q)==0:
                    nxt.extend(range(r,power*q,power))
            local=nxt
            power*=q
        if not local:
            return []
        other=mod//power
        pieces.append([r*other*pow(other,-1,power) for r in local])
    ans=sorted({sum(v)%(mod//2) for v in product(*pieces)})
    need(2*len(ans)==prod(map(len,pieces)) and all((b*b-D)%mod==0 for b in ans),"CRT")
    return ans


def disc(h):
    a,b,c=h
    return (a*a+b*b+c*c)**2-4*(a*a*b*b+b*b*c*c+c*c*a*a)


def admissible(h,H,orbit):
    a,b,c=h
    D=disc(h)
    return (1<=a<=b<=c<=H and sum(h)%2 and gcd(prod(h),D)==1 and
            (not orbit or (a+b<c and isqrt(D)**2!=D)))


def initial(h):
    a,b,c=h
    g=gcd(a,b)
    i=next(i for i in range(b) if (c*g-i*a)%b==0)
    u,v=(b//g,-a//g,0),(i,(c*g-i*a)//b,-g)
    def pair(U,V):
        x,y,z=U
        l,m,n=V
        return a*(y*n+z*m)+b*(x*n+z*l)+c*(x*m+y*l)
    f=pair(u,u)//2,pair(u,v),pair(v,v)//2
    need(f[1]**2-4*f[0]*f[2]==disc(h) and gcd(*f)==1,"initial form")
    return f


def is_reduced(f,D):
    a,b,_=f
    return 0<b and b*b<D and (2*abs(a)+b)**2>D and (2*abs(a)-b)**2<D


def next_form(f,D):
    a,b,c=f
    end=max(isqrt(D),abs(c))
    middle=end-(end+b)%(2*abs(c))
    k,rem=divmod(middle+b,2*c)
    last,r=divmod(middle**2-D,4*c)
    need(not rem and not r and last==a-b*k+c*k*k,"improper neighbor")
    return c,middle,last


def start_form(f,D):
    while not is_reduced(f,D):
        f=next_form(f,D)
    return f


def complete_cycle(f,D):
    first=start_form(f,D)
    path=[first]
    while True:
        other=next_form(path[-1],D)
        if other==first:
            return path
        need(is_reduced(other,D) and other not in path,"open cycle")
        path.append(other)


def verify_negative(proof,m=468253**2,H=39):
    need(dec(proof["m"])==m and proof["height"]==H and proof["signs"]==[1,-1],
         "exclusion scope")
    hs=[(a,b,c) for c in range(1,H+1) for b in range(1,c) for a in range(1,b+1)
        if admissible((a,b,c),H,True)]
    need(len(proof["patterns"])==len(hs),"family coverage")
    counts=Counter()
    for h,row in zip(hs,proof["patterns"],strict=True):
        label,f,period,pos,neg=row
        D=disc(h)
        F=initial(h)
        path=complete_cycle(F,D)
        a,b,c=h
        # A cyclic change of coordinates gives a second oriented basis.
        need(start_form(initial((b,c,a)),D) in path,"alternate lattice orientation")
        need(encoded(row[:3])==encoded([h,F,path]),"family, form or period")
        for raw,record in ((m,pos),(-m,neg)):
            counts.update(["cycles","signed","factorizations"])
            n=raw-prod(h)
            need(n!=0,"unexpected zero case")
            factors=trial(abs(n))
            gs=sorted(prod(v) for v in product(*[[q**i for i in range(1+e//2)]
                                                   for q,e in factors.items()]))
            need(encoded(sorted(r[0] for r in record))==encoded(gs),"square divisor list")
            for g,entries in record:
                counts["g"]+=1
                t=n//(g*g)
                roots=all_middle(D,t)
                need(encoded([e[0] for e in entries])==encoded(roots),"root list")
                for beta,cert in entries:
                    counts["roots"]+=1
                    G=t,beta,(beta*beta-D)//(4*t)
                    if gcd(*G)!=1:
                        counts["nonprimitive"]+=1
                        need(cert is None,"content")
                        continue
                    counts["primitive" if g==1 else "imprimitive_rep"]+=1
                    rep=start_form(G,D)
                    need(encoded(cert)==encoded(rep) and rep not in path,"proper equivalence")
    need(encoded(proof["stats"])==encoded(counts),"coverage counters")
    return dict(counts)


def decompress(path):
    blob=gzip.decompress(path.read_bytes())
    rec=json.loads(blob)
    need(blob==encoded(rec),"noncanonical evidence")
    return rec


RANGES=dict(frozen=(2,100000,1), holdout=(100000,500000,1),
            large=(1000000,10000000,100), prefix=(500000,1000000,1),
            prospective=(10000000,20000000,97))


@lru_cache(maxsize=6)
def population(name):
    if name=="retrospective":
        return sum((population(k) for k in ("frozen","holdout","large")),[])
    l,r,k=RANGES[name]
    return [p for p in primes() if l<p<=r][k-1::k]


def populations(folder):
    obj=read(folder/"plan.json")
    for name,I in RANGES.items():
        ps=population(name)
        need(obj["populations"][name]==dict(interval=list(I),count=len(ps),first=ps[0],
            last=ps[-1],sha256=sha(encoded(ps))),"panel fingerprint")
    return obj["design"]


def csv_rows(folder,name,stats):
    raw=gzip.decompress((folder/(name+".csv.gz")).read_bytes())
    need(sha(raw)==stats["sha256"] and raw.endswith(b"\n") and
         raw.count(b"\n")==stats["rows"],"record hash or cardinality")
    for line in raw.split(b"\n")[:-1]:
        yield line.decode("ascii").split(",")


def targets(panel):
    return ((p,j,p**j) for p in population(panel) for j in (1,2))


def verify_orbit(folder):
    report=read(folder/"orbit.json")
    design=populations(folder)
    code={n:sha((ROOT/n).read_bytes()) for n in ("orbit.py","orbit_run.py","model.py","plan.py")}
    ps=population("retrospective")
    need(code==report["code"] and sha(encoded([design,ps,code]))==report["key"],"orbit version")
    need(report["expected"]==report["completed"]==(len(ps)+999)//1000,"orbit shards")
    heights={}
    bits=[]
    for key,line in zip(targets("retrospective"),csv_rows(folder,"orbit",report),strict=True):
        p,j,m,a,b,c,sig,*s=map(dec,line)
        need(key==(p,j,m) and admissible((a,b,c),40,True),"orbit slot")
        both(s,m,False,(a,b,c,sig))
        bits.append(s[-1].bit_length())
        heights[p,j]=c
        if m==468253**2:
            need((a,b,c,sig)==(9,30,40,-1),"height 40 example")
    coverage={}
    for H in (8,12,16,20,24,28,32,36,39,40):
        A,B=({p for p in ps if heights[p,j]<=H} for j in (1,2))
        coverage[str(H)]=[len(A),len(B),len(A&B)]
    need(coverage==report["coverage"] and len(bits)==94794 and max(bits)==report["max_bits"]
         and sum(b>63 for b in bits)==report["wide"],"height statistics")
    return coverage


def evidence(r,m,limit,sharp=False,allow_dense=False):
    need(len(r)==12,"candidate length")
    if not any(r):
        return None
    h=r[:3]
    if any(r[:4]):
        need(admissible(h,limit,False),"inadmissible label")
        pattern=r[:4]
    else:
        need(allow_dense,"missing pattern")
        pattern=None
    s=r[4:]
    both(s,m,sharp,pattern)
    return s


def batch_header(record,n,h,l,types,filters,policy,choice,hits):
    need(record["status"]=="complete" and record["expected"]==record["completed"]==(n+999)//1000
         and record["attempts"]==n and record["hits"]==hits
         and record["args"]==list(map(str,[h,l,types,filters,policy,choice])),"batch contract")


def paired(ps,d):
    a={p for p in ps if p in d}
    b={p for p in ps if p*p in d}
    return [len(a),len(b),len(a&b)]


def ranks(numbers):
    a=sorted(numbers)
    if not a:
        return []
    return [a[(len(a)+1)//2-1],a[(len(a)*19+19)//20-1],a[-1]]


def sizes(rows):
    from fractions import Fraction
    d={m:s[-1] for m,s in rows.items()}
    ratios=ranks((Fraction(x**3,m),x,m) for m,x in d.items())
    return dict(count=len(rows),degree=ranks(d.values()),
                reflected=ranks(d[m]+d[m]%2-s[0] for m,s in rows.items()),
                degree_bits=ranks(k.bit_length() for k in d.values()),
                total_bits=ranks(sum(k.bit_length() for k in s) for s in rows.values()),
                ratio=[[str(x),str(m)] for _,x,m in ratios],
                over=sum(37*(x+x%2)**3>1310**3*m for m,x in d.items()))


def changes(new,old):
    delta=[new[m][-1]-s[-1] for m,s in old.items() if m in new]
    return dict(shorter=sum(v<0 for v in delta),longer=sum(v>0 for v in delta),
                tied=sum(v==0 for v in delta),delta=list(map(str,ranks(delta))),
                gained=len(new)-len(delta),lost=len(old)-len(delta))


def controls(name,ps,primary,low):
    folder=ROOT.parent/"cycle2/results"
    old={}
    pinned={}
    data=json.loads(gzip.decompress((folder/(name+".json.gz")).read_bytes()))
    for p,row in zip(ps,data["rows"],strict=True):
        need(dec(row[0])==p,"legacy ID")
        for m,side in zip((p,p*p),row[1:],strict=True):
            for dest,key in ((old,side[-1]),(pinned,"control")):
                if key:
                    hit=side[2].get(key)
                    if hit:
                        s=list(map(dec,hit["support"]))
                        check(s,m)
                        dest[m]=s
    best=dict(primary)
    for m in primary:
        best[m]=min((d[m] for d in (old,low,primary) if m in d),key=lambda s:(s[-1],s))
    return dict(legacy=paired(ps,old),control=paired(ps,pinned),combined=paired(ps,best),
                primary_vs_legacy=changes(primary,old),combined_vs_legacy=changes(best,old),
                combined_vs_control=changes(best,pinned))


def verify_panel(folder,name):
    report=read(folder/(name+".json"))
    P=100000000 if name=="prospective" else 10000000
    ps=population(name)
    need(report["inputs"]==sha(encoded(ps)) and report["P"]==P,"input list")
    counts=Counter()
    main={}
    low={}
    rescues=[]
    for key,line in zip(targets(name),csv_rows(folder,name,report),strict=True):
        p,j,m=map(dec,line[:3])
        method=line[3]
        need((p,j,m)==key and ((method=="dense" and m<=P) or
             (method in ("pass3","pass12") and m>P and j==2)),"ID or method")
        counts[method]+=1
        if method=="pass12":
            rescues.append(p)
        r=list(map(dec,line[4:]))
        need(len(r)==24 and (any(r[:4])==(m>P)),"stage fields")
        main[m]=evidence(r[:12],m,256,True,m<=P)
        need(main[m] is not None,"missing sharp solution")
        small=evidence(r[12:],m,64)
        if small:
            low[m]=small
    need(counts==report["stages"] and report["misses"]==[],"panel coverage")
    B=report["batches"]
    need(set(B)==({"low","pass3","pass12"} if rescues else {"low","pass3"}),"batches")
    batch_header(B["low"],2*len(ps),64,3,7,3,"any","first",len(low))
    batch_header(B["pass3"],counts["pass3"]+len(rescues),256,3,7,3,"sharp","first",counts["pass3"])
    if rescues:
        batch_header(B["pass12"],len(rescues),256,12,7,3,"sharp","first",len(rescues))
    groups=("frozen","holdout","large") if name=="retrospective" else (name,)
    for group in groups:
        keys=population(group)
        part={m:main[m] for p in keys for m in (p,p*p)}
        stats=dict(primary=paired(keys,part),low=paired(keys,low),
                   columns=[sizes({p**j:main[p**j] for p in keys}) for j in (1,2)])
        if name=="retrospective":
            stats.update(controls(group,keys,part,low))
        need(stats==report["populations"][group],"measurements")
    print(name,len(ps),"verified pairs, rescued",rescues,flush=True)
    return low


def verify_short(folder):
    report=read(folder/"short.json")
    short={}
    max_even=[0,0]
    max_c=0
    repairs=0
    for key,line in zip(targets("retrospective"),csv_rows(folder,"short",report),strict=True):
        p,j,m,*r=map(dec,line)
        need((p,j,m)==key and len(r)==24,"repair ID")
        s=evidence(r[:12],m,256,False,j==1)
        need(s is not None,"missing initial word")
        short[m]=s
        fail=37*(s[-1]+s[-1]%2)**3>1310**3*m
        need(fail==any(r[12:]),"repair condition")
        if fail:
            s=evidence(r[12:],m,256,True,m<=10000000)
            repairs+=1
            max_c=max(max_c,r[14])
        max_even[j-1]=max(max_even[j-1],s[-1]+s[-1]%2)
    need(report["repairs"]==repairs and report["max_c"]==max_c and
         report["max_even"]==max_even,"repair counts")
    for group in ("frozen","holdout","large"):
        need(report["summary"][group]==[sizes({p**j:short[p**j] for p in population(group)})
             for j in (1,2)],"short measurements")
    print(repairs,"verified repairs",flush=True)


def verify_ablation(folder,low):
    report=read(folder/"ablation.json")
    rows=csv_rows(folder,"ablation",report)
    group=population("holdout")
    hits=[{}, {}, {}]
    for p,j,m in targets("holdout"):
        target,*r=map(dec,next(rows))
        need(target==m and len(r)==36,"type slot")
        candidates=[]
        for i in range(3):
            block=r[12*i:12*i+12]
            s=evidence(block,m,64)
            if s:
                D=disc(block[:3])
                need(i==(0 if D<0 else 1+int(isqrt(D)**2==D)),"wrong discriminant class")
                hits[i][m]=s
                candidates.append(s)
        need((m in low)==bool(candidates) and (not candidates or low[m] in candidates),"type union")
    need([paired(group,d) for d in hits+[low]]==report["by_type"],"type comparison")
    early,late={},{}
    for p in population("frozen")[:256]:
        for m in (p,p*p):
            target,*r=map(dec,next(rows))
            need(m==target and len(r)==24,"continuation ID")
            a,b=evidence(r[:12],m,32),evidence(r[12:],m,32)
            need(bool(a)==bool(b) and (not a or (b[-1],b)<=(a[-1],a)),"best policy")
            if a:
                early[m],late[m]=a,b
    need(next(rows,None) is None and report["continued"]==changes(late,early),"ablation totals")
    for i in range(4):
        batch_header(report["batches"]["filter"+str(i)],512,32,3,7,i,"any","first",len(early))


def compile_check(name,tmp):
    import os
    target=tmp/name
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-DNDEBUG",
                    str(ROOT/(name+".cpp")),"-o",str(target)],check=True)
    return target


def lower(folder,tmp):
    r=read(folder/"lower.json")
    both(r["positive"],37)
    both(r["negative"],-37)
    need(r["positive"][-1]==r["negative"][-1]==1310 and r["cap"]==1309,"degree boundary")
    tool=compile_check("check_37",tmp)
    data=list(map(int,subprocess.check_output([tool]).split()))
    need(data==[r[k] for k in ("triples","norms","differences","sums")]==
         [11601851,194722,0,0],"lower certificate")
    examples=read(folder/"degrees.json")
    need([ex["m"] for ex in examples]==[257,66049,37,16673],"degree examples")
    for ex in examples:
        m=ex["m"]
        d=check(ex["positive"],m)
        need(check(ex["negative"],-m)==d,"opposite optimum")
        if m!=37:
            data=subprocess.check_output([tool,str(m),str(d-1)]).split()
            need(list(map(int,data[-2:]))==[0,0],"signed product bound")
        else:
            need(d==1310,"37 optimum")


def intervals(folder,tmp,full,binomial):
    if full:
        gen=compile_check("interval",tmp)
        checker=compile_check("check_interval",tmp)
        bounds=compile_check("limits",tmp)
        need(subprocess.check_output([bounds]).split()==[b"435734",b"52677670762"],"width")
    for P in (10000000,100000000):
        r=read(folder/f"interval-{P}-sharp.json")
        need([r["limit"],r["H"],r["L"],r["policy"],r["counts"]["missing"]]==
             [P,256,64,"sharp",0] and r["checked"]["count"]==P//2,"interval scope")
        for m,s in r["fixtures"].items():
            both(s,dec(m))
        if not full:
            continue
        selected={int(m):s for m,s in r["fixtures"].items()}
        names=("prospective",) if P==100000000 else ("retrospective","prefix")
        for name in names:
            for row in csv_rows(folder,name,read(folder/(name+".json"))):
                if row[3]=="dense":
                    m=dec(row[2])
                    s=list(map(dec,row[8:16]))
                    need(selected.setdefault(m,s)==s,"inconsistent projection")
        pick=tmp/"pick"
        pick.write_text("".join(str(m)+"\n" for m in sorted(selected)))
        digest=hashlib.sha256()
        with (tmp/"selected").open("wb") as file, subprocess.Popen(
                [gen,str(P),"256","64","sharp"],stdout=subprocess.PIPE,stderr=subprocess.PIPE) as src, \
                subprocess.Popen([checker,str(P),pick,"sharp"],stdin=subprocess.PIPE,
                                 stderr=subprocess.PIPE,stdout=file) as dst:
            for chunk in iter(lambda:src.stdout.read(1<<20),b""):
                digest.update(chunk)
                dst.stdin.write(chunk)
            dst.stdin.close()
            counts=src.stderr.read().split()
            checks=dst.stderr.read().split()
            need(src.wait()==0 and dst.wait()==0,"generator or checker failed")
        need(digest.hexdigest()==r["sha256"],"stream digest")
        need(list(map(int,counts))==[r["counts"][k] for k in
                "missing last_c forms zero_A points collisions over max".split()],"generator totals")
        need(list(map(int,checks))==[r["checked"][k] for k in
                "count positive negative equal".split()],"moment totals")
        payload=(tmp/"selected").read_bytes()
        need(sha(payload)==r["selection"] and len(payload)==len(selected)*36 and
             {m:s for m,*s in RECORD.iter_unpack(payload)}==selected,"selection records")
        print(P//2,"odd magnitudes regenerated and checked on both signs",flush=True)
        if binomial and P==10000000:
            with subprocess.Popen([gen,str(P),"256","64","sharp"],
                                  stdout=subprocess.PIPE,stderr=subprocess.PIPE) as src:
                need(binomial_stream(src.stdout,P)==r["sha256"] and src.wait()==0,"Taylor stream")
            print("Taylor pass complete",flush=True)



def unit_minimal(D,r,s):
    """Audit the proposed unit by rational Euclidean division alone."""
    need(D>16 and r>0 and s>0 and r*r-D*s*s==4,"Pell identity")
    a,b=r,s
    p,q,P,Q=0,1,1,0
    while b:
        k,rem=divmod(a,b)
        p,P=P,p+k*P
        q,Q=Q,q+k*Q
        for scale in (1,2):
            need(not (scale*Q<s and scale**2*(P*P-D*Q*Q)==4),"smaller unit")
        a,b=b,rem


def layer40(m):
    """Return all proper classes newly attained in the 40th layer."""
    classes={}
    count=0
    for b in range(1,40):
        for a in range(1,b+1):
            h=a,b,40
            if not admissible(h,40,True):
                continue
            count+=1
            D=disc(h)
            path=complete_cycle(initial(h),D)
            for sign in (1,-1):
                n=sign*m-prod(h)
                fac=trial(abs(n))
                for powers in product(*(range(1+e//2) for e in fac.values())):
                    g=prod(q**e for q,e in zip(fac,powers))
                    t=n//g**2
                    for beta in all_middle(D,t):
                        G=t,beta,(beta*beta-D)//(4*t)
                        if gcd(*G)==1 and start_form(G,D) in path:
                            classes[h,sign,g,beta]=G
    need(count==66,"height 40 pattern count")
    return classes


def central_word(h,x,y,sig):
    # The original oriented kernel for (9,30,40) has columns
    # (10,-3,0) and (0,4,-3).
    need(h==(9,30,40),"unexpected extra pattern")
    z=10*x,-3*x+4*y,-3*y
    def group(sign):
        X=[zi+sign*hi for zi,hi in zip(z,h)]
        return [sum(X)]+[2*i-sum(X) for i in X]
    e,o=group(-sig),group(sig)
    start=-min(e+o)
    while (start+e[0])%4:
        start+=1
    return sorted((i+start)//2 for i in e+o)


def verify_minimum(cert):
    # Assumes verify_negative has already settled all heights below 40.
    m=468253**2
    need(dec(cert["m"])==m and cert["height"]==40,"minimum scope")
    classes=layer40(m)
    need(len(classes)==2,"number of surviving classes")
    bounds={}
    for target in (m,-m):
        item=cert["best"][str(target)]
        word=list(map(dec,item["support"]))
        d=check(word,target,(*item["h"],item["sigma"]))
        need(dec(item["degree"])==d,"minimum degree")
        bounds[target]=d
    minima={m:[],-m:[]}
    for row in cert["orbits"]:
        h=tuple(row["h"])
        g,sig=row["g"],row["sigma"]
        key=h,sig,g,dec(row["beta"])
        need(key in classes,"missing or duplicate class")
        G=classes.pop(key)
        A,B,C=initial(h)
        d=disc(h)
        r,s=map(dec,row["unit"])
        unit_minimal(d,r,s)
        a,b,c,e=map(dec,row["matrix"])
        need(a*e-b*c==1 and (A*a*a+B*a*c+C*c*c,
             2*A*a*b+B*(a*e+b*c)+2*C*c*e,A*b*b+B*b*e+C*e*e)==G,"equivalence certificate")
        x,y=g*a,g*c
        def size(x,y):
            return 100*x*x+(4*y-3*x)**2+9*y*y
        for v in (s,-s):
            u=((r-B*v)*x-2*C*v*y)//2
            w=(2*A*v*x+(r+B*v)*y)//2
            need(size(u,w)>max(size(x,y),3*max(bounds.values())**2),"unproved tail")
        for orientation in (1,-1):
            for sign in (1,-1):
                word=central_word(h,orientation*x,orientation*y,sign*sig)
                check(word,m*sign)
                minima[m*sign].append((word[-1],word))
    need(not classes,"uncovered orbit")
    for target in minima:
        need(min(minima[target])==(bounds[target],list(map(dec,cert["best"][str(target)]["support"]))),
             "minimum or tie rule")
    return bounds[m]


PANELS=("retrospective","prefix","prospective")
SEARCHES=(*PANELS,"short","ablation","orbit","orbit-prefix","orbit-prospective")
JOBS=(*SEARCHES,"lower","interval-10000000-sharp","interval-100000000-sharp")


def verify_comparison(folder):
    summary=read(folder/"comparison.json")
    for name in PANELS:
        file="orbit" if name=="retrospective" else "orbit-"+name
        report=read(folder/(file+".json"))
        primary={}
        other={}
        heights={}
        if name!="retrospective":
            code={n:sha((ROOT/n).read_bytes()) for n in
                  ("orbit.py","orbit_run.py","model.py","plan.py","extensions.py")}
            ps=population(name)
            need(report["expected"]==report["completed"]==(len(ps)+999)//1000,"extension jobs")
            need(code==report["code"] and
                 report["key"]==sha(encoded([populations(folder),name,ps,code])),"extension key")
        pairs=csv_rows(folder,name,read(folder/(name+".json")))
        for key,row,box in zip(targets(name),csv_rows(folder,file,report),pairs,strict=True):
            p,j,m,a,b,c,sig,*s=map(dec,row)
            need(key==(p,j,m) and dec(box[2])==m,"paired ID")
            if name!="retrospective":
                need(admissible((a,b,c),40,True),"extra orbit pattern")
                both(s,m,False,(a,b,c,sig))
            heights[m]=c
            primary[m]=list(map(dec,box[8:16]))
            other[m]=s
        if name!="retrospective":
            height=max(heights.values())
            critical=min(m for m,h in heights.items() if h==height)
            need(report["height"]==height and dec(report["critical"])==critical,"critical square")
            verify_negative(decompress(folder/(file+".negative.json.gz")),critical,height-1)
            print(name,"exact required height",height,"critical",critical,flush=True)
        for group in (("frozen","holdout","large") if name=="retrospective" else (name,)):
            for j in (1,2):
                new={p**j:primary[p**j] for p in population(group)}
                old={m:other[m] for m in new}
                metrics=sizes(old)
                for k in ("degree","reflected"):
                    metrics[k]=list(map(str,metrics[k]))
                need(summary[group][j-1]==dict(orbit=metrics,box_vs_orbit=changes(new,old)),
                     "paired comparison")



def payloads(folder):
    names=["plan.json","exclusion.json.gz","minimum.json","comparison.json","degrees.json",
           "orbit-prefix.negative.json.gz","orbit-prospective.negative.json.gz"]
    names+=[s+".json" for s in JOBS]+[s+".csv.gz" for s in SEARCHES]
    for name in names:
        b=(folder/name).read_bytes()
        if name.endswith(".gz"):
            b=gzip.decompress(b)
        yield name,dict(bytes=len(b),sha256=sha(b))


def verify_manifest(manifest,compare=None):
    v=read(manifest)
    folder=manifest.parent
    need(v["schema"]==1 and v["baseline"]=="9bd9c3692a6d6ba127befa3edd3b479e5949a7f9"
         and v["workers"]==3 and v["shard"]==1000,"manifest version")
    need(sha((ROOT.parent/"cycle2/results/manifest.json").read_bytes())==
         "b5575d40b7b6d59ad29d5f0f3e62a78a8eb431ec395d6331354084cde912b4fa","baseline manifest")
    code={p.name:sha(p.read_bytes()) for p in ROOT.iterdir() if p.suffix in (".cpp",".hpp",".py")}
    need(v["sources"]==code and v["files"]==dict(payloads(folder)),"fingerprints")
    if compare:
        need(v["files"]==dict(payloads(compare)),"independent reproduction differs")
    for job in JOBS:
        info=read(folder/(job+".time.json"))
        if job in SEARCHES:
            need(info["workers"]==v["workers"],"worker provenance")
            for attempt in info.get("batches",{}).values():
                need(attempt.get("workers",3)==3,"batch workers")
        meta=read(folder/(job+".json"))
        for r in meta.get("batches",{}).values():
            if "attempts" in r:
                need(r["status"]=="complete" and r["completed"]==r["expected"]==
                     (r["attempts"]+999)//1000,"missing partition")
    return folder


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest",type=Path)
    parser.add_argument("--full",action="store_true",help="also rebuild both dense streams")
    parser.add_argument("--binomial",action="store_true",help="add the full and 10M Taylor passes")
    parser.add_argument("--compare",type=Path,help="also compare raw payloads in another directory")
    args=parser.parse_args()
    folder=verify_manifest(args.manifest,args.compare)
    populations(folder)
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        lower(folder,tmp)
        print("degree 1309 exhausted, both signs attained at 1310",flush=True)
        verify_negative(decompress(folder/"exclusion.json.gz"))
        print("1606 signed exclusions, height 40 coverage",verify_orbit(folder)["40"],flush=True)
        print("minimum in H(40)",verify_minimum(read(folder/"minimum.json")),flush=True)
        low=verify_panel(folder,"retrospective")
        verify_panel(folder,"prefix")
        verify_panel(folder,"prospective")
        verify_short(folder)
        verify_ablation(folder,low)
        verify_comparison(folder)
        intervals(folder,tmp,args.full or args.binomial,args.binomial)
    if not (args.full or args.binomial):
        print("Dense streams checked on projections and fixtures only. Use --full for every ID.")
    print("PASS")


if __name__=="__main__":
    main()
