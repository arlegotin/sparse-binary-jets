"""Standalone evidence checker. Python -I -O is supported. No project imports."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
import gzip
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
        require(row["method"]=="explicit" and canonical(row["budget"])==canonical({"pairs":1}),
                "example metadata")
        require((number(row["L"]),number(row["K"]),small(row["sigma"]))==
                [(53,9011,1),(31,-11612249119,-1)][j-1],"example factors")
        check_split(row,p**j)
        f = row["family"]
        require(f["L"]==row["L"] and f["t"]==row["t"] and not family(f),"exceptions")
        require((row["sigma"]*p**j-number(f["first"]))%number(f["step"])==0,"residue")
    H = lcm(*(number(row["family"]["step"]) for row in data["rows"]))
    g = gcd(H,102272038)
    require(H==number(data["modulus"])==3289286 and gcd(H,p)==1,"joint class")
    require(g==number(data["old_gcd"]) and (p-42363935)%g!=0,"overlap")
    classes = [n for n in range(69453,H,106106) if (-n*n)%62062==45737]
    require(classes==[599983,1342725],"other square root")
    for n in classes:
        require(gcd(n,H)==1 and (n-42363935)%g and (n+42363935)%g,"additional class")
    require(family(data["collision"])=={60},"collision regression")
    check_split(data["nonunit"],5927)
    require(gcd(number(data["nonunit"]["L"]),number(data["nonunit"]["H"]))==7,
            "nonunit witness")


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
    require(small(data["schema"])==1 and data["status"]=="local_eligibility" and len(data["rows"])==80,"size")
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


# Below this line, independently replay every split search and cross-check controls.

PANELS = {"frozen":(2,100000,1),"holdout":(100000,500000,1),
          "large":(1000000,10000000,100)}
MODES = ["one","prime","positive","frozen","proof","practical"]
COLUMNS = ["templates","mod_reject","zero","factor_tests","trials","nondivisor",
           "wrong_class","collisions","hits","unit_hits","cutoff"]
BASE = "641edf07ceecbafd274b43673ab1900927c4c60de07f7ba17aa1c2a036f8989f"


def sha(b):
    return sha256(b).hexdigest()


def canonical(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def parse(b):
    data = json.loads(b)
    require(canonical(data)==b,"noncanonical document or duplicate keys")
    return data


def population(name):
    lo,hi,step = PANELS[name]
    # Odd-only sieve. Entry i stands for 2i+1.
    composite = bytearray((hi+1)//2)
    for i in range(1,(isqrt(hi)+1)//2):
        if not composite[i]:
            q = 2*i+1
            first = q*q//2
            composite[first::q] = b"\1"*len(range(first,len(composite),q))
    ps = [2*i+1 for i in range((lo+1)//2,len(composite)) if not composite[i]][step-1::step]
    report = dict(interval=list(PANELS[name]),count=len(ps),first=ps[0],last=ps[-1],
                  sha256=sha(canonical(ps)))
    return ps,report


def menu(bits):
    return [t for t in range(7,bits+1) if t%4==3 and t%5 and t%3]


def settings(mode):
    require(mode in MODES,"mode")
    if mode=="proof":
        return {"t_max":"bits","L_max":"bits","signs":[1]}
    return dict(templates=menu(127) if mode=="practical" else [7,11,23,31,43],
                signs=[1] if mode=="positive" else [1,-1],
                prime_limit=4093 if mode=="practical" else 1 if mode=="one" else 251,
                products=mode in {"practical","frozen"},
                max_trials=16384 if mode=="practical" else None)


def configuration(name,desc):
    paths = ["bench","control","panels","split","certificate","practical"]
    hashes = {k+".py":sha(Path(__file__).with_name(k+".py").read_bytes()) for k in paths}
    return dict(schema=2,panel=name,inputs=desc,base=BASE,columns=COLUMNS,
                methods={m:settings(m) for m in MODES},order=MODES,sources=hashes,
                comparison={"trials":16384,"wall":600},chunk=500,missing="attempted_without_hit")


@lru_cache(maxsize=64)
def prep(t):
    _,_,_,_,_,H,N,A = parameters(t)
    h = H//2
    checks = []
    q = 3
    while h>1:
        if q*q>h:
            q = h
        if h%q==0:
            checks.append((q,pow(A,-1,q)))
            while h%q==0:
                h //= q
        q += 2
    return H,N,A,checks


@lru_cache(maxsize=3)
def trial_list(limit):
    return [x for x in range(3,limit+1,2) if all(x%k for k in range(3,isqrt(x)+1,2))]


def extract(a,limit,products):
    """Alternative enumeration by successive subset products of repeated factors."""
    divisors = {1}
    work = 0
    rest = a
    for q in trial_list(limit):
        if rest==1:
            break
        work += 1
        if products:
            while not rest%q:
                rest //= q
                divisors |= {x*q for x in divisors}
        elif a%q==0:
            divisors.add(q)
    if products:
        divisors |= {a//x for x in divisors}
    return divisors,work


def replay(m,mode,cfg):
    bits = m.bit_length()
    best = None
    tests = reject = factor = trials = miss = wrong = collisions = hits = unit = 0
    for t in (menu(bits) if mode=="proof" else cfg["templates"]):
        H,N,A,checks = prep(t)
        for sig in cfg["signs"]:
            tests += 1
            delta = sig*m-N
            if mode=="proof":
                values = range(1,bits+1,2)
            else:
                if any(pow(delta*inv,(q-1)//2,q)>1 for q,inv in checks):
                    reject += 1
                    continue
                values,cost = extract(abs(delta),cfg["prime_limit"],cfg["products"])
                factor += cost
            for L in values:
                trials += 1
                K,r = divmod(delta,L)
                if r:
                    miss += 1
                    continue
                if (K-L*A)%H:
                    wrong += 1
                    continue
                raw = reconstruct(t,L,K)
                if len(set(raw))<8:
                    collisions += 1
                    continue
                off = -min(raw)
                if (-1)**(off%2)!=sig:
                    off += 1
                s = sorted(x+off for x in raw)
                key = (s[-1],s,t,L,sig)
                if best is None or key<best:
                    best = key
                hits += 1
                unit += gcd(L,H)==1
    require(trials<=16384,"unbudgeted comparison")
    return best,[tests,reject,0,factor,trials,miss,wrong,collisions,hits,unit,0]


def check_fallback(degree,m):
    # Least odd u>4, v>6 with 3u-5v=m-27. The second product starts odd.
    v = 7
    while (m-27+5*v)%3 or m-27+5*v<=12:
        v += 2
    u = (m-27+5*v)//3
    xs = []
    for start,steps in [(0,[1,3,9]),(14,[1,3,u]),(14+6+u,[1,5,v])]:
        group = [start]
        for gap in steps:
            group += [x+gap for x in group]
        xs.extend(group)
    require(number(degree)==max(xs) and len(set(xs))==24 and
            moments(xs)==[0,0,0,6*m],"control fallback")


def check_side(p,j,side,cfg):
    fallback,traces,hits,winner = side
    m = p**j
    if "control" in hits:
        require(fallback is None and hits["control"]["budget"]=="pinned","old budget")
        check_word(hits["control"],m)
    else:
        check_fallback(fallback,m)
    for mode,row in hits.items():
        require(mode in ["control"]+MODES and row["method"]==mode and
                small(row["j"])==j and number(row["p"])==p,"input metadata")
    require(len(traces)==len(MODES),"missing trace")
    for mode,trace in zip(MODES,traces):
        best,counts = replay(m,mode,cfg[mode])
        require(canonical(counts)==canonical(trace),"replay counters")
        require((mode in hits)==(best is not None),"wrong hit or miss")
        if best:
            row = hits[mode]
            s = check_split(row,m)
            require((s[-1],s,row["t"],number(row["L"]),row["sigma"])==best,"losing candidate")
            B = m.bit_length()
            budget = dict(t_max=B,L_max=B) if mode=="proof" else cfg[mode]
            require(canonical(row["budget"])==canonical(budget),"wrong method budget")
    selected = min(((number(v["degree"]),list(map(number,v["support"])),k)
                    for k,v in hits.items()),default=(None,None,None))
    require(winner==selected[-1],"wrong union")
    return len(hits)


def distribution(pairs):
    def measure(values):
        n = len(values)
        if not n:
            return None
        values.sort()
        return [float(values[k]) if isinstance(values[k],Fraction) else values[k]
                for k in ((n-1)//2,n-1-n//20,-1)]
    return dict(n=len(pairs),degree=measure([d for m,d in pairs]),
                ratio=measure([Fraction(d,m) for m,d in pairs]),
                input_bits=measure([m.bit_length() for m,d in pairs]),
                output_bits=measure([d.bit_length() for m,d in pairs]))


def summaries(rows):
    methods = ["control"]+MODES+["union"]
    ids = {mode:[] for mode in methods}
    work = {mode:[] for mode in MODES}
    origins,upper,bits = [],[],[]
    for j in (1,2):
        bits.append(distribution([(int(r[0])**j,0) for r in rows])["input_bits"])
        upper.append(distribution([(int(r[0])**j,int(r[j][0])) for r in rows if r[j][0]]))
        origins.append(Counter(r[j][3] for r in rows if r[j][3]))
        for i,mode in enumerate(MODES):
            traces = [r[j][1][i] for r in rows]
            result = dict(zip(COLUMNS,map(sum,zip(*traces))))
            result["max_trials"] = max(t[4] for t in traces)
            result["nonunit_only"] = sum(t[8]>0 and t[9]==0 for t in traces)
            work[mode].append(result)
        for mode in methods:
            sizes = {}
            for r in rows:
                _,_,hits,winner = r[j]
                key = winner if mode=="union" else mode
                if key in hits:
                    sizes[int(r[0])] = int(hits[key]["degree"])
            ids[mode].append(sizes)
    summary = {}
    base = ids["control"]
    joint = set(base[0]).intersection(base[1])
    for mode,columns in ids.items():
        both = set(columns[0]).intersection(columns[1])
        sides = []
        for j,mapping in enumerate(columns,1):
            compare = {}
            for ref in ("control","frozen"):
                other = ids[ref][j-1]
                same = [p for p in mapping if p in other]
                compare[ref] = dict(method=distribution([(p**j,mapping[p]) for p in same]),
                    reference=distribution([(p**j,other[p]) for p in same]),
                    shorter=sum(mapping[p]<other[p] for p in same))
            common = compare["control"]["method"]["n"]
            sides.append(dict(hits=len(mapping),miss=len(rows)-len(mapping),
                              new=len(mapping)-common,lost=len(base[j-1])-common,
                              sizes=distribution([(p**j,d) for p,d in mapping.items()]),
                              common=compare))
        summary[mode] = dict(joint=len(both),joint_miss=len(rows)-len(both),
                             joint_new=len(both-joint),joint_lost=len(joint-both),sides=sides)
    return dict(methods=summary,work=work,origins=origins,upper_bound_24=upper,input_bits=bits)


def verify_panel(folder,name,descriptor):
    ps,desc = population(name)
    require(canonical(desc)==canonical(descriptor),"prime panel")
    cfg = configuration(name,desc)
    key = sha(canonical(cfg))
    raw = gzip.decompress((folder/(name+".json.gz")).read_bytes())
    data = parse(raw)
    require(data["status"]=="complete" and canonical(data["config"])==canonical(cfg)
            and data["fingerprint"]==key and small(data["partitions"])==(len(ps)+499)//500,
            "configuration or partitions")
    rows = data["rows"]
    require([number(r[0]) for r in rows]==ps,"missing, reordered or duplicate inputs")
    count = 0
    for p,r in zip(ps,rows):
        require(len(r)==3,"two targets")
        for j in (1,2):
            count += check_side(p,j,r[j],cfg["methods"])
    expected = dict(panel=name,fingerprint=key,raw=sha(raw),count=len(ps),metrics=summaries(rows))
    require(canonical(expected)==(folder/(name+".json")).read_bytes(),"summary mismatch")
    timing = parse((folder/(name+".time.json")).read_bytes())
    require(timing["fingerprint"]==key and timing["panel"]==name and
            timing["elapsed"]<=600 and timing["control"]["wall"]<=600,"timing scope")
    if name=="frozen":
        stats = expected["metrics"]["methods"]
        for method,expected_hits in [("one",[31,0]),("prime",[49,24]),("positive",[26,13]),
                                     ("frozen",[66,49])]:
            require([v["hits"] for v in stats[method]["sides"]]==expected_hits and
                    stats[method]["joint"]==0,"frozen regression")
        require([v["new"] for v in stats["frozen"]["sides"]]==[35,49],"frozen gains")
    print(name,len(ps),"primes,",count,"eight-position records, all traces checked",flush=True)


def main(path):
    manifest = parse(path.read_bytes())
    folder = path.parent
    require(small(manifest["schema"])==2 and manifest["priority"]=="unresolved"
            and manifest["baseline"]=="66d2775dbe05fe3f7dd750790b159a336f8a7ef7","release")
    names = {"panels.json","templates.json","examples.json"}
    names.update(p+x for p in PANELS for x in (".json",".json.gz",".time.json"))
    require(set(manifest["files"])==names,"missing files")
    for name in sorted(names):
        require(sha((folder/name).read_bytes())==manifest["files"][name],"digest "+name)
    examples(parse((folder/"examples.json").read_bytes()))
    lower = templates(parse((folder/"templates.json").read_bytes()))
    print("joint progression, collision, nonunit and 80 templates verified,",float(lower),flush=True)
    descriptors = parse((folder/"panels.json").read_bytes())
    require(set(descriptors)==set(PANELS),"unknown panel")
    for name in PANELS:
        verify_panel(folder,name,descriptors[name])


if __name__=="__main__":
    main(Path(sys.argv[1]))
