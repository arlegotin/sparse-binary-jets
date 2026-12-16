#!/usr/bin/env python3
"""Check positive certificates and audit structure without importing jets.

This does not repeat the finite searches. Run the manifest's profile to
reproduce minimality and negative results.
"""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb, gcd, prod
from pathlib import Path
import json
import sys


def require(ok, label):
    if not ok:
        raise ValueError(label)


def number(s):
    require(type(s) is str and str(int(s)) == s, "noncanonical number")
    return int(s)


def evaluate(s, n):
    # Powers of (-1+z) by the coefficient ratio recursion.
    total = [0]*n
    for k in s:
        term = (-1)**(k%2)
        for j in range(n):
            total[j] += term
            term = term*(j-k)//(j+1)
    return total


def check(row):
    require(type(row["schema"]) is int and row["schema"] == 1, "schema")
    n, w = row["n"], row["weight"]
    require(type(n) is int and n>0 and type(w) is int, "bad dimension or weight")
    require(row["status"]=="verified_witness", "witness label")
    require(type(row["support"]) is list and type(row["target"]) is list, "list required")
    s = list(map(number,row["support"]))
    target = list(map(number,row["target"]))
    require(s == sorted(set(s)) and min(s,default=0)>=0, "support")
    require(w == len(s) and number(row["degree"]) == max(s,default=-1), "cost")
    require(len(target)==n and evaluate(s,n) == target, "jet")
    return s


def small(data):
    supports = [check(row) for row in data["witnesses"]]
    require(evaluate(supports[0],4)==[0,27,0,4] and len(supports[0])==22, "lower")
    require((2*27+8*4)%16==6 and all(comb(81,j)%27==0 for j in (1,2,3)), "period")
    base = [(k, k*(k-1)//2, k*(k-1)*(k-2)//6) for k in range(81)]
    values = {tuple((a+b+c)%27 for a,b,c in zip(x,y,z))
              for x,y,z in combinations_with_replacement(base,3)}
    require(len(values)==2403 and not any((a,b,(c+4)%27) in values
                                          for a,b,c in values), "obstruction")
    common = None
    for s in supports[5:8]:
        require(len(s)==8 and evaluate(s,4)==[0,0,0,1], "seed")
        gaps = {y-x for x,y in combinations(s,2) if (y-x)%2}
        common = gaps if common is None else common & gaps
    require(common==set(), "gap certificate")
    for test in data["costs"]:
        s, p, n = list(map(number,test["support"])), test["p"], test["n"]
        z = evaluate(s,n)
        e = next(e for e in range(n) if all((a*p**e)%p**j==0 for j,a in enumerate(z)))
        require((test["full"],test["truncated"])==(max(s,default=0),e), "costs")
    return len(supports)


def affine(data):
    for k in range(3):
        x = (47,55+66*k,105+148*k)
        y = (37,93+94*k,79+132*k)
        require(sum(t*t for t in x)==sum(t*t for t in y), "norm")
        require(prod(y)-prod(x)==2*(207+10342*k), "cubic")
    require(gcd(207,10342)==1 and 3103**2%10342==207, "progression")
    for lines in (((47,0),(55,66),(105,148)), ((37,0),(93,94),(79,132))):
        for (a,b),(c,d) in combinations(lines,2):
            for sign in (-1,1):
                require((a-sign*c)%(b-sign*d)!=0, "absolute collision")
    for row in data["split"]:
        a,d = number(row["first"]), number(row["step"])
        base, slopes = list(map(number,row["base"])), list(map(number,row["slopes"]))
        require(len(base)==len(slopes)==8 and all(b%2==0 for b in slopes), "lines")
        roots = set()
        for i,j in combinations(range(8),2):
            num, den = base[j]-base[i],slopes[i]-slopes[j]
            require(num or den, "coincident lines")
            if den and num%den==0:
                roots.add(num//den)
        require(sorted(roots)==list(map(number,row["collisions"])), "exceptions")
        for k in range(4):
            s = [x+y*k for x,y in zip(base,slopes)]
            require(evaluate(s,4)==[0,0,0,a+d*k], "interpolation")


def search(record):
    require(record["status"]=="complete" and record["exact_weight"]==8, "coverage")
    ids = record["expected"]
    require(ids and ids==list(range(len(ids)))==record["finished"], "partitions")
    require(set(record["results"])==set(record["coefficients"]), "targets")
    cap = number(record["degree_cap"])
    found, accepted = {}, 0
    for key,row in record["results"].items():
        m = number(key)
        require(m%2==1, "odd target")
        if row["status"]=="absent_within_cap":
            require("witness" not in row, "false absence label")
            continue
        require(row["status"]=="minimum_degree_at_weight", "label")
        s = check(row["witness"])
        require(row["witness"]["target"]==["0","0","0",key], "signed target")
        require(len(s)==8 and s[-1]<=cap and s[0]<=1, "weight or degree")
        require(row["representatives"]>=1, "count")
        found[m] = (s,row["representatives"])
        accepted += row["representatives"]
    stats = record["stats"]
    require(accepted==stats.get("accepted",0), "count total")
    require(2*stats.get("matched_pairs",0)==accepted+stats.get("over_cap",0)
            +stats.get("other_target",0), "attempts")
    if record["engine"]=="triples":
        n = sum((b-1)//2*((cap-2*b)//2) for b in range(3,cap//2+1,2))
        require(stats["unsigned_triples"]==n, "triple coverage")
        require(stats["product_pairs"]==sum(stats.get(k,0) for k in
                ("above_window","outside_request","matched_pairs")), "product counters")
    else:
        require(record["engine"]=="quartets" and stats["anchored"]==comb(cap//2,3)
                and stats["odd_quartets"]==comb((cap+1)//2,4), "quartet coverage")
    return found


def unrestricted(csv, metadata):
    """Independently replay degree 36 in binomial coordinates.

    Group all signed lower coordinates. For the upper weights enumerate
    omitted positions and subtract from the full parity list.
    """
    def subsets(parity, h):
        full = tuple(range(parity,37,2))
        if h <= len(full)//2:
            yield from combinations(full,h)
        else:
            for omitted in combinations(full,len(full)-h):
                yield tuple(sorted(set(full).difference(omitted)))

    costs = {0:(-1,0)}
    for h in (4,8,12,16):
        by_key = {}
        for odd in subsets(1,h):
            _,a,b,c = evaluate(odd,4)
            by_key.setdefault((-a,-b),[]).append((c,odd[-1]))
        for even in subsets(0,h):
            _,a,b,c = evaluate(even,4)
            for q,d in by_key.get((a,b),()):
                m = c+q
                costs[m] = min((max(d,even[-1]),2*h),costs.get(m,(37,0)))
    require(metadata["degree_cap"]=="36" and metadata["distinct_targets"]==len(costs),
            "free-weight coverage")
    gap = number(metadata["first_missing_magnitude"])
    require(gap==1069 and -gap not in costs and gap not in costs, "first gap")
    lines = csv.splitlines()
    require(len(lines)==2*gap and lines[0]=="m,degree,weight,support", "CSV schema")
    for i,line in enumerate(lines[1:],1-gap):
        m,d,w,positions = line.split(",")
        s = list(map(number,positions.split()))
        require(number(m)==i and sorted(set(s))==s and min(s,default=0)>=0, "CSV support")
        require((number(d),number(w))==costs[i]==(max(s,default=-1),len(s)), "CSV minimum")
        require(evaluate(s,4)==[0,0,0,i], "CSV jet")
    return len(lines)-1


def verify(path):
    manifest = json.loads(path.read_text())
    if "support" in manifest:
        check(manifest)
        print("PASS | one witness")
        return
    require(manifest["profile"] in ("core","research"), "profile")
    data = {}
    for name,digest in manifest["files"].items():
        require(Path(name).name==name, "relative paths")
        raw = (path.parent/name).read_bytes()
        require(sha256(raw).hexdigest()==digest, name)
        data[name] = raw.decode() if name=="short.csv" else json.loads(raw)
    free = unrestricted(data["short.csv"],data["short.json"])
    count = small(data["certificates.json"])
    affine(data["families.json"])
    seen = {}
    for name,row in data.items():
        if name.startswith(("triples-","quartets-")):
            require(name==row["engine"]+"-"+row["degree_cap"]+".json","case name")
            seen[name] = search(row)
            count += len(seen[name])
    research = manifest["profile"]=="research"
    for cap in ([269,270,360] if research else [269,270]):
        require(seen[f"triples-{cap}.json"]==seen[f"quartets-{cap}.json"], "engines")
        require(data[f"triples-{cap}.json"]["coefficients"]==
                data[f"quartets-{cap}.json"]["coefficients"], "requests")
    for d in (269,270):
        require(data[f"triples-{d}.json"]["coefficients"]==["-1","1"], "unit request")
    require(not seen["triples-269.json"] and
            {m:s[-1] for m,(s,_) in seen["triples-270.json"].items()}=={-1:270,1:270}, "boundary")
    if research:
        primes = [p for p in range(3,252,2) if all(p%d for d in range(2,p))]
        remaining = {s*m for p in primes for m in (1,15,p,p*p) for s in (-1,1)}
        for d in (360,720,1080,1800,2700,4050):
            name = f"triples-{d}.json"
            require(set(map(number,data[name]["coefficients"]))==remaining, "miss chain")
            remaining -= set(seen[name])
        require(not remaining, "unresolved targets in table")
    print(f"PASS | {count} witness records | obstruction, gaps, progressions and counters")
    print(f"PASS | {free} unrestricted cubic minima independently replayed")
    print("Repeat the search profile for weight-eight exclusions and minimum degrees.")


if __name__=="__main__":
    verify(Path(sys.argv[1]))
