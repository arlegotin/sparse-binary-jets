"""Frozen sharp runs. Projection and square searches precede any legacy comparison."""
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

from .batch import batch,cold
from .build import compile_tool,machine,stamp,elapsed
from .interval import RECORD,run as interval
from .model import decimal,validate,reflect,sharp,Limit
from .orbit_run import pack
from .plan import ROOT,WORK,PANELS,digest,ids,save,encode

OLD=("frozen","holdout","large")
ZERO=[0]*12


def quantiles(xs):
    a=sorted(xs)
    if not a:
        return []
    return [a[(len(a)-1)//2],a[(95*len(a)-1)//100],a[-1]]


def sizes(rows):
    # Rank by the exact cube of d/m^(1/3). Store [d,m] at each selected rank.
    a=[(m,r) for m,r in rows.items() if r]
    ratios=sorted((Fraction(s[-1]**3,m),s[-1],m) for m,s in a)
    return dict(count=len(a),degree=quantiles(s[-1] for m,s in a),
                reflected=quantiles(s[-1]+s[-1]%2-s[0] for m,s in a),
                degree_bits=quantiles(s[-1].bit_length() for m,s in a),
                total_bits=quantiles(sum(k.bit_length() for k in s) for m,s in a),
                ratio=[[str(d),str(m)] for _,d,m in quantiles(ratios)],
                over=sum(not sharp(s,m) for m,s in a))


def paired(ps,rows):
    return [sum(p in rows for p in ps),sum(p*p in rows for p in ps),
            sum(p in rows and p*p in rows for p in ps)]


def compare(x,y):
    # All deltas are candidate minus reference on the same IDs.
    d=[x[m][-1]-y[m][-1] for m in x.keys()&y.keys()]
    return dict(gained=len(x.keys()-y.keys()),lost=len(y.keys()-x.keys()),
                shorter=sum(e<0 for e in d),tied=d.count(0),longer=sum(e>0 for e in d),
                delta=list(map(str,quantiles(d))))


def legacy(name):
    old={}
    control={}
    source=ROOT.parent/"cycle2/results"/(name+".json.gz")
    data=json.loads(gzip.decompress(source.read_bytes()))
    for p,row in zip(ids(name),data["rows"],strict=True):
        if row[0]!=str(p):
            raise ValueError("legacy IDs")
        for m,side in zip((p,p*p),row[1:],strict=True):
            hits,winner=side[2:]
            for dest,k in ((old,winner),(control,"control")):
                if k in hits:
                    dest[m]=validate(tuple(map(int,hits[k]["support"])),m)
    return old,control


def summary(ps,main,low,name):
    stats=dict(primary=paired(ps,main),low=paired(ps,low))
    stats["columns"]=[sizes({p**j:main[p**j] for p in ps if p**j in main}) for j in (1,2)]
    if name in OLD:
        old,control=legacy(name)
        combined={m:min((s for s in (main.get(m),low.get(m),old.get(m)) if s),
                         key=lambda w:(w[-1],w)) for m in main.keys()|low.keys()|old.keys()}
        stats.update(control=paired(ps,control),legacy=paired(ps,old),combined=paired(ps,combined),
                     primary_vs_legacy=compare(main,old),combined_vs_legacy=compare(combined,old),
                     combined_vs_control=compare(combined,control))
    return stats


def projection(limit,out,resume):
    file=WORK/f"interval-{limit}-sharp.bin"
    log=out/f"interval-{limit}-sharp.json"
    if not (resume and file.exists() and log.exists()):
        interval(limit,out)
    raw=file.read_bytes()
    if digest(raw)!=json.loads(log.read_bytes())["selection"]:
        raise ValueError("stale interval projection")
    return {m:([0]*4+list(s)) for m,*s in RECORD.iter_unpack(raw)}


def export(out,name,lines,report,cost):
    raw=("".join(",".join(map(str,row))+"\n" for row in lines)).encode()
    report.update(sha256=digest(raw),rows=raw.count(b"\n"))
    save(out/(name+".csv.gz"),pack(raw))
    save(out/(name+".json"),report)
    save(out/(name+".time.json"),dict(machine=machine(),**cost))
    return report


def run(panel,out=WORK,workers=1,resume=False,reuse_projection=False):
    if panel not in PANELS or type(workers) is not int or not 1<=workers<=4:
        raise ValueError("panel settings")
    out=Path(out)
    P=100000000 if panel=="prospective" else 10000000
    ps=ids(panel)
    dense=projection(P,out,resume or reuse_projection)
    start=stamp()
    tool=compile_tool("bounded")
    build=elapsed(start)
    sparse,left,reports,costs=cold(tool,panel,workers,resume)
    for m in left:
        from .orbit import solve
        try:
            hit,_=solve(m)
        except Limit:
            hit=None
        if hit:
            s,h,sig=hit
            sparse[m]=("orbit",[*h,sig,*s])
    targets=[m for p in ps for m in (p,p*p)]
    baseline,reports["low"],costs["low"]=batch(tool,targets,panel+"-low",H=64,
            policy="any",workers=workers,resume=resume)
    start=stamp()
    lines=[]
    main={}
    low={}
    stages=Counter()
    misses=[]
    for p in ps:
        for j in (1,2):
            m=p**j
            method,r=("dense",dense[m]) if m<=P else sparse.get(m,("miss",ZERO))
            stages[method]+=1
            if method!="miss":
                s=validate(r[4:],m)
                validate(reflect(s),-m)
                main[m]=s
            if m not in main or not sharp(main[m],m):
                misses.append(str(m))
            b=baseline[m]
            if b[3]:
                low[m]=validate(b[4:],m)
            lines.append([p,j,m,method,*map(decimal,r),*b])
    stats={}
    for name in (OLD if panel=="retrospective" else (panel,)):
        group=ids(name)
        keys={m for p in group for m in (p,p*p)}
        def subset(rows):
            return {m:rows[m] for m in keys if m in rows}
        stats[name]=summary(group,subset(main),subset(low),name)
    report=dict(P=P,inputs=digest(encode(ps)),batches=reports,stages=dict(stages),
                misses=misses,populations=stats)
    return export(out,panel,lines,report,dict(build=build,workers=workers,batches=costs,
                  analysis=elapsed(start)))
