"""Retrospective selection, repair and budget ablations. No certificate inputs."""
import hashlib
import subprocess
from pathlib import Path
from .batch import batch
from .benchmark import OLD,ZERO,compare,export,paired,projection,sizes
from .build import compile_tool,elapsed,stamp
from .interval import RECORD
from .model import validate,sharp
from .plan import WORK,ids


def dense_any(P,ps):
    tool=compile_tool("interval")
    want=set(ps)
    result={}
    sha=hashlib.sha256()
    start=stamp()
    with subprocess.Popen([tool,str(P),"256","64","any"],stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE) as child:
        for chunk in iter(lambda:child.stdout.read(36*32768),b""):
            sha.update(chunk)
            for m,*s in RECORD.iter_unpack(chunk):
                if m in want:
                    if m in result:
                        raise ValueError("duplicate ID")
                    result[m]=[0]*4+list(validate(s,m))
        counters=list(map(int,child.stderr.read().split()))
        if child.wait() or counters[0] or set(result)!=want:
            raise RuntimeError("incomplete dense control")
    return result,dict(sha256=sha.hexdigest(),counters=counters),elapsed(start)


def run(out=WORK,workers=1,resume=False,reuse_shared=False):
    out=Path(out)
    tool=compile_tool("bounded")
    ps=ids("retrospective")
    panel=[m for p in ps for m in (p,p*p)]
    reports={}
    costs={}

    def scan(name,targets,**kw):
        reuse=resume or (reuse_shared and name=="retrospective-low")
        rows,reports[name],costs[name]=batch(tool,targets,name,policy="any",
                                              resume=reuse,workers=workers,**kw)
        return {m:r for m,r in rows.items() if r[3]}

    low=scan("retrospective-low",panel,H=64)
    small=ids("frozen")+ids("holdout")
    most=scan("short6",[p*p for p in small],L=6)
    extra=scan("short128",[p*p for p in small if p*p not in most],L=128)
    large=scan("short12",[p*p for p in ids("large") if p*p not in low],L=12)
    sparse=most|extra|large
    for limit,group in ((500000,small),(10000000,ids("large"))):
        key="any"+str(limit)
        dense,reports[key],costs[key]=dense_any(limit,group)
        sparse.update(dense)
    def pick(m):
        return min((d[m] for d in (low,sparse) if m in d),key=lambda r:(r[-1],r[4:]))
    short={m:pick(m) for m in panel}
    bad=[m for m,r in short.items() if not sharp(r[4:],m)]
    P=10000000
    dense=projection(P,out,resume or reuse_shared)
    fix,reports["fix"],costs["fix"]=batch(tool,[m for m in bad if m>P],"fix",
                                           resume=resume,workers=workers)
    repairs={m:dense[m] if m<=P else fix[m] for m in bad}
    final={m:validate(repairs.get(m,short[m])[4:],m) for m in panel}
    if not all(sharp(s,m) for m,s in final.items()):
        raise RuntimeError("unrepaired word")
    sizes_by_panel={k:[sizes({p**j:short[p**j][4:] for p in ids(k)}) for j in (1,2)] for k in OLD}
    report=dict(batches=reports,summary=sizes_by_panel,repairs=len(repairs),
                max_c=max(r[2] for r in fix.values()),
                max_even=[max(final[p**j][-1]+final[p**j][-1]%2 for p in ps) for j in (1,2)])
    lines=([p,j,m,*short[m],*repairs.get(m,ZERO)] for p in ps for j,m in enumerate((p,p*p),1))
    export(out,"short",lines,report,dict(workers=workers,batches=costs))
    print("short",len(repairs),report["max_c"],report["max_even"],flush=True)
    reports={}
    costs={}
    group=ids("holdout")
    targets=[m for p in group for m in (p,p*p)]
    by_type=[scan("type"+str(i),targets,H=64,types=i) for i in (1,2,4)]
    if set().union(*by_type)!=(set(low)&set(targets)):
        raise ArithmeticError("type coverage")
    subset=ids("frozen")[:256]
    sample=[m for p in subset for m in (p,p*p)]
    trials=[scan("filter"+str(i),sample,H=32,filters=i) for i in range(4)]
    if any(d!=trials[0] for d in trials):
        raise ArithmeticError("filter changed first hits")
    first=trials[3]
    best=scan("continue",sample,H=32,choice="best")
    def rows():
        for m in targets:
            yield [m,*(x for d in by_type for x in d.get(m,ZERO))]
        for m in sample:
            yield [m,*first.get(m,ZERO),*best.get(m,ZERO)]
    stats=dict(batches=reports,by_type=[paired(group,d) for d in by_type+[low]],
               continued=compare(best,first),sample=len(sample))
    export(out,"ablation",rows(),stats,dict(workers=workers,batches=costs))
    print("ablations",stats["by_type"],stats["continued"])
    return stats
