"""Finite witness catalogue and complete reduced-cycle exclusion."""
from collections import Counter
import gzip
import io
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from .build import stamp,elapsed,machine
from .model import decimal
from .orbit import solve,exclusion,cycle
from .plan import WORK,ROOT,DESIGN,ids,save,encode,digest


def pack(blob):
    f=io.BytesIO()
    with gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0,compresslevel=6) as out:
        out.write(blob)
    return f.getvalue()


def shard(args):
    index,ps,key,resume,work=args
    file=work/"orbit"/f"{index}.json"
    case=[index,key,digest(encode(ps))]
    if resume and file.exists():
        rec=json.loads(file.read_bytes())
        if rec["case"]!=case or digest(encode(rec["payload"]))!=rec["sha"]:
            raise ValueError("stale orbit checkpoint")
        return rec["payload"]
    rows=[]
    stats=Counter()
    for p in ps:
        for j in (1,2):
            m=p**j
            hit,counts=solve(m)
            stats.update(counts)
            if hit is None:
                raise RuntimeError(("no_in_family",p,j))
            s,h,sig=hit
            rows.append([str(p),str(j),str(m),*map(str,h),str(sig),*map(decimal,s)])
    payload=[rows,dict(stats)]
    save(file,dict(case=case,payload=payload,sha=digest(encode(payload))))
    return payload


def run(out=WORK,workers=1,resume=False,work=WORK):
    if type(workers) is not int or not 1<=workers<=4:
        raise ValueError("workers")
    ps=ids("retrospective")
    code={n:digest((ROOT/n).read_bytes()) for n in ("orbit.py","orbit_run.py","model.py","plan.py")}
    key=digest(encode([DESIGN,ps,code]))
    jobs=[(i,ps[i:i+1000],key,resume,work) for i in range(0,len(ps),1000)]
    rows=[]
    totals=Counter()
    start=stamp()
    save(work/"orbit/progress",dict(key=key,status="budget_exhausted",expected=len(jobs)))
    if workers==1:
        results=map(shard,jobs)
    else:
        pool=ProcessPoolExecutor(workers)
        results=pool.map(shard,jobs)
    try:
        for group,counts in results:
            rows.extend(group)
            totals.update(counts)
    finally:
        if workers>1:
            pool.shutdown()
    if [r[:2] for r in rows]!=[[str(p),j] for p in ps for j in ("1","2")]:
        raise ArithmeticError("orbit coverage")
    costs=dict(workers=workers,resume=resume,run=elapsed(start),machine=machine())
    coverage={}
    for H in (8,12,16,20,24,28,32,36,39,40):
        sets=[{r[0] for r in rows if r[1]==j and int(r[5])<=H} for j in ("1","2")]
        coverage[str(H)]=[len(sets[0]),len(sets[1]),len(sets[0]&sets[1])]
    sizes=[int(r[-1]).bit_length() for r in rows]
    raw=("".join(",".join(row)+"\n" for row in rows)).encode()
    report=dict(code=code,key=key,rows=len(rows),sha256=digest(raw),counts=dict(totals),
                max_bits=max(sizes),wide=sum(b>=64 for b in sizes),coverage=coverage,
                expected=len(jobs),completed=len(jobs))
    start=stamp()
    neg=exclusion()
    costs["negative"]=elapsed(start)
    save(out/"exclusion.json.gz",pack(encode(neg)))
    save(out/"orbit.csv.gz",pack(raw))
    save(out/"orbit.json",report)
    save(out/"orbit.time.json",costs)
    save(work/"orbit/progress",dict(key=key,status="complete",expected=len(jobs)))
    print(coverage,report["max_bits"],report["wide"],flush=True)
    return report
