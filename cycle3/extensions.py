"""Post-design height thresholds for the two added populations."""
from collections import Counter
import gzip
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

from .benchmark import sizes,compare,export
from .build import stamp,elapsed
from .orbit import exclusion
from .orbit_run import pack,shard
from .plan import WORK,ROOT,ids,save,digest,encode,DESIGN


def run(out=WORK,workers=1,resume=False):
    if type(workers) is not int or not 1<=workers<=4:
        raise ValueError("workers")
    out=Path(out)
    code={n:digest((ROOT/n).read_bytes()) for n in
          ("orbit.py","orbit_run.py","model.py","plan.py","extensions.py")}
    results={}
    for panel in ("prefix","prospective"):
        ps=ids(panel)
        key=digest(encode([DESIGN,panel,ps,code]))
        temp=WORK/panel
        jobs=[(i,ps[i:i+1000],key,resume,temp) for i in range(0,len(ps),1000)]
        save(temp/"orbit/progress",dict(key=key,status="budget_exhausted",expected=len(jobs)))
        start=stamp()
        if workers==1:
            raw=list(map(shard,jobs))
        else:
            with ProcessPoolExecutor(workers) as pool:
                raw=list(pool.map(shard,jobs))
        cost=elapsed(start)
        rows=[r for group,_ in raw for r in group]
        stats=Counter()
        for _,counter in raw:
            stats.update(counter)
        if [(int(r[0]),int(r[1])) for r in rows]!=[(p,j) for p in ps for j in (1,2)]:
            raise ArithmeticError("coverage")
        # Choose the smallest magnitude attaining the maximum after the sweep.
        H=max(int(r[5]) for r in rows)
        m=min(int(r[2]) for r in rows if int(r[5])==H)
        start=stamp()
        proof=exclusion(m,H-1)
        negative=elapsed(start)
        name="orbit-"+panel
        save(out/(name+".negative.json.gz"),pack(encode(proof)))
        report=dict(expected=len(jobs),completed=len(jobs),key=key,code=code,counts=dict(stats),
                    height=H,critical=str(m))
        export(out,name,rows,report,dict(workers=workers,resume=resume,run=cost,negative=negative))
        save(temp/"orbit/progress",dict(key=key,status="complete",expected=len(jobs)))
        results[panel]=[H,str(m)]
        print(panel,H,m,flush=True)
    return results


def measure(folder=WORK):
    """Compare orbit selections and primary words on identical inputs."""
    summary={}
    for name in ("retrospective","prefix","prospective"):
        orbit="orbit" if name=="retrospective" else "orbit-"+name
        def read_rows(file,begin):
            with gzip.open(folder/(file+".csv.gz"),"rt") as stream:
                fields=(row.split(",") for row in stream)
                return {int(r[2]):tuple(map(int,r[begin:begin+8])) for r in fields}
        box=read_rows(name,8)
        exact=read_rows(orbit,7)
        if box.keys()!=exact.keys():
            raise ValueError("population mismatch")
        for panel in (("frozen","holdout","large") if name=="retrospective" else (name,)):
            groups=[]
            for j in (1,2):
                inputs=[p**j for p in ids(panel)]
                old={m:exact[m] for m in inputs}
                new={m:box[m] for m in inputs}
                metrics=sizes(old)
                metrics["degree"]=list(map(str,metrics["degree"]))
                metrics["reflected"]=list(map(str,metrics["reflected"]))
                groups.append(dict(orbit=metrics,box_vs_orbit=compare(new,old)))
            summary[panel]=groups
    save(folder/"comparison.json",summary)
    return summary


if __name__=="__main__":
    run()
