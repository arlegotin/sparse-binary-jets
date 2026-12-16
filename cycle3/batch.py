"""Cold batches of bounded searches. Shards depend on inputs, never worker count."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import subprocess

from .build import elapsed,stamp
from .plan import DESIGN,ROOT,WORK,digest,encode,save

KEYS = "forms signs ramified inert masked y_slots tested roots exact collisions over valid zero_A pruned".split()


def source_key(*files):
    return digest(encode({k:digest((ROOT/k).read_bytes()) for k in files}))


def cpp_key():
    return source_key("geometry.hpp","bounded.cpp","batch.py","plan.py")


def batch(tool,targets,name,H=256,L=3,types=7,filters=3,policy="sharp",choice="first",
          workers=1,resume=False,work=WORK):
    if (type(workers) is not int or not 1<=workers<=4 or len(set(targets))!=len(targets)
            or any(type(m) is not int or m%2!=1 or not 0<m<=400000000000000 for m in targets)):
        raise ValueError("invalid batch")
    args = list(map(str,[H,L,types,filters,policy,choice]))
    chunk = DESIGN["shard"]
    chunks = [targets[i:i+chunk] for i in range(0,len(targets),chunk)]
    key = digest(encode([DESIGN,cpp_key(),name,args,targets]))
    folder = Path(work)/"batches"/name
    start = stamp()
    pending = []
    if resume and (folder/"progress").exists() and json.loads((folder/"progress").read_bytes())["key"]!=key:
        raise ValueError("stale case")
    save(folder/"progress",dict(key=key,status="budget_exhausted",expected=len(chunks)))

    def store(i,rows):
        if [r[0] for r in rows]!=chunks[i] or any(len(r)!=13+len(KEYS) for r in rows):
            raise ValueError("incomplete shard")
        save(folder/f"{i}.json",dict(key=key,index=i,sha=digest(encode(rows)),rows=rows))

    def load(i):
        d = json.loads((folder/f"{i}.json").read_bytes())
        rows = d["rows"]
        if (d["key"]!=key or d["index"]!=i or d["sha"]!=digest(encode(rows)) or
                [r[0] for r in rows]!=chunks[i] or any(len(r)!=13+len(KEYS) for r in rows)):
            raise ValueError("wrong shard")
        return rows

    for i,part in enumerate(chunks):
        if resume and (folder/f"{i}.json").exists():
            load(i)
        else:
            pending.append(i)

    def invoke(indices):
        data = "".join(str(m)+"\n" for i in indices for m in chunks[i])
        r = subprocess.run([tool,*args],input=data,text=True,capture_output=True)
        if r.returncode:
            raise RuntimeError("budget_exhausted "+r.stderr)
        lines = iter(r.stdout.splitlines())
        for i in indices:
            store(i,[list(map(int,next(lines).split())) for _ in chunks[i]])
        if next(lines,None) is not None:
            raise ValueError("extra rows")
        count,time = r.stderr.split()
        return [int(count),float(time)]

    with ThreadPoolExecutor(workers) as pool:
        prep = list(pool.map(invoke,[pending[k::workers] for k in range(min(len(pending),workers))]))
    rows = [r for i in range(len(chunks)) for r in load(i)]
    if [r[0] for r in rows]!=targets:
        raise ValueError("incomplete coverage")
    counts = dict(zip(KEYS,map(sum,zip(*(r[13:] for r in rows))))) if rows else dict.fromkeys(KEYS,0)
    report = dict(key=key,status="complete",args=args,expected=len(chunks),completed=len(chunks),
                  attempts=len(rows),hits=sum(bool(r[4]) for r in rows),counts=counts,
                  sha256=digest(encode(rows)))
    cost = dict(elapsed(start),workers=workers,preparation=prep,reused=len(chunks)-len(pending))
    save(folder/"progress",report)
    save(folder/"time",cost)
    print(name,report["hits"],"/",len(rows),"wall",round(cost["wall"],2),flush=True)
    return {r[0]:r[1:13] for r in rows},report,cost


def cold(tool,panel,workers=1,resume=False):
    from .plan import ids
    limit = 100000000 if panel=="prospective" else 10000000
    remaining = [p*p for p in ids(panel) if p*p>limit]
    results = {}
    reports = {}
    costs = {}
    for L in (3,12):
        label = "pass"+str(L)
        rows,reports[label],costs[label] = batch(tool,remaining,panel+"-"+label,
                                                L=L,workers=workers,resume=resume)
        results.update({m:(label,r) for m,r in rows.items() if r[3]})
        remaining = [m for m in remaining if not rows[m][3]]
        if not remaining:
            break
    return results,remaining,reports,costs
