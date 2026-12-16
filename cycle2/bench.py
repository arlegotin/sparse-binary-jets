"""One row per prime. Only timings depend on scheduling."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from fractions import Fraction
from math import ceil
from pathlib import Path
import gzip
import io
import json
import platform
import resource
import sys
import time

from . import control
from .panels import ROOT, SCRATCH, descriptor, digest, encode, panel, save
from .practical import MODES, CEILING, settings, solve

CHUNK = 500
SECONDS = 600
COLUMNS = ["templates","mod_reject","zero","factor_tests","trials","nondivisor",
           "wrong_class","collisions","hits","unit_hits","cutoff"]
METHODS = ("control",*MODES,"union")
SOURCES = ("bench.py","control.py","panels.py","split.py","certificate.py","practical.py")


def contract(name):
    info = descriptor(name)
    if info!=json.loads((ROOT/"results/panels.json").read_bytes())[name]:
        raise ValueError("panel fingerprint")
    return dict(schema=2,panel=name,inputs=info,base=control.BASE,columns=COLUMNS,
                methods={m:settings(m) for m in MODES},order=list(MODES),
                sources={f:digest((ROOT/f).read_bytes()) for f in SOURCES},
                comparison=dict(trials=CEILING,wall=SECONDS),chunk=CHUNK,
                missing="attempted_without_hit")


def old_entry(p,j,entry):
    if isinstance(entry,str):
        return dict(status="upper_bound",weight=24,degree=entry)
    return dict(m=str(p**j),p=str(p),j=j,weight=8,degree=entry[-1],support=entry,
                status="minimum_weight",proof="D1",method="control",budget="pinned")


def choose(hits):
    return min(hits,key=lambda mode:(int(hits[mode]["degree"]),
                                     tuple(map(int,hits[mode]["support"])),mode),default=None)


def run_chunk(task):
    name,index,key,old,resume = task
    path = SCRATCH/name/"split"/f"{index}.json"
    case = dict(key=key,index=index,control=digest(encode(old)))
    if path.exists() and resume:
        data = json.loads(path.read_bytes())
        payload = data["payload"]
        if (data["case"]!=case or digest(encode(payload))!=data["sha256"]
                or [r[0] for r in payload]!=[str(r[0]) for r in old]):
            raise ValueError("stale or damaged split partition")
        return payload,data["times"]
    times = {m:[0.,0.] for m in MODES}
    payload = []
    for p,*pair in old:
        row = [str(p)]
        for j,entry in enumerate(pair,1):
            hits = {}
            traces = []
            baseline = old_entry(p,j,entry)
            if baseline["weight"]==8:
                hits["control"] = baseline
            for mode in MODES:
                start,cpu = time.monotonic(),time.process_time()
                r = solve(p**j,mode)
                times[mode][0] += time.monotonic()-start
                times[mode][1] += time.process_time()-cpu
                if r["best"]:
                    hits[mode] = dict(r["best"],p=str(p),j=j,method=mode,budget=r["budget"])
                counts = r["stats"]
                if counts["trials"]>CEILING or counts.get("cutoff"):
                    raise RuntimeError("comparison budget exceeded")
                traces.append([counts.get(k,0) for k in COLUMNS])
            row.append([None if "control" in hits else baseline["degree"],
                        traces,hits,choose(hits)])
        payload.append(row)
    save(path,dict(case=case,payload=payload,sha256=digest(encode(payload)),times=times))
    return payload,times


def quantiles(xs):
    if not xs:
        return None
    ys = sorted(xs)
    # Lower median and nearest rank P95. Rounding only in presentation.
    return [float(v) if type(v) is Fraction else v
            for v in (ys[(len(ys)-1)//2],ys[(95*len(ys)-1)//100],ys[-1])]


def sizes(items):
    return dict(n=len(items),degree=quantiles([d for m,d in items]),
                ratio=quantiles([Fraction(d,m) for m,d in items]),
                input_bits=quantiles([m.bit_length() for m,d in items]),
                output_bits=quantiles([d.bit_length() for m,d in items]))


def metrics(rows):
    ids = {m:[{},{}] for m in METHODS}
    work = {m:[Counter(),Counter()] for m in MODES}
    fallback = [[],[]]
    origins = [Counter(),Counter()]
    for p,*pair in rows:
        for i,(upper,traces,hits,winner) in enumerate(pair):
            if upper is not None:
                fallback[i].append((int(p)**(i+1),int(upper)))
            for mode,trace in zip(MODES,traces,strict=True):
                counts = dict(zip(COLUMNS,trace,strict=True))
                c = work[mode][i]
                c.update(counts)
                c["max_trials"] = max(c["max_trials"],counts["trials"])
                c["nonunit_only"] += int(counts["hits"]>0 and counts["unit_hits"]==0)
            for mode,h in hits.items():
                ids[mode][i][int(p)] = int(h["degree"])
            if winner:
                origins[i][winner] += 1
                ids["union"][i][int(p)] = int(hits[winner]["degree"])
    summary = {}
    base = ids["control"]
    joint = set(base[0]) & set(base[1])
    for mode,(a,b) in ids.items():
        both = set(a)&set(b)
        row = dict(joint=len(both),joint_new=len(both-joint),joint_lost=len(joint-both),
                   joint_miss=len(rows)-len(both),sides=[])
        for i,h in enumerate((a,b)):
            def describe(subset,values):
                return sizes([(p**(i+1),values[p]) for p in subset])
            common = {}
            for ref in ("control","frozen"):
                ref_values = ids[ref][i]
                shared = h.keys() & ref_values.keys()
                common[ref] = dict(method=describe(shared,h),reference=describe(shared,ref_values),
                                   shorter=sum(h[p]<ref_values[p] for p in shared))
            row["sides"].append(dict(hits=len(h),miss=len(rows)-len(h),
                                     new=len(h.keys()-base[i].keys()),lost=len(base[i].keys()-h.keys()),
                                     sizes=describe(h,h),common=common))
        summary[mode] = row
    return dict(methods=summary,work=work,origins=origins,upper_bound_24=list(map(sizes,fallback)),
                input_bits=[quantiles([(int(r[0])**j).bit_length() for r in rows]) for j in (1,2)])


def check_ids(rows,ids):
    if [r[0] for r in rows]!=[str(x) for x in ids]:
        raise ValueError("missing, reordered or duplicate inputs")


def pack(data):
    buf = io.BytesIO()
    with gzip.GzipFile(filename="",fileobj=buf,mode="wb",mtime=0,compresslevel=6) as f:
        f.write(encode(data))
    return buf.getvalue()


def benchmark(name,out,workers=1,resume=False):
    if type(workers) is not int or not 1<=workers<=4:
        raise ValueError("choose 1 to 4 workers")
    config = contract(name)
    key = digest(encode(config))
    if not (SCRATCH/name/"control/complete.json").exists():
        control.run(name,resume)
    baseline,cost = control.read(name)
    jobs = [(name,i,key,baseline[i:i+CHUNK],resume) for i in range(0,len(baseline),CHUNK)]
    status = SCRATCH/name/"progress.json"
    progress = dict(fingerprint=key,expected=len(jobs),completed=0,status="interrupted")
    save(status,progress)
    start = time.monotonic()
    rows = []
    totals = {m:[0.,0.] for m in MODES}
    with (nullcontext() if workers==1 else ProcessPoolExecutor(workers)) as pool:
        parts = map(run_chunk,jobs) if pool is None else pool.map(run_chunk,jobs)
        for group,times in parts:
            rows.extend(group)
            for m,(wall,cpu) in times.items():
                totals[m][0] += wall
                totals[m][1] += cpu
            progress["completed"] += 1
            if time.monotonic()-start>SECONDS:
                raise TimeoutError("interrupted panel, use --resume")
            save(status,progress)
    check_ids(rows,panel(name))
    elapsed = time.monotonic()-start
    if progress["completed"]!=progress["expected"] or cost["wall"]>SECONDS:
        raise RuntimeError("comparison incomplete")
    record = dict(config=config,fingerprint=key,partitions=len(jobs),rows=rows,status="complete")
    raw = pack(record)
    summary = dict(panel=name,fingerprint=key,raw=digest(encode(record)),
                   count=len(rows),metrics=metrics(rows))
    save(out/(name+".json.gz"),raw)
    save(out/(name+".json"),summary)
    timing = dict(panel=name,control=cost,workers=workers,elapsed=elapsed,wall_cpu=totals,
                  os=platform.platform(),cpu=platform.processor(),machine=platform.machine(),
                  maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  child_maxrss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                  python=sys.version,resume=resume,fingerprint=key)
    save(out/(name+".time.json"),timing)
    save(status,dict(progress,status="complete"))
    print(name,len(rows),"primes",len(jobs),"partitions",summary["raw"],flush=True)
    for m,s in summary["metrics"]["methods"].items():
        print(m,*[x["hits"] for x in s["sides"]],s["joint"])
    return summary
