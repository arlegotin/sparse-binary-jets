"""Replay plan. Timings are kept apart from deterministic records."""
import platform
import shlex
from pathlib import Path
import resource
import sys
import time
from .experiments import certificates, families, lengths
from .lift import audits
from .short import save as save_short
from .records import digest, prime_targets, sweep, write


def comparable(results):
    return {m: (r["status"], r.get("representatives"), r.get("witness", {}).get("support"))
            for m, r in results.items()}


def searches(out, research, workers, resume, timings):
    missing = prime_targets()
    jobs = [(engine, d, [1,-1]) for d in (269,270) for engine in ("triples","quartets")]
    if research:
        jobs.extend([("triples", 360, missing), ("quartets", 360, missing),
                     ("triples", 720, None), ("triples", 1080, None),
                     ("triples", 1800, None), ("triples", 2700, None),
                     ("triples", 4050, None)])
    files = []
    for engine, d, coefficients in jobs:
        if coefficients is None and not missing:
            break
        name = f"{engine}-{d}"
        counts = {360:4, 720:4, 1080:12, 1800:32, 2700:96, 4050:256}
        parts = 1 if engine == "quartets" else counts.get(d, 1)
        start = time.monotonic()
        record = sweep(engine, d, coefficients or missing, parts, workers,
                       Path(".runs")/"checkpoints"/name, resume)
        if record["status"] != "complete":
            raise ArithmeticError("missing partitions")
        path = out/(name+".json")
        write(path, record)
        files.append(path)
        timings[name] = round(time.monotonic()-start, 3)
        if engine == "triples":
            results = record["results"]
            missing = sorted(int(m) for m,v in results.items() if v["status"] == "absent_within_cap")
        elif comparable(results) != comparable(record["results"]):
            raise ArithmeticError("search disagreement")
        print(name, timings[name], "seconds,", len(missing), "absent", file=sys.stderr, flush=True)
    return files


def run(args):
    if not 1 <= args.workers <= 4:
        raise ValueError("use 1 to 4 workers")
    out = Path(args.out)
    timings = {}
    files = []
    start = time.monotonic()
    out.mkdir(exist_ok=True,parents=True)
    stats = save_short(out/"short.csv")
    write(out/"short.json",stats)
    files.extend([out/"short.csv",out/"short.json"])
    timings["short"] = round(time.monotonic()-start,3)
    for name, experiment in (("certificates",certificates),("families",families),
                             ("lifts",audits),("lengths",lambda: lengths(out/"short.csv"))):
        before = time.monotonic()
        path = out/(name+".json")
        write(path,experiment())
        files.append(path)
        timings[name] = round(time.monotonic()-before,3)
    files.extend(searches(out, args.profile == "research", args.workers, args.resume, timings))
    manifest = dict(schema=1, profile=args.profile, seed=20261216, novelty="unresolved",
                    files={p.name:digest(p) for p in files},
                    source={p.name:digest(p) for p in Path(__file__).parent.glob("*.py")})
    write(out/"manifest.json",manifest)
    usage = [resource.getrusage(which) for which in (resource.RUSAGE_SELF,resource.RUSAGE_CHILDREN)]
    return dict(seconds=timings, elapsed=round(time.monotonic()-start,3),
                cpu_seconds=round(sum(u.ru_utime+u.ru_stime for u in usage),3),
                maxrss=[u.ru_maxrss for u in usage],
                method="getrusage self and children separately, bytes on macOS, KiB on Linux",
                system=platform.system(), release=platform.release(), machine=platform.machine(),
                python=sys.version, command="python3 -m jets "+shlex.join(sys.argv[1:]),
                workers=args.workers, resume=args.resume,
                manifest_sha256=digest(out/"manifest.json"))
