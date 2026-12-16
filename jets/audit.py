"""Replay plan. Timings are kept apart from deterministic records."""
import platform
from pathlib import Path
import resource
import sys
import time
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
    out = Path(args.out)
    timings = {}
    files = searches(out, args.profile == "research", args.workers, args.resume, timings)
    return dict(seconds=timings, files=[str(p) for p in files])
