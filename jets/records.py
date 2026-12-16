"""Finite case definitions and atomic, versioned search partitions."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import tempfile

from . import core, search


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
        json.dump(data, f, sort_keys=True, indent=2)
        f.write("\n")
    Path(f.name).replace(path)


def read(path):
    return json.loads(Path(path).read_text())


def witness(s, target, source):
    s = core.word(s)
    if core.powers(s, len(target)) != tuple(target):
        raise ArithmeticError("independent evaluation failed")
    return dict(schema=1, n=len(target), target=list(map(str, target)),
                weight=len(s), degree=str(max(s, default=-1)),
                support=list(map(str, s)), source=source,
                status="verified_witness", novelty="not_checked")


def definition(engine, degree, coefficients, parts):
    search.validate(degree, coefficients)
    if engine not in ("triples", "quartets") or parts < 1 or (engine == "quartets" and parts != 1):
        raise ValueError("invalid engine or partition count")
    source = [digest(file) for file in (__file__, core.__file__, search.__file__)]
    return dict(schema=1, algorithm=source, engine=engine, degree_cap=str(degree),
                exact_weight=8, coefficients=[str(x) for x in sorted(set(coefficients))],
                sign="signed targets, minimal even translations",
                partition="(norm // 8) % parts" if engine == "triples" else "whole stream",
                expected=list(range(parts)))


def partition(case, i, folder):
    targets = list(map(int, case["coefficients"]))
    degree = int(case["degree_cap"])
    if case["engine"] == "triples":
        hits = search.triples(degree, targets, part=i, parts=len(case["expected"]))
    else:
        hits = search.quartets(degree, targets)
    data = dict(case=case, index=i, stats=hits.stats, counts=hits.counts,
                best={str(m): list(map(str, s)) for m, s in hits.best.items()})
    if folder:
        write(Path(folder)/f"{i}.json", data)
    return data


def aggregate(case, pieces):
    ids = sorted(p["index"] for p in pieces)
    if any(p["case"] != case for p in pieces) or len(set(ids)) != len(ids):
        raise ValueError("wrong or duplicate partition")
    record = dict(case, finished=ids, novelty="not_checked", status="incomplete")
    if ids != case["expected"]:
        return record
    stats, counts, best = Counter(), Counter(), {}
    for p in pieces:
        stats.update(p["stats"])
        counts.update({str(m): n for m, n in p["counts"].items()})
        for m, s in p["best"].items():
            s = tuple(map(int, s))
            if m not in best or (s[-1], s) < (best[m][-1], best[m]):
                best[m] = s
    results = {}
    for m in case["coefficients"]:
        if m in best:
            results[m] = dict(status="minimum_degree_at_weight", representatives=counts[m],
                              witness=witness(best[m], (0,0,0,int(m)), case["engine"]))
        else:
            results[m] = dict(status="absent_within_cap")
    args = ",".join(case["coefficients"])
    cmd = (f"python3 -m jets sweep --engine {case['engine']} --degree {case['degree_cap']} "
           f"--parts {len(ids)} --coefficients={args}")
    record.update(status="complete", stats=stats, results=results, replay=cmd)
    return record


def sweep(engine, degree, targets, parts=1, workers=1, folder=None, resume=False):
    case = definition(engine, degree, targets, parts)
    pieces, missing = [], []
    if folder:
        folder = Path(folder)
        config = folder/"case.json"
        if resume and config.exists() and read(config) != case:
            raise ValueError("resume case or source mismatch")
        write(config, case)
    for i in case["expected"]:
        path = folder / f"{i}.json" if folder else None
        if resume and path and path.exists():
            p = read(path)
            if p["case"] != case or p["index"] != i:
                raise ValueError("stale partition")
            pieces.append(p)
        else:
            missing.append(i)
    if workers == 1 or len(missing) < 2:
        pieces.extend(partition(case, i, folder) for i in missing)
    else:
        with ProcessPoolExecutor(max_workers=min(4, workers)) as pool:
            tasks = [pool.submit(partition, case, i, folder) for i in missing]
            pieces.extend(task.result() for task in tasks)
    return aggregate(case, pieces)


def prime_targets():
    primes = [p for p in range(3, 252, 2) if all(p % j for j in range(2, p))]
    return sorted({sign*m for p in primes for m in (p, p*p) for sign in (-1, 1)} | {1,-1,15,-15})
