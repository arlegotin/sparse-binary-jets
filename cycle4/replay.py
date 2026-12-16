"""Cold, one-process generation of the deterministic mathematical payloads."""
import argparse
from pathlib import Path
import platform
import resource
import sys
import tempfile
from time import perf_counter,process_time

from jets.families import BENCHMARKS

from .catalogue import catalogue
from .core import classify,dec,normalize,require
from .lines import Line,collisions
from .local import local
from .obstruction import barrier,prime,small,split_only
from .panels import BASELINE,ROOT,digest,encode,measure,panels
from .radius import CAPS,combine,density,raw,split
from .solver import construct,progression


def examples():
    formulas = ((3889,1,"reciprocal"),(10889,13,"reciprocal"),(10987,547,"reciprocal"),
                (129404911,59,"prime"),(129404911,487,"reciprocal"))
    words = []
    for p,w,method in formulas:
        require(prime(p),"prime fixture")
        for s in (1,-1):
            row = construct(p,7,w,1,method,s)
            require(row is not None,"failed word")
            words.append(row)
    u,v = progression(7,59)[1],progression(7,487)[1].reciprocal()
    a,m = combine(u.a,u.T,v.a,v.T)
    require(a==129404911%m,"joint class")
    bad = [collisions(line.c,line.d) for line in (u,v)]
    E = Line(*BENCHMARKS[0])
    P = split((1,13,7,11))
    for p,coords in ((8737,E.homogenize(1,8737)[0]),
                     (3096461,raw(P,3096461,601,1,False,1))):
        for s in (1,-1):
            W,b = normalize(coords,p*p,s*p*p)
            require(prime(p),"prime fixture")
            words.append(dict(base=dec(p),target=dec(s*p*p),shift=dec(b),
                              word=list(map(dec,W)),degree=dec(W[-1]),weight=8,
                              method="unmatched_line" if p==8737 else "first_threshold",
                              status="verified_word",**classify(p,W,s)))
    return dict(words=words,joint=[a,m],collision_parameters=bad)


def fingerprint():
    src = list((ROOT/"cycle4").glob("*.py"))+[ROOT/"jets"/"families.py"]
    return {f.relative_to(ROOT).as_posix():digest(f.read_bytes()) for f in src}


def generate(out):
    start,cpu = perf_counter(),process_time()
    out = Path(out)
    out.mkdir(exist_ok=True,parents=True)
    require(out.resolve()!=(ROOT/"cycle4"/"results").resolve(), "use scratch for replay")
    require(not any(out.iterdir()),"use a fresh empty output directory")
    clocks = {}
    manifest = dict(schema=1,cycle=4,baseline=BASELINE,source=fingerprint(),
                    status="complete",grid="base bit length, both signs, no fallback",files={})
    with tempfile.TemporaryDirectory(dir=out) as name:
        tmp = Path(name)
        def record(key,value):
            blob = encode(value)
            (tmp/key).write_bytes(blob)
            manifest["files"][key] = dict(bytes=len(blob),sha256=digest(blob))

        record("examples.json",examples())
        record("local.json",measure(clocks,"local",local))
        record("caps.json",measure(clocks,"caps",lambda:list(map(density,CAPS))))
        record("obstruction.json",measure(clocks,"barrier",lambda:
               dict(barrier=barrier(),small=small(),split_only=split_only())))
        for group,data in panels(clocks).items():
            record(group+".json",data)
        record("catalogue.json",measure(clocks,"catalogue",catalogue))
        require(manifest["source"]==fingerprint(),"source changed during run")
        for file in manifest["files"]:
            (tmp/file).replace(out/file)
        blob = encode(manifest)
        (tmp/"manifest.json").write_bytes(blob)
        (tmp/"manifest.json").replace(out/"manifest.json")
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return dict(status="complete",sha256=digest(blob),platform=platform.platform(),
                interpreter=platform.python_version(),workers=1,wall_seconds=perf_counter()-start,
                cpu_seconds=process_time()-cpu,stages_wall_cpu_seconds=clocks,
                maxrss_bytes=rss if sys.platform=="darwin" else rss*1024)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",required=True,type=Path,help="new or empty directory")
    try:
        result = generate(cli.parse_args().out)
    except (Exception,KeyboardInterrupt) as exc:
        result = dict(status="incomplete",reason=str(exc) or type(exc).__name__)
    sys.stdout.buffer.write(encode(result))
    return int(result["status"]!="complete")


if __name__=="__main__":
    sys.exit(main())
