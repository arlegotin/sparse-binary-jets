"""One-worker, unmodified cycle-1 dispatcher. Time only the dispatcher in call totals."""
import json
import platform
import resource
import sys
import time

from jets.core import jet, powers
from jets.solve import cubic
from .panels import ROOT, SCRATCH, descriptor, digest, encode, panel, save, RANGES

BASE = "641edf07ceecbafd274b43673ab1900927c4c60de07f7ba17aa1c2a036f8989f"


def pinned():
    manifest = (ROOT.parent/"results/manifest.json").read_bytes()
    if digest(manifest) != BASE:
        raise ValueError("cycle-1 manifest mismatch")
    data = json.loads(manifest)
    for folder,files in (("jets",data["source"]),("results",data["files"])):
        for name,value in files.items():
            if digest((ROOT.parent/folder/name).read_bytes()) != value:
                raise ValueError("cycle-1 dependency changed: "+name)
    return digest(encode([BASE,digest((ROOT/"control.py").read_bytes()),
                          digest((ROOT/"panels.py").read_bytes())]))


def run(name, resume=False):
    key = dict(panel=descriptor(name), fingerprint=pinned(), schema=1)
    if json.loads((ROOT/"results/panels.json").read_bytes())[name] != key["panel"]:
        raise ValueError("panel is not frozen")
    folder = SCRATCH/name/"control"
    inputs = panel(name)
    start = time.monotonic()
    wall = cpu = 0.0
    rows = []
    for i in range(0,len(inputs),500):
        path = folder/f"{i}.json"
        ids = inputs[i:i+500]
        case = dict(key, ids=ids)
        if resume and path.exists():
            piece = json.loads(path.read_bytes())
            if (piece["case"] != case or [r[0] for r in piece["rows"]] != ids
                    or digest(encode(piece["rows"])) != piece["sha256"]):
                raise ValueError("stale control partition")
        else:
            group = []
            tw = tc = 0.0
            for p in ids:
                pair = [p]
                for m in (p,p*p):
                    w,c = time.monotonic(), time.process_time()
                    s = cubic(m)
                    tw += time.monotonic()-w
                    tc += time.process_time()-c
                    if len(s) not in (8,24) or jet(s)!=(0,0,0,m) or (len(s)==8 and powers(s)!=jet(s)):
                        raise ArithmeticError("old result")
                    # An abstention from eight stores only the 24-term upper bound's degree.
                    pair.append(list(map(str,s)) if len(s)==8 else str(max(s)))
                group.append(pair)
            piece = dict(case=case, rows=group, wall=tw,cpu=tc,sha256=digest(encode(group)))
            save(path,piece)
        wall += piece["wall"]
        cpu += piece["cpu"]
        rows.extend(piece["rows"])
    if [r[0] for r in rows] != inputs:
        raise ValueError("panel gap")
    save(folder/"complete.json",dict(key=key,rows=rows,sha256=digest(encode(rows))))
    log = dict(wall=wall,cpu=cpu,elapsed=time.monotonic()-start,resumed=resume,
               maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               python=sys.version,os=platform.system(),machine=platform.machine())
    save(folder/"cost.json",log)
    print(name,log,flush=True)


def read(name):
    key = dict(panel=descriptor(name), fingerprint=pinned(),schema=1)
    path = SCRATCH/name/"control"
    data = json.loads((path/"complete.json").read_bytes())
    if (data["key"]!=key or digest(encode(data["rows"]))!=data["sha256"]
            or [r[0] for r in data["rows"]]!=panel(name)):
        raise ValueError("stale control")
    return data["rows"],json.loads((path/"cost.json").read_bytes())


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel",choices=RANGES)
    parser.add_argument("--resume",action="store_true")
    args = parser.parse_args()
    for name in ([args.panel] if args.panel else RANGES):
        run(name,args.resume)
