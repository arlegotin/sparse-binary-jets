"""Hash a cold dense stream while forwarding it to a separate moment checker."""
import hashlib
import struct
import subprocess
import tempfile
from pathlib import Path

from .build import compile_tool,elapsed,machine,stamp
from .plan import ROOT,WORK,digest,ids,save

RECORD = struct.Struct("<9I")
FIXTURES = (1,3,7,15,37,257,5927,61141,66049,121739,9999999,99999999)


def selection(limit):
    names = {10000000:("retrospective","prefix"),100000000:("prospective",)}.get(limit,())
    want = {x for x in FIXTURES if x<=limit}
    for panel in names:
        for p in ids(panel):
            want.add(p)
            if p*p<=limit:
                want.add(p*p)
    return sorted(want)


def run(limit,out=WORK,policy="sharp",sanitize=False):
    if type(limit) is not int or not 1<=limit<=100000000 or policy not in ("sharp","any"):
        raise ValueError("interval parameters")
    name = f"interval-{limit}-{policy}"
    start = stamp()
    gen = compile_tool("interval",sanitize)
    checker = compile_tool("check_interval",sanitize)
    build = elapsed(start)
    want = selection(limit)
    sha = hashlib.sha256()
    out = Path(out)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        pick = Path(tmp)/"pick"
        pick.write_text("".join(f"{x}\n" for x in want))
        args = [gen,str(limit),"256","64",policy]
        start = stamp()
        stream = Path(tmp)/"selection"
        with stream.open("wb") as file, subprocess.Popen(args,stdout=subprocess.PIPE,
                stderr=subprocess.PIPE) as src, subprocess.Popen(
                [checker,str(limit),pick,policy],stdin=subprocess.PIPE,
                stdout=file,stderr=subprocess.PIPE) as dst:
            for chunk in iter(lambda:src.stdout.read(1<<20),b""):
                sha.update(chunk)
                dst.stdin.write(chunk)
            dst.stdin.close()
            detail = src.stderr.read().decode().strip()
            checks = dst.stderr.read().decode().strip()
            if src.wait() or dst.wait():
                raise RuntimeError(f"budget_exhausted or invalid stream: {detail} {checks}")
        cost = elapsed(start)
        blob = stream.read_bytes()
        sample = {row[0]:row[1:] for row in RECORD.iter_unpack(blob)}
        if sorted(sample)!=want or len(blob)!=len(want)*RECORD.size:
            raise ValueError("incomplete selection")
    counts = dict(zip(("missing","last_c","forms","zero_A","points","collisions","over","max"),
                      map(int,detail.split()),strict=True))
    check = dict(zip(("count","positive","negative","equal"),map(int,checks.split()),strict=True))
    if counts["missing"] or check["positive"]!=counts["max"] or check["count"]!=(limit+1)//2:
        raise ValueError("inconsistent counters")
    record = dict(limit=limit,policy=policy,sha256=sha.hexdigest(),counts=counts,checked=check,
                  fixtures={str(k):sample[k] for k in FIXTURES if k<=limit},
                  selection=digest(blob),H=256,L=64)
    save(WORK/(name+".bin"),blob)
    save(out/(name+".json"),record)
    save(out/(name+".time.json"),dict(machine=machine(),build=build,cost=cost))
    return record


def lower(out=WORK):
    tool = compile_tool("check_37")
    start = stamp()
    data = list(map(int,subprocess.check_output([tool]).split()))
    cost = elapsed(start)
    if data!=[11601851,194722,0,0]:
        raise ArithmeticError("37 exhaustion")
    result = dict(cap=1309,triples=data[0],norms=data[1],differences=data[2],sums=data[3],
                  positive=[0,3,709,764,812,871,1303,1310],negative=[0,7,439,498,546,601,1307,1310])
    save(Path(out)/"lower.json",result)
    save(Path(out)/"lower.time.json",cost)
    return result
