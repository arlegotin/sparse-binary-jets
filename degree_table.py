"""Generate the signed minimum-degree table from certified sweep records."""
from pathlib import Path
import json


def table(folder):
    free = {}
    with (folder/"short.csv").open() as f:
        next(f)
        for line in f:
            m,d,w,_ = line.split(",")
            free[int(m)] = (int(d), int(w))
    rows = {}
    caps = []
    for d in (360,720,1080,1800,2700,4050):
        record = json.loads((folder/f"triples-{d}.json").read_text())
        if record["finished"] != record["expected"] or record["status"]!="complete":
            raise ValueError("incomplete")
        missed = []
        for m,r in record["results"].items():
            if r["status"]=="minimum_degree_at_weight":
                rows[int(m)] = r["witness"]["degree"]
            elif int(m)>0:
                missed.append(int(m))
        caps.append((d,len(record["coefficients"])//2,len(missed)))
    print("""# Signed minimum degrees at exactly eight positions

The jet is (0,0,0,m) in dimension four. Each degree is inclusive and
counts from zero. All these witnesses are minimum weight by congruence.
Degree with free weight can be smaller. See [F1–F3](cubic.md) for proof
of exhaustiveness and [replay details](replay.md) for resource use.

The last two columns allow any weight and show (degree, weight)
at the shortest length. The complete [CSV](../results/short.csv)
covers −1068 through 1068. See [L7](length.md) for the separate proof.

|m|D(+m)|D(−m)|free +m|free −m|
|---:|---:|---:|---:|---:|""")
    for m in (1,3,5,7,9,11,13,15,17):
        print(f"|{m}|{rows[m]}|{rows[-m]}|{free[m]}|{free[-m]}|")
    print("""
## All 53 odd primes through 251 and their squares

|p|D(+p)|D(−p)|D(+p²)|D(−p²)|
|---:|---:|---:|---:|---:|""")
    for p in range(3,252,2):
        if all(p%d for d in range(2,p)):
            print(f"|{p}|{rows[p]}|{rows[-p]}|{rows[p*p]}|{rows[-p*p]}|")
    print("""
## Progressive caps

The first row includes the two controls 1 and 15. Both signs were
tested each time. The misses were symmetric in sign at these caps,
although minimum degrees can differ by one.

|Inclusive cap|Positive inputs searched|Still absent|
|---:|---:|---:|""")
    for d,count,misses in caps:
        print(f"|{d}|{count}|{misses}|")


if __name__=="__main__":
    table(Path("results"))
