"""Small console summary for the one-worker release, using only saved records."""
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

from .bench import METHODS, quantiles
from .panels import ROOT, RANGES


def report(folder):
    aggregate = Counter()
    for name in RANGES:
        info = json.loads((folder/(name+".json")).read_bytes())
        timing = json.loads((folder/(name+".time.json")).read_bytes())
        metrics = info["metrics"]
        rows = json.loads(gzip.decompress((folder/(name+".json.gz")).read_bytes()))["rows"]
        print(name,len(rows),"prime square joint, new, lost, wall cpu")
        for mode in METHODS:
            result = metrics["methods"][mode]
            pair = result["sides"]
            fields = []
            for key,tail in [("hits","joint"),("new","joint_new"),("lost","joint_lost")]:
                fields.extend([pair[0][key],pair[1][key],result[tail]])
            if mode=="control":
                cost = [timing["control"][k] for k in ("wall","cpu")]
            else:
                cost = timing["wall_cpu"].get(mode,[])
            print(mode,*fields,*[round(x,3) for x in cost])
            aggregate.update({(mode,i):x for i,x in enumerate(fields)})
        for j in (1,2):
            words = [r[j][2]["practical"] for r in rows if "practical" in r[j][2]]
            print("column",j,"practical degree, degree/m, bits for eight indices")
            sizes = metrics["methods"]["practical"]["sides"][j-1]["sizes"]
            print(sizes["degree"],sizes["ratio"],
                  quantiles([sum(max(int(x).bit_length(),1) for x in h["support"]) for h in words]))
        print("practical joint primes",
              [p for p,x,y in rows if "practical" in x[2] and "practical" in y[2]])
    print("all panels")
    for mode in METHODS:
        print(mode,*[aggregate[mode,i] for i in range(9)])


if __name__=="__main__":
    report(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results")
