"""Complete pure cubic minimum degrees, without fixing the weight."""
from collections import defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import tempfile

from .construct import checked


def oracle(cap=36):
    """Match all parity subsets of admissible cardinalities by raw moments."""
    best = {0: (-1,0,())}
    stats = {}
    sq = [k*k for k in range(cap+1)]
    cube = [k**3 for k in range(cap+1)]
    for w in range(8,cap+2,8):
        h = w//2
        even = defaultdict(list)
        for e in combinations(range(0,cap+1,2),h):
            even[sum(e),sum(map(sq.__getitem__,e))].append((sum(map(cube.__getitem__,e)),e))
        joined = matched = 0
        for o in combinations(range(1,cap+1,2),h):
            group = even.get((sum(o),sum(map(sq.__getitem__,o))))
            if not group:
                continue
            joined += 1
            q = sum(map(cube.__getitem__,o))
            for p,e in group:
                matched += 1
                m,rem = divmod(q-p,6)
                if rem or w%16!=8*(m%2):
                    raise ArithmeticError("moment identity")
                d = max(o[-1],e[-1])
                if m not in best or (d,w) <= best[m][:2]:
                    entry = (d,w,tuple(sorted(o+e)))
                    if m not in best or entry < best[m]:
                        best[m] = entry
        odds = comb((cap+1)//2,h)
        stats[str(w)] = dict(even=comb(cap//2+1,h),odd=odds,no_bucket=odds-joined,
                             moment_pairs=matched)
    return best,stats


def save(path):
    best,stats = oracle()
    gap = next(i for i in range(1,len(best)+1) if i not in best or -i not in best)
    with tempfile.NamedTemporaryFile("w",dir=path.parent,delete=False) as f:
        f.write("m,degree,weight,support\n")
        for m in range(1-gap,gap):
            d,w,s = best[m]
            checked(s,(0,0,0,m),w)
            f.write(f"{m},{d},{w},"+" ".join(map(str,s))+"\n")
    Path(f.name).replace(path)
    return dict(schema=1, n=4, degree_cap="36", weights=[0,8,16,24,32],
                status="minimum_degree", novelty="not_checked", expected=[0], finished=[0],
                replay="python3 -m jets audit --profile core", engine="all parity subsets",
                sign="both signs, no translation", stats=stats, distinct_targets=len(best),
                first_missing_magnitude=str(gap),
                missing_signs=[str(m) for m in (-gap,gap) if m not in best])


def lookup(m):
    path = Path(__file__).resolve().parent.parent/"results"/"short.csv"
    if path.exists():
        with path.open() as f:
            next(f)
            for line in f:
                k,_,w,s = line.split(",")
                if int(k)==m:
                    return checked(map(int,s.split()),(0,0,0,m),int(w))
    return None
