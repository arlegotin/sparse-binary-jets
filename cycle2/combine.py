"""Opt-in deployment of the benchmark union. Preserve the old fallback."""
from jets.core import integer, jet, powers
from jets.solve import cubic
from .bench import choose
from .practical import MODES, solve


def union(m):
    if integer(m)%2!=1:
        raise ValueError("odd m required")
    s = cubic(m)
    if len(s) not in (8,24) or jet(s)!=powers(s) or jet(s)!=(0,0,0,m):
        raise ArithmeticError("control construction failed")
    old = dict(m=str(m),method="control",budget="pinned",weight=len(s),
               support=list(map(str,s)),degree=str(max(s)))
    if len(s)==8:
        old.update(status="minimum_weight",proof="D1")
    else:
        old["status"] = "upper_bound"
    hits = {"control":old} if len(s)==8 else {}
    searches = {}
    for mode in MODES:
        r = solve(m,mode)
        searches[mode] = {k:v for k,v in r.items() if k!="best"}
        if r["best"]:
            hits[mode] = dict(r["best"],method=mode,budget=r["budget"])
    winner = choose(hits)
    return dict(method="union",searches=searches,control_weight=len(s),
                status="minimum_weight" if winner else "upper_bound",
                best=hits[winner] if winner else old)
