"""Reproduce the full weight-degree frontier on the signed interval [-251,251]."""
import argparse
import csv
from pathlib import Path
import sys

from jets.core import powers
from jets.records import read
from jets.search import quartets, triples
from verify_results import check


def endpoints():
    directory = Path(__file__).resolve().parent/"results"
    with (directory/"short.csv").open() as f:
        shortest = {int(row["m"]):tuple(map(int,row["support"].split()))
                    for row in csv.DictReader(f) if abs(int(row["m"]))<=251}
    odd = {m for m in shortest if m%2}
    sparse = {}
    for cap in (360,720,1080,1800,2700,4050):
        record = read(directory/f"triples-{cap}.json")
        if record["finished"]!=record["expected"] or record["status"]!="complete":
            raise ValueError("incomplete search")
        for key,row in record["results"].items():
            m = int(key)
            if m in odd and "witness" in row:
                sparse[m] = tuple(check(row["witness"]))
    others = sorted(odd-sparse.keys())
    # Every remaining composite splits into distinct factors with sum <=86.
    a,b = triples(88,others), quartets(88,others)
    if a.best!=b.best or a.counts!=b.counts or a.best.keys()!=set(others):
        raise ArithmeticError("small composite minima disagree")
    sparse.update(a.best)
    for m in range(-251,252):
        s = shortest[m]
        t = sparse[m] if m%2 else s
        if not (len(t)==(8 if m%2 else 16 if m else 0)
                and len(s) in (len(t),len(t)+16)
                and max(s,default=-1)<=max(t,default=-1)):
            raise ArithmeticError("uncertified frontier")
        if len(t)==len(s) and t!=s:
            raise ArithmeticError("minimum tie break")
        for support in ((t,) if s==t else (t,s)):
            if powers(support)!=(0,0,0,m):
                raise ArithmeticError("wrong endpoint")
            yield m,support


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m",type=int,nargs="?",choices=None)
    m = parser.parse_args().m
    if m is not None and abs(m)>251:
        parser.error("certified interval is -251 to 251")
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("m","weight","degree","support"))
    for target,s in endpoints():
        if m is None or m==target:
            writer.writerow((target,len(s),max(s,default=-1)," ".join(map(str,s))))


if __name__=="__main__":
    main()
