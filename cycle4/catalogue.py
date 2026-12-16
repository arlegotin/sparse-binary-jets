"""One bounded extension using the frozen Cycle 1 affine catalogue."""
from fractions import Fraction
from math import gcd,lcm,prod

from jets.families import BENCHMARKS,affine
from .core import dec,exact,ratio,require
from .lines import Line,collisions
from .radius import mass


def quartet(t):
    x,y,z = t
    return (x+y+z,x-y-z,-x+y-z,-x-y+z)


def from_triples(row):
    m,T,(a,x,y,b,u,v),(p,q,r,s) = row
    c = tuple(exact(i-(a+x+y),2) for i in quartet((a,x,y))+quartet((b,u,v)))
    d = tuple(i-(p+q) for i in quartet((0,p,q))+quartet((0,r,s)))
    return c,d,m,T


def normalized(args):
    c,d,m,T = args
    require(T and gcd(m,T)==1,"primitive progression")
    if T<0:
        T = -T
        d = tuple(-x for x in d)
    h,a = divmod(m,T)
    return Line(tuple(x-h*y for x,y in zip(c,d)),d,a,T)


def union(classes):
    """Factor disjoint groups before inclusion-exclusion. All T are twice odd."""
    groups = []
    for row in sorted(classes):
        cluster = {row}
        kept = []
        for other in groups:
            if any(gcd(row[1],t)>2 for _,t in other):
                cluster.update(other)
            else:
                kept.append(other)
        groups = kept+[cluster]
    return 1-prod((1-mass(group) for group in groups),start=Fraction(1))


def flatten(groups):
    return [[dec(a),dec(m)] for a,m in sorted(groups)]


def catalogue():
    args = list(BENCHMARKS)+[from_triples(row) for row in affine(120)]
    rows = []
    matching,escape = set(),set()
    short = {33:set(),169:set()}
    for c,d,m,T in args:
        line = normalized((c,d,m,T))
        a,T = line.a,line.T
        same = line.slope_match()
        require(same or set(line.d[:4]).isdisjoint(line.d[4:]),"slope dichotomy")
        exceptions = []
        for x in (1,-1):
            dual = line.reciprocal(x)
            bad = collisions(dual.c,dual.d)
            exceptions.append(dict(x=x,a=dec(dual.a),
                                   bases=[dec(dual.a+k*T) for k in bad]))
            (matching if same else escape).add((dual.a,T))
            if not same:
                # Strict slope comparison gives eventual success regardless of shift.
                for cap,group in short.items():
                    if max(dual.d)-min(dual.d)<cap*T:
                        group.add((dual.a,T))
        rows.append(dict(c=list(map(dec,line.c)),d=list(map(dec,line.d)),
                         a=dec(a),T=dec(T),matched=same,
                         original=[dec(a+k*T) for k in collisions(line.c,line.d)],
                         transfers=exceptions))
    rows.sort(key=lambda i:(i["T"],i["a"],i["c"],i["d"]))
    all_classes = matching|escape
    require(all(a!=1 for a,m in all_classes),"uncovered unit")
    total = union(all_classes)
    controls = [dict(cap=cap,classes=flatten(group),lower=ratio(union(group)))
                for cap,group in short.items()]
    return dict(bound=120,lines=rows,matched=flatten(matching),unmatched=flatten(escape),
                strict_slope_controls=controls,
                period=dec(lcm(*(m for a,m in all_classes))),miss="1",
                matched_mass=ratio(union(matching)),unmatched_mass=ratio(union(escape)),
                total=ratio(total),marginal=ratio(total-union(matching)))
