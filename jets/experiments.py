"""Small deterministic evidence records, independent of the large exclusions."""
from decimal import Decimal, localcontext
from math import gcd

from .construct import LOWER, mixed, obstruction, specified
from .core import horner, jet
from .cost import costs
from .dp import prefixes
from .families import (affine, affine_bad, benchmark, instance, lookup, split_lines,
                       squares, collisions)
from .length import c, compact, greedy, linear_optimum, scale_power, sharp
from .lift import A, B, C, gaps
from .records import witness


def certificates():
    examples = [(LOWER,(0,27,0,4),"lower"),
                (specified((0,27,0,4)),(0,27,0,4),"D6"),
                ((0,19,97,128,408,431,571,582),(0,0,0,17),"cap trap"),
                ((10,13,39,40,113,114,118,119),(0,2,1,0),"supplied"),
                ((5,8,24,25,44,45,49,50),(0,-2,-1,0),"supplied")]
    examples.extend((s,(0,0,0,1),"H1") for s in (A,B,C))
    examples.extend((mixed(*t),(0,*t),"D5") for t in ((2,1,0),(-2,-1,0)))
    examples.extend((lookup(m),(0,0,0,m),"F4") for m in (20477,34129**2))
    values, intersection = obstruction()
    return dict(obstruction=dict(modulus=27, period=81, values=values, intersection=intersection),
                gap_intersection=sorted(gaps(A) & gaps(B) & gaps(C)),
                minimum_weight=dict(index=0, weight=22, proof="D3"),
                witnesses=[witness(s,t,source) for s,t,source in examples],
                costs=[dict(p=p, n=3, support=list(map(str,s)), full=e, truncated=f)
                       for p in (2,3,5) for s in ((), (0,1,3,4), (8,9,11,12))
                       for e,f in [costs(s,3,p)]])


def families():
    rows = []
    for row in affine():
        m,d,base,slopes = row
        bad = affine_bad(row)
        for k in range(4+len(bad)):
            if k not in bad:
                instance(row,k)
        rows.append(dict(base=list(map(str,base)), half_slopes=list(map(str,slopes)),
                         first=str(m), step=str(d), collisions=list(map(str,sorted(bad)))))
    rows.sort(key=lambda r: (abs(int(r["step"])),r["first"]))
    split = []
    for t in (7,11,23,31,43):
        base,slopes,m,d = split_lines(t)
        split.append(dict(t=t, first=str(m), step=str(d), primitive=gcd(m,d)==1,
                          base=list(map(str,base)), slopes=list(map(str,slopes)),
                          collisions=list(map(str,sorted(collisions(list(zip(base,slopes))))))))
    return dict(affine_bound=120, primitive=rows, square_bound=[9,6],
                square_matches=len(list(squares())), split=split,
                benchmark_samples=[[list(map(str,benchmark(i,k))) for k in range(5)]
                                   for i in range(2)])


def length_cases(r):
    values = {0, 1, 3, 5, 7, 9, 11, 13, 15, 17}
    for k in (1,2,3,5,8,13,19):
        for v in (2**k, c(r,k), k**(r+1)):
            values.update((v-1,v,v+1))
    values.add(10**(4*(r+1)-2))
    return sorted(values | {-x for x in values})


def lengths(short_path):
    rows = []
    for r in (1,2,3):
        opt = {}
        if r > 1:
            for d,states in enumerate(prefixes(r+1, 14, False), -1):
                for z in states:
                    if not any(z[:-1]):
                        opt.setdefault(z[-1], d)
        if r == 3:
            with short_path.open() as table:
                next(table)
                for line in table:
                    m,d,_,_ = line.split(",")
                    if int(m) in opt and opt[int(m)] != int(d):
                        raise ArithmeticError("prefix minimum mismatch")
                    opt[int(m)] = int(d)
        for m in length_cases(r):
            if r == 1:
                opt[m] = max(linear_optimum(m),default=-1)
            row = dict(r=r, m=str(m), optimum=str(opt[m]) if m in opt else None)
            with localcontext() as ctx:
                ctx.prec = 30
                scale = Decimal(scale_power(r,m))**(Decimal(1)/(r+1)) if m else None
            for key, (s,meta) in (("greedy",(greedy(r,m),{})),("sharp",sharp(r,m)),
                                  ("compact",sharp(r,m,compact))):
                # Independent of the binomial repair logic.
                if horner(s, r+1) != (0,)*r+(m,):
                    raise ArithmeticError("length mismatch")
                d = max(s, default=-1)
                row[key] = dict(degree=str(d), weight=len(s),
                                ratio=format(Decimal(d)/scale, ".6f") if m else None, **meta)
            rows.append(row)
    return rows
