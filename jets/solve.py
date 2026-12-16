"""Small public dispatcher. No inference of global nonexistence from lookup misses."""
from math import isqrt
from pathlib import Path

from .construct import LOWER, checked, pure, quadratic_unit, small, specified
from .core import append, product, residue
from .families import lookup
from .length import compact, linear_optimum, scale_power, sharp
from .lift import odd
from .records import read
from .short import lookup as short_lookup


def cubic(m):
    if not m or not m%2 or abs(m)==1:
        return pure(3,m)
    path = Path(__file__).resolve().parent.parent/"results"
    for d in (360,720,1080,1800,2700,4050):
        name = path/f"triples-{d}.json"
        if name.exists():
            row = read(name)["results"].get(str(m),{})
            if "witness" in row:
                return checked(tuple(map(int,row["witness"]["support"])),(0,0,0,m),8)
    s = lookup(m)
    if s:
        return s
    for a in range(3,min(100001,isqrt(abs(m)))+1,2):
        b,rem = divmod(abs(m),a)
        if not rem and b>a:
            return append((),product([1,a,b]),m<0)
    return pure(3,m)


def solve_target(t, weight=None, objective="weight"):
    residue(t)
    n = len(t)
    r = n-1
    m = t[-1]
    if objective == "length":
        if weight is not None or any(t[:-1]) or r not in (1,2,3):
            raise ValueError("length mode requires a pure target of order 1, 2 or 3 without --weight")
        if scale_power(r,m)>100000**(r+1):
            return dict(status="incomplete",warning="grid exceeds 100000, no expanded witness verified")
        if r==3:
            exact = short_lookup(m)
            if exact is not None:
                return exact
        if r==1:
            return linear_optimum(m)
        return min((sharp(r,m)[0], sharp(r,m,compact)[0], compact(r,m)),
                   key=lambda s: (max(s,default=-1),len(s)))
    if weight is not None:
        if n!=4:
            raise ValueError("specified weights require four coordinates")
        if weight==8 and not any(t[:3]) and m%2:
            s = cubic(m)
            if len(s)==8:
                return s
        return specified(t, weight)
    if n==4:
        if t==(0,27,0,4):
            return LOWER
        if not any(t[:3]):
            return cubic(m)
        if t[:3]==(0,0,1):
            return quadratic_unit(m)
        return specified(t)
    if n<=3:
        if abs(t[0])+12>100000:
            return dict(status="incomplete", warning="size limit, no expanded witness verified",
                        recipe="Use constant positions, then separated linear and quadratic blocks (D2).")
        return small(t)
    if any(t[:-1]):
        raise ValueError("above dimension four only pure targets are supported")
    if not m:
        return ()
    if r>12:
        return dict(status="incomplete", warning="order exceeds CLI expansion budget, no witness verified",
                    recipe="Use D1 for even m, H4-H6 for odd m.")
    return odd(r,m) if m%2 else pure(r,m)
