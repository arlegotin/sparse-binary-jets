"""Sparse unit transfer, with explicit internal Laurent supports."""
from itertools import combinations
from .construct import UNIT, checked
from .core import Laurent, append, integer, word

A = UNIT
B = (0, 11, 101, 154, 168, 227, 283, 300)
C = (1, 44, 138, 265, 285, 374, 938, 943)


def gaps(s):
    return {b-a for a,b in combinations(s, 2) if (b-a) % 2}


def fourth(m):
    if integer(m) % 2 != 1:
        raise ValueError("odd m required")
    s = next(s for s in (A,B,C) if abs(m) not in gaps(s))
    return checked(append((), s+tuple(k+abs(m) for k in s), m < 0), (0,)*4+(m,), 16)


def translate(s, t):
    return Laurent(tuple(i+t for i in s.positions))


def pair(p, q, m):
    return Laurent(p.positions + tuple(i+m for i in q.positions))


def reflect(p, r):
    return Laurent(tuple(r-i for i in p.positions))


def seeds():
    return translate(Laurent(B), 11895086), translate(Laurent(A), 1472696)


def coefficients(p, r, depth=8):
    z = p.series(r+1+depth)
    if len(p.positions) != 2**r or z[:r+2] != (0,)*r+(1,0):
        raise ArithmeticError("not a centered unit")
    return z[r:]


def advance(p, q, r):
    t = coefficients(p, r, 2)[2] - coefficients(q, r, 2)[2]
    return translate(pair(p, q, 1), t), pair(p, reflect(p,r), 1), t


def symmetric(p, r):
    return pair(p, reflect(p,r), 1)


def double_step(p, q, r):
    u = symmetric(p, r)
    out = []
    for y in (reflect(q,r), q):
        v = symmetric(y, r)
        raw = pair(u, v, 1)
        t = raw.series(r+4)[-1]
        out.append((translate(raw,t), t))
    return out


def readout(p, q, r, m, two=False):
    if integer(m) % 2 == 0:
        raise ValueError("odd m required")
    if two:
        p, q = symmetric(p,r), symmetric(q,r)
        r += 1
        other = p
    else:
        other = reflect(p,r)
    first = set(p.positions)
    branch = int(any(i+m in first for i in q.positions))
    out = pair(p, other if branch else q, m).public()
    return checked(out, (0,)*(r+1)+(m,), 2**(r+1)), branch


def odd(r, m):
    if r < 4:
        raise ValueError("order >=4 required")
    if r == 4:
        return fourth(m)
    p,q = seeds()
    j = 3
    while j+2 < r:
        (p,_), (q,_) = double_step(p,q,j)
        j += 2
    return readout(p,q,j,m,two=(r==j+2))[0]


def force(p, q, r, two=False):
    """Use actual cross differences, one forcing each candidate to collide."""
    if two:
        left, right = symmetric(p,r), symmetric(q,r)
        alt = left
    else:
        left, right, alt = p, q, reflect(p,r)
    for branch, other in [(1,right), (0,alt)]:
        m = next(i-j for i in left.positions for j in other.positions if (i-j)%2)
        _, used = readout(p,q,r,m,two)
        if used != branch:
            raise ArithmeticError("collision handling")
        yield str(m)


def audits():
    p, q = seeds()
    old = []
    t = 11895086
    for r in range(3,10):
        R = abs(t)
        a,b = coefficients(p,r), coefficients(q,r)
        if (10*max(abs(k-t) for k in p.positions)>R or 4*max(map(abs,q.positions))>R
                or 5*abs(a[2])<2*R*R or 10*abs(b[2])>R*R or a[2]%2 or b[2]%2
                or any(abs(c)>(2*R)**j for row in (a,b) for j,c in enumerate(row))):
            raise ArithmeticError("original invariant")
        old.append(dict(r=r, digits=len(str(R)), R=str(R), forced=list(force(p,q,r)),
                        series=[list(map(str,row)) for row in (a,b)]))
        if r < 9:
            p,q,t = advance(p,q,r)
    p, q = seeds()
    x, y = 11895086, 1472696
    new = []
    for r in range(3,10,2):
        a,b = coefficients(p,r), coefficients(q,r)
        gap = min(y,x-y)
        width = max(max(abs(k-h) for k in s.positions) for s,h in [(p,x),(q,y)])
        if (gap**5 < 3**5*x**4 or 20*(width+r+3)>gap
                or any(abs(c)>(2*x)**j for row in (a,b) for j,c in enumerate(row))
                or any(100*abs(3*row[3]-h**3)>3*gap**3 for row,h in [(a,x),(b,y)])):
            raise ArithmeticError("two-order invariant")
        new.append(dict(r=r, digits=len(str(x)), x=str(x), y=str(y), width=str(width),
                        forced=[list(force(p,q,r,mode)) for mode in (False,True)],
                        series=[list(map(str,row)) for row in (a,b)]))
        if r < 9:
            (p,x),(q,y) = double_step(p,q,r)
    return dict(original=old, double_step=new)
