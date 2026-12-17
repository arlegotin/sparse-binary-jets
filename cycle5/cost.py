"""Exhaust the projected lattice at a fixed reciprocal leading-span cap."""

from fractions import Fraction
from math import gcd, isqrt
from .algebra import add, determinant, dot, lattice, metric, pencil, require, scale, signed
from .words import lift, normal, price, valid


def diagonal_bounds(G, top):
    det = determinant(*G)
    require(det > 0, "projection not positive definite")
    out = []
    for i in range(3):
        j, k = i - 1, i - 2
        minor = G[j][j] * G[k][k] - G[j][k] ** 2
        out.append(isqrt(top * minor // det))
    return out


def solve(a, b, c, limit):
    """All integer zeros of ax²+bx+c in [-limit,limit]."""
    if not a:
        if not b:
            return range(-limit, limit + 1) if not c else ()
        return (-c // b,) if c % b == 0 and abs(c // b) <= limit else ()
    disc = b * b - 4 * a * c
    if disc < 0:
        return ()
    r = isqrt(disc)
    if r * r != disc:
        return ()
    return tuple(
        n // (2 * a)
        for n in ((-b + r, -b - r) if r else (-b,))
        if n % (2 * a) == 0 and abs(n // (2 * a)) <= limit
    )


def kernel_search(v, cap=500):
    require(type(cap) in (int, Fraction) and cap >= 0, "exact nonnegative cap")
    N = dot(v, v)
    u, L = lattice(v)
    pencil(v, L)
    inner = metric(v)
    G = tuple(tuple(inner(x, y) for y in L) for x in L)
    top = 2 * N * cap**2
    bounds = diagonal_bounds(G, top)
    i, j, k = sorted(range(3), key=bounds.__getitem__)
    A, B, C = (bounds[e] for e in (i, j, k))
    x, y, z = L[i], L[j], L[k]
    X, Y, Z = signed(x), signed(y), signed(z)
    a, b, c = dot(z, Z), 2 * dot(x, Z), 2 * dot(y, Z)
    d, e, f = dot(x, X), 2 * dot(x, Y), dot(y, Y)
    answers = []
    pairs = isotropic = inside = 0
    for p in range(A + 1):
        for q in range(-B if p else 0, B + 1):
            pairs += 1
            for r in solve(a, b * p + c * q, d * p * p + e * p * q + f * q * q, C):
                if (not p and not q and r <= 0) or gcd(p, q, r) != 1:
                    continue
                isotropic += 1
                w = add(add(scale(p, x), y, q), z, r)
                require(not dot(u, w) and gcd(*w) == 1, "saturation")
                if inner(w, w) > top:
                    continue
                inside += 1
                U = lift(v, w)
                if valid(v, U) == "line" and price(v, U) <= cap:
                    line, trace = normal(v, U)
                    answers.append(dict(line=line.record(), transform=trace))
    return dict(
        v=list(v),
        bounds=[A, B, C],
        pairs=pairs,
        isotropic=isotropic,
        inside=inside,
        answers=answers,
    )


def search(directions, cap=500):
    out = []
    sums = [0, 0, 0]
    for v in directions:
        result = kernel_search(v, cap)
        for ans in result["answers"]:
            row = ans["line"]
            out.append(dict(height=max(v), slopes=list(v), **ans))
        for i, k in enumerate(("pairs", "isotropic", "inside")):
            sums[i] += result[k]
    out.sort(key=lambda i: (Fraction(*map(int, i["line"]["R"])), i["slopes"], i["line"]["U"]))
    return dict(
        cap=[str(cap.numerator), str(cap.denominator)],
        directions=len(directions),
        pairs=sums[0],
        isotropic=sums[1],
        inside=sums[2],
        rows=out,
    )
