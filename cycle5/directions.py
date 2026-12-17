"""Slope search by squared-norm slabs. No bound on intercepts."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt, prod
from .algebra import cof, dot, require


def canonical(v):
    """Permute and adjust signs. Return the primitive ordered pair and a trace."""
    v = tuple(v)
    require(len(v) == 6 and all(type(i) is int for i in v), "six integer slopes")
    a, b = v[:3], v[3:]
    require(dot(a, a) == dot(b, b) and prod(a) == prod(b), "unequal invariants")
    g = gcd(*v)
    require(g, "zero direction")
    rev = -1 if prod(a) < 0 else 1
    groups = []
    for start in (0, 3):
        order = sorted(range(start, start + 3), key=lambda i: abs(v[i]))
        flips = [-1 if rev * v[i] < 0 else 1 for i in order]
        if prod(flips) < 0:
            require(v[order[0]] == 0, "sign normalization")
            flips[0] = -1
        groups.append((tuple(abs(v[i]) // g for i in order), order, flips))
    groups.sort()
    (a, i, f), (b, j, h) = groups
    require(a != b, "matched slopes")
    return a + b, dict(order=i + j, flips=f + h, reverse=rev, scale=g)


def invariant(v):
    a, b = v[:3], v[3:]
    return dot(cof(a), cof(a)) - dot(cof(b), cof(b))


def parity(v):
    return sum(i % 2 for i in v[:3]) == 1


def slopes(limit, positive=True, one_odd=False):
    """Enumerate all tied triples. Repetitions within a triple are allowed."""
    require(type(limit) is int and limit > 0, "positive height")
    result = []
    if not positive:
        buckets = defaultdict(list)
        for i, j in combinations_with_replacement(range(limit + 1), 2):
            buckets[i * i + j * j].append((0, i, j))
        for rows in buckets.values():
            for a, b in combinations(rows, 2):
                if gcd(*a, *b) == 1 and (not one_odd or parity(a + b)):
                    result.append(a + b)
    else:
        width = 3 * limit**2 + 1 if limit <= 125 else 40000
        for start in range(0, 3 * limit**2 + 1, width):
            seen = {}
            end = start + width - 1
            for i in range(1, limit + 1):
                for j in range(i, limit + 1):
                    norm = i * i + j * j
                    if norm + j * j > end:
                        break
                    if one_odd and i % 2 and j % 2:
                        continue
                    lo = max(j, isqrt(start - norm - 1) + 1 if start > norm else 1)
                    hi = min(limit, isqrt(end - norm))
                    if one_odd:
                        lo += (1 - i - j - lo) % 2
                    for k in range(lo, hi + 1, 2 if one_odd else 1):
                        key = (i * j * k) * width + (norm + k * k - start)
                        old = seen.get(key)
                        if old is None:
                            seen[key] = (i, j, k)
                            continue
                        for z in range(0, len(old), 3):
                            v = old[z : z + 3] + (i, j, k)
                            if gcd(*v) == 1:
                                result.append(v)
                        seen[key] = old + (i, j, k)
    return sorted(result, key=lambda v: (max(v), v))
