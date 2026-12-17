"""Independent Cycle 5 audit by reflection, residue balls and inverse coordinates."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import hashlib
from functools import cache
from itertools import combinations, product
import json
from math import comb, gcd, isqrt, lcm, prod
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "cycle4" / "results"


def need(ok, message):
    if not ok:
        raise ValueError(message)


def pack(a):
    return (json.dumps(a, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n").encode()


def same(a, b, message):
    need(pack(a) == pack(b), message)


def sub(a, b, n=1):
    return tuple(i - n * j for i, j in zip(a, b, strict=True))


def ip(x, y):
    return sum(i * j for i, j in zip(x, y, strict=True))


def polar(x, y):
    return ip(x[:3], y[:3]) - ip(x[3:], y[3:])


def dual(x):
    return (x[1] * x[2], x[0] * x[2], x[0] * x[1])


def times(a, k):
    return tuple(x * k for x in a)


def primitive(a):
    g = gcd(*a)
    need(g, "zero ray")
    return tuple(x // g for x in a)


def det(M):
    """Fraction-free elimination with row pivots."""
    A = [list(row) for row in M]
    n = len(A)
    old = sign = 1
    for i in range(n - 1):
        p = next((j for j in range(i, n) if A[j][i]), None)
        if p is None:
            return 0
        if p != i:
            A[i], A[p] = A[p], A[i]
            sign *= -1
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                A[j][k] = (A[i][i] * A[j][k] - A[i][k] * A[j][i]) // old
        old = A[i][i]
    return sign * A[-1][-1]


def index(D):
    return gcd(*(det(t) for t in combinations(D, 3)))


def annihilate(columns, row):
    """Successive column divisions, preserving all integral solutions."""
    columns = list(columns)
    while True:
        work = sorted((abs(ip(c, row)), i) for i, c in enumerate(columns) if ip(c, row))
        if not work:
            return None, columns
        _, pivot = work[0]
        u = columns[pivot]
        if len(work) == 1:
            columns.pop(pivot)
            return times(u, 1 if ip(u, row) > 0 else -1), columns
        for _, i in work[1:]:
            columns[i] = sub(columns[i], u, ip(columns[i], row) // ip(u, row))


def little(v):
    a, b = v[:3], v[3:]
    return a + times(b, -1), dual(a) + times(dual(b), -1)


def reflected(v):
    """Rational section using the Householder map, then the second intersection."""
    a, b = v[:3], v[3:]
    h = sub(a, b)
    n = ip(h, h)

    def reflect(z):
        return sub(times(z, n), h, 2 * ip(z, h))

    f = sub(reflect(dual(b)), dual(a), n)
    x = tuple(a[i - 2] * f[i - 1] - a[i - 1] * f[i - 2] for i in range(3))
    start = times(x, n) + reflect(x)
    eye = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    u, _ = annihilate(eye, v)
    need(ip(u, v) == 1, "primitive slopes")
    P = primitive(sub(start, v, ip(u, start)))
    need(polar(P, P) == 0 and not any(ip(r, P) for r in little(v)), "reflection")
    L = eye
    for row in (*little(v), u):
        _, L = annihilate(L, row)
    need(len(L) == 3 and index(tuple(zip(*L))) == 1, "saturated reflection lattice")
    for I, J in combinations(L, 2):

        def hit(t):
            return sub(times(P, polar(t, t)), t, 2 * polar(P, t))

        A, C = hit(I), hit(J)
        B = sub(sub(hit(sub(I, J, -1)), A), C)
        g = gcd(*A, *B, *C)
        if not g:
            continue
        D = tuple(tuple(x // g for x in r) for r in zip(A, B, C))
        delta = index(D)
        if delta:
            return u, D, delta
    raise ValueError("no second intersection")


def coeffs(v, U):
    x, y = U[:3], U[3:]
    step = sum(
        prod(U[j : j + i] + U[j + i + 1 : j + 3]) * v[j + i] * (1 if j else -1)
        for j in (0, 3)
        for i in range(3)
    )
    return prod(y) - prod(x), step


def trial(n):
    need(n > 0, "positive factorization")
    result = {}
    i = 2
    while i * i <= n:
        if n % i == 0:
            while n % i == 0:
                n //= i
                result[i] = result.get(i, 0) + 1
        i += 1
    if n > 1:
        result[n] = 1
    return result


def allowed(v, W, q):
    if q != 2:
        E, T = coeffs(v, W)
        return bool(E % q or T % q)
    for Z in (W, sub(W, v, -1)):
        if all(x % 2 for x in Z) and (prod(Z[3:]) - prod(Z[:3])) % 4 == 2:
            return True
    return False


def balls(v, D, q, depth, first=False):
    """One free local digit in (t,1), and t=0 mod q in (1,t)."""

    def visit(polys, left, infinity):
        # Remove prime content of the polynomial, including nonleading terms.
        while all(x % q == 0 for row in polys for x in row):
            polys = tuple(tuple(x // q for x in row) for row in polys)
        need(left > 0, "valuation exceeds minor bound")
        count = 0
        for t in range(1 if infinity else q):
            W = tuple((a * t + b) * t + c for a, b, c in polys)
            if any(w % q for w in W):
                if q == 2:
                    need(left >= 2, "second bit needed")
                    for z in (t, t + 2):
                        if allowed(v, tuple((a * z + b) * z + c for a, b, c in polys), 2):
                            count += 2 ** (left - 2)
                elif allowed(v, W, q):
                    count += q ** (left - 1)
            else:
                child = tuple((q * q * a, q * (2 * t * a + b), w) for (a, b, c), w in zip(polys, W))
                count += visit(child, left - 1, False)
            if first and count:
                return count
        return count

    return [visit(D, depth, False), visit(tuple(r[::-1] for r in D), depth, True)]


def reflection_decision(v):
    u, D, g = reflected(v)
    a, b = v[:3], v[3:]
    C = ip(dual(a), dual(a)) - ip(dual(b), dual(b))
    for q in trial(abs(2 * prod(a) * C)):
        depth, t = 1 + int(q == 2), g
        while t % q == 0:
            t //= q
            depth += 1
        if not sum(balls(v, D, q, depth, True)):
            return q
    return None


def pairs120(limit=120):
    """Third coordinate outermost, with every equality retained."""
    table = defaultdict(list)
    for k in range(1, limit + 1):
        for j in range(k, 0, -1):
            for i in range(j, 0, -1):
                key = (i * j * k, i * i + j * j + k * k)
                for other in table[key]:
                    if gcd(i, j, k, *other) == 1:
                        a, b = sorted((other, (i, j, k)))
                        yield a + b
                table[key].append((i, j, k))


def identity(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def short_pair(x, y):
    while True:
        if ip(y, y) < ip(x, x):
            x, y = y, x
        if abs(2 * ip(x, y)) <= ip(x, x):
            return x, y
        y = sub(y, x, round(Q(ip(x, y), ip(x, x))))


def quaternion_data(v, u, basis):
    # Compute q a q-bar by multiplying its matrix. Interpolate the mixed column
    # at (1,-1). Neither the seed nor a file of conics is a search input.
    a, b = v[:3], v[3:]

    def vertex(q):
        w, x, y, z = q
        M = (
            (w * w + x * x - y * y - z * z, 2 * (x * y - z * w), 2 * (x * z + y * w)),
            (2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)),
            (2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z),
        )
        n = ip(q, q)
        need(tuple(ip(row, a) for row in M) == times(b, n), "quaternion action")
        f = sub(tuple(ip(col, dual(b)) for col in zip(*M)), dual(a), n)
        X = tuple(a[i - 2] * f[i - 1] - a[i - 1] * f[i - 2] for i in range(3))
        Y = tuple(ip(row, X) // n for row in M)
        need(tuple(ip(row, X) for row in M) == times(Y, n), "rotation denominators")
        return sub(X + Y, v, ip(X + Y, u))

    q1, q2 = basis
    left, right = vertex(q1), vertex(q2)
    middle = sub(sub(left, right, -1), vertex(sub(q1, q2)))
    g = gcd(*left, *middle, *right)
    D = tuple(tuple(i // g for i in r) for r in zip(left, middle, right))
    delta = index(D)
    need(delta and ip(u, v) == 1, "conic rank or slice")
    return D, delta


def conic_for_cost(v):
    a, b = v[:3], v[3:]
    I, J, K = sub(a, b, -1)
    x, y, z = sub(a, b)
    cols = identity(4)
    for row in ((x, 0, K, -J), (y, -K, 0, I), (z, J, -I, 0), (0, x, y, z)):
        _, cols = annihilate(cols, row)
    u, _ = annihilate(identity(6), v)
    return quaternion_data(v, u, short_pair(*cols))


def projective_cover(D, q, h):
    """Cover primitive vectors with q^h dividing all components.
    Each result (a,b,m) means m | a*r+b*s on the whole lattice."""

    def descend(rows, depth, rev, c, t, infinity=False):
        while depth and all(x % q == 0 for row in rows for x in row):
            rows = tuple(tuple(x // q for x in row) for row in rows)
            depth -= 1
        if not depth:
            yield (-c, 1, t) if rev else (1, -c, t)
            return
        for d in range(1 if infinity else q):
            child = []
            for a, b, k in rows:
                u = (a * d + b) * d + k
                if u % q:
                    break
                child.append((q * a, 2 * d * a + b, u // q))
            else:
                yield from descend(child, depth - 1, rev, c + d * t, t * q)

    if all(x % q**h == 0 for row in D for x in row):
        return [(1, 0, 1)]
    return list(descend(D, h, False, 0, 1)) + list(
        descend(tuple(row[::-1] for row in D), h, True, 0, 1, True)
    )


def congruence_basis(rules):
    L = identity(2)
    for a, b, m in rules:
        p, (t,) = annihilate(L, (a, b))
        need(gcd(ip(p, (a, b)), m) == 1, "overlap of prime powers")
        L = short_pair(t, times(p, m))
    return L


def content_strata(D, delta):
    choices = []
    for q, n in trial(delta).items():
        col = [(1, None)]
        for h in range(1, n + 1):
            rules = projective_cover(D, q, h)
            if not rules:
                break
            col.extend((q**h, t) for t in rules)
        choices.append(col)
    for cells in product(*choices):
        g = prod(x for x, _ in cells)
        yield g, congruence_basis(t for _, t in cells if t is not None)


def box_pairs(L, R, S):
    (a, b), (c, d) = L
    n = abs(a * d - b * c)
    i_max = (abs(d) * R + abs(c) * S) // n
    j_max = (abs(b) * R + abs(a) * S) // n
    for i in range((i_max if j_max else min(1, i_max)) + 1):
        for j in range(-j_max, j_max + 1) if i else range(1, min(1, j_max) + 1):
            r, s = a * i + c * j, b * i + d * j
            if abs(r) <= R and abs(s) <= S and gcd(r, s) == 1:
                yield r, s


def value(D, r, s):
    return tuple((a * r + b * s) * r + c * s * s for a, b, c in D)


def checkable(v, U):
    E, T = coeffs(v, U)
    if any(x % 2 == 0 for x in U) or E % 4 != 2:
        return "parity"
    if not T:
        return "zero_step"
    if gcd(E // 2, T) != 1:
        return "nonprimitive"
    for j in (0, 3):
        for i, k in combinations(range(j, j + 3), 2):
            for f in (-1, 1):
                if v[i] == f * v[k] and U[i] == f * U[k]:
                    return "permanent_collision"
    return "line"


def quad(z):
    return (sum(z),) + tuple(2 * i - sum(z) for i in z)


def both(t):
    return quad(t[:3]) + quad(t[3:])


def cost_rays(v, cap=500):
    D, delta = conic_for_cost(v)
    # A few necessary tests save work. Every hit must pass them.
    a, b = v[:3], v[3:]
    bad = 2 * prod(a) * (ip(dual(a), dual(a)) - ip(dual(b), dual(b)))
    for q in (2, 3, 5, 7, 11, 13, 17, 19):
        if bad % q:
            continue
        d, depth = delta, 1 + int(q == 2)
        while d % q == 0:
            d //= q
            depth += 1
        if not sum(balls(v, D, q, depth, True)):
            return
    N = ip(v, v)
    E = [sub(times(c, N), v, ip(v, c)) for c in zip(*D)]
    G = [[ip(x, y) for x in E] for y in E]
    determinant = det(G)
    need(determinant > 0, "cost conic rank")

    def fourth(i, j):
        return 2 * N * N * cap**2 * (G[i][i] * G[j][j] - G[i][j] ** 2)

    r4, s4 = fourth(1, 2), fourth(0, 1)
    for g, L in content_strata(D, delta):
        R = isqrt(isqrt(r4 * g * g // determinant))
        S = isqrt(isqrt(s4 * g * g // determinant))
        for r, s in box_pairs(L, R, S):
            W = value(D, r, s)
            if gcd(*W) != g:
                continue
            w = primitive(W)
            if N * ip(w, w) - ip(w, v) ** 2 > 2 * N * cap**2:
                continue
            for U in (w, sub(w, v, -1)):
                if checkable(v, U) != "line":
                    continue
                m2, T = coeffs(v, U)
                B = both(sub(times(U, T), v, m2))
                if max(B) - min(B) <= 2 * abs(T) * cap:
                    yield U


def cost_pairs(limit):
    """One odd entry and an unordered even pair, split by the sum of squares."""
    width = 32768
    out = []
    for base in range(0, 3 * limit**2 + 1, width):
        seen = {}
        for i in range(2, limit + 1, 2):
            for j in range(i, limit + 1, 2):
                start = i * i + j * j
                if start >= base + width:
                    break
                lo = 1 + isqrt(base - start - 1) if start < base else 1
                hi = min(isqrt(base + width - 1 - start), limit)
                for k in range(lo + (lo % 2 == 0), hi + 1, 2):
                    key = (i * j * k, start + k * k)
                    for t in seen.get(key, ()):
                        if gcd(i, j, k, *t) == 1:
                            x, y = sorted((tuple(sorted(t)), tuple(sorted((i, j, k)))))
                            out.append(x + y)
                    seen.setdefault(key, []).append((i, j, k))
    return sorted(out, key=lambda v: (max(v), v))


def strings(v):
    return [str(x) for x in v]


def ratio(x):
    return strings((x.numerator, x.denominator))


def integers(row):
    x = tuple(map(int, row))
    same(row, strings(x), "canonical decimal vector")
    return x


def cuts(c, d):
    events = set()
    for i, j in combinations(range(8), 2):
        a, b = c[i] - c[j], d[i] - d[j]
        need(a or b, "coincident lines")
        if b:
            k = Q(-a, b)
            if k.denominator == 1:
                events.add(int(k))
    return sorted(events)


def identity_at(raw, m):
    need(all(x % 2 == i // 4 for i, x in enumerate(raw)), "incorrect parity")
    for j in (1, 2, 3):
        value = sum(x**j for x in raw[4:]) - sum(x**j for x in raw[:4])
        need(value == (6 * m if j == 3 else 0), "moment")


def describe(v, U):
    E, T = coeffs(v, U)
    need(checkable(v, U) == "line" and T % 2 == 0 and E % 4 == 2, "line conditions")
    m = E // 2
    A, B = both(U), both(v)
    c = tuple((a - A[0]) // 2 for a in A)
    d = tuple(b - B[0] for b in B)
    for k in (-5, -2, 3, 7):
        identity_at(sub(c, d, -k), m + k * T)
    need(not set(d[:4]).intersection(d[4:]), "matched line")
    bad = cuts(c, d)
    slopes = sub(times(c, T), d, m)
    R = Q(max(slopes) - min(slopes), abs(T))
    transfers = []
    for sign in (1, -1):
        a = sign * pow(m, -1, abs(T)) % abs(T)
        first = tuple((a * h + sign * j) // T for h, j in zip(slopes, d))
        step = times(slopes, 1 if T > 0 else -1)
        for k in (-4, 0, 1, 6):
            identity_at(sub(first, step, -k), sign * (a + abs(T) * k) ** 2)
        exc = cuts(first, step)
        # One point beyond all real crossings suffices for the offset.
        k = 1 + max(first) - min(first)
        values = sub(first, step, -k)
        height = max(values) - min(values) + (min(values) + int(sign < 0)) % 2
        transfers.append(
            dict(
                sign=sign,
                residue=str(a),
                c=strings(first),
                d=strings(step),
                exceptions=strings(a + abs(T) * i for i in exc),
                offset=ratio(height - R * (a + abs(T) * k)),
            )
        )
    return dict(
        v=strings(v),
        U=strings(U),
        c=strings(c),
        d=strings(d),
        T=str(T),
        m=str(m),
        R=ratio(R),
        ordinary=strings((m % abs(T), -m % abs(T))),
        bad_k=strings(bad),
        bad_targets=strings(m + k * T for k in bad),
        reciprocal=transfers,
    )


def reduced(v, U):
    E, T = coeffs(v, U)
    reverse = 1 if T > 0 else -1
    V = times(v, reverse)
    a = E // 2 % abs(T)
    m = min(a, abs(T) - a)
    pos = []
    for s in (-1, 1):
        k = Q(m - s * E // 2, abs(T))
        if k.denominator == 1:
            pos.append((sub(times(U, s), V, -2 * int(k)), s, int(k)))
    z, h, k = min(pos)
    return describe(V, z), dict(reverse=reverse, start_sign=h, shift=str(k))


def powering(w):
    """Independent calculation in Z[z]/(z^4)."""

    def multiply(x, y):
        return tuple(sum(x[j] * y[i - j] for j in range(i + 1)) for i in range(4))

    total = (0,) * 4
    for t in w:
        need(type(t) is int and t >= 0, "exponent")
        base = (-1, 1, 0, 0)
        power = (1, 0, 0, 0)
        while t:
            if t % 2:
                power = multiply(power, base)
            base = multiply(base, base)
            t //= 2
        total = sub(total, power, -1)
    return total


def specialization(line, p=None, sign=1, reciprocal=False):
    c, d = integers(line["c"]), integers(line["d"])
    T, m = int(line["T"]), int(line["m"])
    if p is None:
        p = m
        while p < 3 or str(p) in line["bad_targets"]:
            p += abs(T)
    n = p if reciprocal else 1
    h = sign - m * p if reciprocal else sign * p - m
    need(h % T == 0 and p > 0 and p % 2, "membership")
    raw = sub(times(c, n), d, -h // T)
    identity_at(raw, sign * p * n)
    shift = -2 * (min(raw) // 2)
    if sign < 0:
        shift = -min(raw) + (1 - min(raw)) % 2
    w = sorted(x + shift for x in raw)
    need(len(w) == len(set(w)) == 8 and w[0] in (0, 1), "normalization")
    need(powering(w) == (0, 0, 0, n * p), "powering")
    if reciprocal:
        need(
            not {i % p for i in w if i % 2}.intersection(i % p for i in w if not i % 2),
            "disjoint residues",
        )
    return dict(
        base=str(p),
        raw_sign=sign,
        mode="reciprocal" if reciprocal else "ordinary",
        target=str(n * p),
        word=strings(w),
        shift=str(shift),
        degree=str(w[-1]),
        weight=8,
        status="verified_word",
    )


def info(v):
    a, b = v[:3], v[3:]
    return dict(
        v=list(v),
        height=max(v),
        norm=sum(i * i for i in b),
        product=prod(b),
        C=ip(dual(a), dual(a)) - ip(dual(b), dual(b)),
        parity=sum(i % 2 for i in b) == 1,
        canonical=dict(order=list(range(6)), flips=[1] * 6, reverse=1, scale=1),
    )


def pencil_value(v, u):
    L = identity(6)
    for row in (u, *reversed(little(v))):
        _, L = annihilate(L, row)
    Q0 = [[polar(x, y) for y in L] for x in L]
    K = det(Q0)
    need(K, "singular pencil")
    for z in (-3, -2, 3, 4):
        matrix = []
        for x in L:
            row = []
            for y in L:
                # coefficient of the cross term of T
                pairs = sub(sub(dual(sub(x[:3], y[:3], -1)), dual(x[:3])), dual(y[:3]))
                other = sub(sub(dual(sub(x[3:], y[3:], -1)), dual(x[3:])), dual(y[3:]))
                row.append(z * polar(x, y) + polar(v, pairs + other))
            matrix.append(row)
        need(
            det(matrix) == K * (z**3 - ip(v[:3], v[:3]) * z + 2 * prod(v[:3])), "pencil determinant"
        )
    return str(K)


def chart_proof(v, D, q, j):
    n = j + 1 + (q == 2)
    L = q**n
    counts = balls(v, D, q, n)
    first = None
    for i, step in enumerate((1, q)):
        if counts[i]:
            for t in range(0, L, step):
                r, s = (1, t) if i else (t, 1)
                w = value(D, r, s)
                while all(x % q == 0 for x in w):
                    w = tuple(x // q for x in w)
                if allowed(v, w, q):
                    first = [r, s]
                    break
            need(first, "chart winner")
            break
    return dict(prime=q, mod=L, sizes=[L, L // q], pass_counts=counts, first=first)


def winner(v, D, charts):
    M = prod(c["mod"] for c in charts)

    def crt(i):
        return (
            sum(c["first"][i] * a * pow(a, -1, c["mod"]) for c in charts for a in [M // c["mod"]])
            % M
        )

    R, S = crt(0), crt(1)
    s = S or M
    f = s
    while gcd(M, f) > 1:
        f //= gcd(M, f)
    r = R + M * ((1 - R) * pow(M, -1, f) % f)
    for i in range(29):
        z = r + i * M * f
        need(gcd(z, s) == 1 and (z % M, s % M) == (R, S), "primitive CRT")
        W = value(D, z, s)
        w = primitive(W)
        for U in (w, sub(w, v, -1)):
            if checkable(v, U) == "line":
                line, trace = reduced(v, U)
                return dict(
                    crt=strings((R, S, M)),
                    parameter=strings((z, s)),
                    content=str(gcd(*W)),
                    transform=trace,
                    line=line,
                    example=specialization(line),
                )
    raise ValueError("no local lift")


def verify_positive(v, row):
    expected = info(v)
    u = integers(row["slice"])
    basis = tuple(map(integers, row["basis"]))
    need(len(u) == 6 and len(basis) == 2 and all(len(q) == 4 for q in basis), "basis shape")
    D, delta = quaternion_data(v, u, basis)
    factors = trial(delta)
    bad = trial(abs(2 * expected["C"] * prod(v[:3])))
    charts = [chart_proof(v, D, q, factors.get(q, 0)) for q in bad]
    expected.update(
        slice=strings(u),
        basis=list(map(strings, basis)),
        D=list(map(strings, D)),
        rank=3,
        delta=str(delta),
        delta_factors=list(factors.items()),
        bad_factors=list(bad.items()),
        pencil=pencil_value(v, u),
        charts=charts,
    )
    fails = [c["prime"] for c in charts if c["first"] is None]
    reflected_fail = reflection_decision(v)
    need(bool(fails) == bool(reflected_fail), "reflection and quaternion decisions disagree")
    if fails:
        expected.update(status="excluded", prime=fails[0])
    else:
        need(expected["parity"], "two-adic parity condition")
        expected.update(status="infinite", witness=winner(v, D, charts))
    same(row, expected, f"positive direction {v}")


def axial(p, q, w):
    g = gcd(p, q)
    if w % g:
        return None
    a, b = p // g, q // g
    j = w // g * pow(a, -1, b) % b
    i = (p * j - w) // q
    for t in (0, 1):
        x, y = i + a * t, j + b * t
        if x % 2 and y % 2:
            return p * x + q * y, 2 * (p * a + q * b)
    return None


def zero_entries(v):
    _, p, q, _, r, s = v
    n = p * p + q * q
    A, B = primitive((r * s, p * q))
    diff = n * (B * B - A * A)
    factors = trial(abs(diff))
    exps = [[q**j for j in range(e + 1)] for q, e in factors.items()]
    counts = Counter()
    lines = []
    for powers in product(*exps):
        for sign in (-1, 1):
            f = sign * prod(powers)
            j = diff // f
            if (j + f) % 2:
                counts["factor_parity"] += 1
                continue
            w, z = (f + j) // 2, (j - f) // 2
            left, right = axial(p, q, w), axial(r, s, z)
            if not left or not right:
                counts["axial"] += 1
                continue
            h, m = left
            k, t = right
            g = gcd(t, m)
            if (k - h) % g:
                counts["axial"] += 1
                continue
            need(lcm(t, m) == 2 * n, "axial lattice")
            d = (h + m * ((k - h) // g * pow(m // g, -1, t // g))) % (2 * n)
            U = (
                A,
                (p * d - q * w) // n,
                (q * d + p * w) // n,
                B,
                (r * d - s * z) // n,
                (s * d + r * z) // n,
            )
            need(not polar(U, U) and not any(ip(U, row) for row in little(v)), "zero line")
            status = checkable(v, U)
            counts[status] += 1
            if f > 0 and status == "line":
                line, trace = reduced(v, U)
                lines.append(
                    dict(factor=f, line=line, transform=trace, example=specialization(line))
                )
    lines.sort(key=lambda t: t["factor"])
    return dict(counts=dict(counts), status="finite" if lines else "no_line", lines=lines)


def zero_table():
    table = defaultdict(list)
    for j in range(1, 121):
        for i in range(j + 1):
            table[i * i + j * j].append((0, i, j))
    out = []
    for rows in table.values():
        for a, b in combinations(sorted(rows), 2):
            v = a + b
            if gcd(*v) != 1:
                continue
            r = info(v)
            if not a[1]:
                r.update(status="two_zeros")
            elif not r["parity"]:
                r.update(status="parity")
            elif not all(i % 2 for i in primitive((a[1] * a[2], b[1] * b[2]))):
                r.update(status="cofactor_parity")
            else:
                r.update(zero_entries(v))
            out.append(r)
    return sorted(out, key=lambda r: (r["height"], r["v"]))


def census(rows):
    out = []
    for h in (41, 42, 80, 120):
        pop = [r for r in rows if r["height"] <= h]
        out.append(
            dict(
                height=h,
                total=len(pop),
                one_odd=sum(r["parity"] for r in pop),
                counts=dict(Counter(r["status"] for r in pop)),
            )
        )
    return out


@cache
def cost_table():
    pairs = cost_pairs(500)
    need(len(pairs) == len(set(pairs)), "repeated direction")
    found = []
    for v in pairs:
        for U in cost_rays(v):
            line, _ = reduced(v, U)
            examples = []
            d = integers(line["d"])
            m, T = int(line["m"]), int(line["T"])
            for reciprocal, sign in product((False, True), (1, -1)):
                r = sign * (pow(m, -1, T) if reciprocal else m) % T
                while True:
                    if r > max(d) - min(d) and trial(r) == {r: 1}:
                        if reciprocal or str(sign * r) not in line["bad_targets"]:
                            break
                    r += T
                examples.append(specialization(line, r, sign, reciprocal))
            found.append(dict(height=max(v), slopes=list(v), line=line, examples=examples))

    def order(row):
        return Q(*integers(row["line"]["R"])), row["slopes"], row["line"]["U"]

    found.sort(key=order)
    need(len({pack(r) for r in found}) == len(found), "duplicate bounded line")
    return dict(
        directions=len(pairs),
        cap=["500", "1"],
        rows=found,
        slope_sha256=hashlib.sha256(pack(pairs)).hexdigest(),
    )


def verify_cost(data):
    same(data, cost_table(), "bounded cost search")


SEED = (7, 30, 36, 9, 20, 42)
START = (-37, -767, -761, -47, -473, -971)


def verify_seed(data, row):
    D = tuple(map(integers, row["D"]))
    need(
        row["slice"] == strings((13, -3, 0, 0, 0, 0)) and row["delta"] == "43680",
        "fixed seed coordinates",
    )
    F, E = integers(data["F"]), integers(data["E"])
    need((len(F), len(E)) == (5, 7), "homogeneous degrees")
    for x in range(-3, 4):

        def at(poly):
            return sum(c * x**i for i, c in enumerate(reversed(poly)))

        same(coeffs(SEED, value(D, x, 1)), (at(E), at(F)), "binary forms")
    matrix = []
    for f in (E, F):
        for i in range(11 - len(f)):
            matrix.append([0] * i + list(f) + [0] * (10 - i - len(f)))
    res = abs(det(matrix))
    need(res == 2**54 * 3**18 * 5**14 * 7**14 * 13**12, "Sylvester determinant")
    W = value(D, -42, 13)
    need(gcd(*W) == 520 and sub(START, SEED, 1820) == primitive(W), "seed projection")
    need(coeffs(SEED, primitive(W)) == (-50633202, 27826), "seed target")
    count = Q(1)
    for c in row["charts"]:
        q, L = c["prime"], c["mod"]
        good = total = 0
        # All pairs, before dividing by the free action of units.
        for r, s in product(range(L), repeat=2):
            if r % q or s % q:
                total += 1
                U = value(D, r, s)
                g = gcd(*U)
                good += allowed(SEED, tuple(x // g for x in U), q)
        need(
            good == sum(c["pass_counts"]) * (L - L // q)
            and total == sum(c["sizes"]) * (L - L // q),
            "primitive local density",
        )
        count *= Q(good, total)
    inc = 520 * 4 * 3 * 5 * 7 * 13
    nextstep = coeffs(SEED, primitive(value(D, inc - 42, 13)))[1]
    need(nextstep % 13913 == 11899 and trial(13913) == {13913: 1}, "escape step")
    same(
        data,
        dict(
            line=describe(SEED, START),
            F=strings(F),
            E=strings(E),
            parameter=["-42", "13"],
            content="520",
            resultant=str(res),
            W_primitive=strings(primitive(W)),
            shift_to_seed="910",
            increment=str(inc),
            joint_mod=str(inc * 2551),
            next_step_mod_13913=str(nextstep % 13913),
            parameter_mass=ratio(count),
        ),
        "seed",
    )


def pulled(c, scale):
    out = []
    for B in (c[:4], c[4:]):
        for x in B[1:]:
            a = 2 * (B[0] + x) - sum(B)
            need(a % (2 * scale) == 0, "historical centering")
            out.append(a // (2 * scale))
    return tuple(out)


def legacy_trace(old, zero):
    expected = {(tuple(r["v"]), entry["factor"]) for r in zero for entry in r.get("lines", ())}
    seen = Counter()
    traces = []
    for i, rec in enumerate(old["lines"]):
        c, d = integers(rec["c"]), integers(rec["d"])
        for k in (-6, 0, 1, 3):
            identity_at(sub(c, d, -k), int(rec["a"]) + k * int(rec["T"]))
        if sorted(d[:4]) == sorted(d[4:]):
            traces.append(dict(index=i, matched=True))
            continue
        U, v = pulled(c, 1), pulled(d, 2)
        need(prod(v[:3]) == prod(v[3:]) == 0 and gcd(*v) == 1, "old slope products")
        parts = sorted(
            (sorted(range(j, j + 3), key=lambda l: abs(v[l])) for j in (0, 3)),
            key=lambda p: [abs(v[l]) for l in p],
        )
        order = sum(parts, [])
        V = tuple(abs(v[l]) for l in order)
        flips = [-1 if v[l] < 0 else 1 for l in order]
        for j in (0, 3):
            flips[j] = flips[j + 1] * flips[j + 2]
        W = tuple(f * U[l] for f, l in zip(flips, order))
        w, z = [det((V[j + 1 : j + 3], W[j + 1 : j + 3])) for j in (0, 3)]
        f = abs(w - z)
        traces.append(
            dict(
                index=i,
                matched=False,
                v=list(V),
                transformed=strings(W),
                trace=dict(order=order, scale=1, reverse=1, flips=flips),
                transverse=[w, z],
                factor=f,
            )
        )
        seen[(V, f)] += 1
    need(
        set(seen) == expected and len(seen) == 30 and sorted(seen.values()) == [1] * 29 + [2],
        "old equivalence classes",
    )
    return traces


def phi(n):
    for p in trial(n):
        n -= n // p
    return n


def verify_coverage(data, zero, old):
    # Work in the inverse coordinate. Only one pair of unequal periods
    # shares odd factors, so its overlap needs exactly one subtraction.
    units = defaultdict(set)
    for rec in old["lines"]:
        m, T = int(rec["a"]), int(rec["T"])
        need(gcd(m, T) == 1 and T % 4 == 2, "reduced old period")
        units[T].update((m % T, -m % T))
    common = [(s, t) for s, t in combinations(units, 2) if gcd(s, t) > 2]
    need(len(common) == 1, "old period overlap structure")
    s, t = common[0]
    overlap = sum((a - b) % gcd(s, t) == 0 for a, b in product(units[s], units[t]))
    pair = Q(len(units[s]), phi(s)) + Q(len(units[t]), phi(t)) - Q(overlap, phi(lcm(s, t)))
    miss = (1 - pair) * prod(1 - Q(len(units[n]), phi(n)) for n in units if n not in (s, t))
    M = lcm(*units)
    need(
        M == int(old["period"]) and gcd(M, 27826) == 2 and ratio(1 - miss) == old["total"],
        "old mass or modulus",
    )
    for p in (1, 213329):
        need(all(p * a % n != 1 for n in units for a in units[n]), "old gap")
    gain = miss * Q(2, phi(27826))
    same(
        data,
        dict(
            period=str(M),
            before=ratio(1 - miss),
            after=ratio(1 - miss + gain),
            gain=ratio(gain),
            miss="1",
            common=2,
            old_classes=sum(map(len, units.values())),
            trace=legacy_trace(old, zero),
        ),
        "exact catalogue comparison",
    )


def verify_cases(data):
    primes = (530591227, 50593, 213329, 621451)
    need(all(trial(p) == {p: 1} for p in primes), "example primality")
    line = describe(SEED, START)
    answers = [
        dict(source="seed", **specialization(line, p, (-1) ** i, i >= 2))
        for i, p in enumerate(primes)
    ]
    c = (0, 88, 30, 36, 89, 7, 41, 17)
    d = (0, 118, 76, 42, 112, 6, 90, 28)
    p = primes[0]
    square = specialization(describe(pulled(d, 2), pulled(c, 1)), p, 1, True)
    answers.append(dict(source="4003", **square))
    need(int(answers[0]["degree"]) ** 4 < p**3 and int(square["degree"]) < 33 * p, "joint costs")
    same(data, answers, "direct examples")


def no_duplicates(pairs):
    out = {}
    for k, v in pairs:
        need(k not in out, "duplicate JSON key")
        out[k] = v
    return out


def read(path):
    raw = path.read_bytes()
    obj = json.loads(raw, object_pairs_hook=no_duplicates)
    need(pack(obj) == raw, "noncanonical JSON")
    return obj


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def envelope(path):
    files = {"cases.json", "seed.json", "coverage.json", "cost.json", "positive.json", "zero.json"}
    need(path.name == "manifest.json" and not path.parent.is_symlink(), "manifest location")
    entries = list(path.parent.iterdir())
    need(
        {p.name for p in entries} == files | {path.name}
        and all(p.is_file() and not p.is_symlink() for p in entries),
        "undeclared or missing files",
    )
    source = {
        p.relative_to(HERE.parent).as_posix(): digest(p)
        for p in [*HERE.glob("*.py"), OLD / "catalogue.json", OLD / "manifest.json"]
    }
    need(
        source["cycle4/results/manifest.json"]
        == "c8a4c1325eb0f2b4cd84a6f51a5cf2ca47f62c8bf273f6f80c0002570b32466e"
        and source["cycle4/results/catalogue.json"]
        == "07c69dfc47c72a33e4bb031a99cdc00823eaa35ffd6e58b92a715e77fe1e4621",
        "old pins",
    )
    same(
        read(path),
        dict(
            schema=1,
            baseline="57cb6971ae1b256da3cd6bde85221519cae5c692",
            files={name: digest(path.parent / name) for name in files},
            source=source,
        ),
        "manifest or hashes",
    )
    return {f[:-5]: read(path.parent / f) for f in files}


def audit(data):
    positive = data["positive"]
    pairs = sorted(pairs120(), key=lambda v: (max(v), v))
    same([r["v"] for r in positive["rows"]], pairs, "direction IDs")
    for v, row in zip(pairs, positive["rows"], strict=True):
        verify_positive(v, row)
    same(positive, dict(rows=positive["rows"], counts=census(positive["rows"])), "positive census")
    verify_seed(data["seed"], positive["rows"][pairs.index(SEED)])
    verify_cases(data["cases"])
    zero = zero_table()
    same(data["zero"], dict(rows=zero, counts=census(zero)), "zero directions")
    verify_coverage(data["coverage"], zero, read(OLD / "catalogue.json"))
    verify_cost(data["cost"])
    return f"{len(pairs)} positive, {len(zero)} zero, {data['cost']['directions']} cost directions"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--full", action="store_true", help="full verification is always enabled")
    parser.add_argument("--compare", type=Path, help="second result directory")
    args = parser.parse_args()
    try:
        data = envelope(args.manifest)
        if args.compare:
            other = args.compare / "manifest.json"
            envelope(other)
            need(args.manifest.read_bytes() == other.read_bytes(), "different replays")
        print("PASS", audit(data), digest(args.manifest))
    except (ValueError, TypeError, KeyError, IndexError, ArithmeticError, OSError) as exc:
        sys.exit(f"incomplete or invalid evidence ({exc})")


if __name__ == "__main__":
    main()
