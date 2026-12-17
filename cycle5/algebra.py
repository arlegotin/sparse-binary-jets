"""Integer lattice operations in dimensions at most six. Bases are columns."""

from itertools import combinations
from math import gcd, prod


def require(ok, message):
    if not ok:
        raise ValueError(message)


class Incomplete(Exception):
    """A work limit stopped enumeration. No obstruction is implied."""


def div(x, y):
    require(y != 0 and x % y == 0, "nonintegral quotient")
    return x // y


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def cross(a, b):
    x, y, z = a
    p, q, r = b
    return y * r - z * q, z * p - x * r, x * q - y * p


def cof(a):
    x, y, z = a
    return y * z, x * z, x * y


def scale(c, v):
    return tuple(c * x for x in v)


def add(v, w, k=1):
    return tuple(x + k * y for x, y in zip(v, w, strict=True))


def unit(v):
    g = gcd(*v)
    require(g, "zero vector")
    return tuple(x // g for x in v)


def determinant(a, b, c):
    return dot(a, cross(b, c))


def minors(rows):
    return gcd(*(determinant(*t) for t in combinations(rows, 3)))


def signed(v):
    return v[:3] + scale(-1, v[3:])


def eqs(v):
    return signed(v), cof(v[:3]) + scale(-1, cof(v[3:]))


def coeff(v, U):
    """Return twice the base target and the signed step."""
    x, y = U[:3], U[3:]
    return prod(y) - prod(x), dot(v[3:], cof(y)) - dot(v[:3], cof(x))


def bezout(a, b):
    r, s, t, u = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q * b
        r, s, t, u = t, u, r - q * t, s - q * u
    return (-a, -r, -s) if a < 0 else (a, r, s)


def identities(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def eliminate(cols, row):
    """Integer column operations send the row to (gcd,0,...,0)."""
    cols = list(cols)
    a = dot(row, cols[0])
    for i in range(1, len(cols)):
        b = dot(row, cols[i])
        if not b:
            continue
        g, r, s = bezout(a, b)
        x, y = cols[0], cols[i]
        cols[0] = add(scale(r, x), y, s)
        cols[i] = add(scale(a // g, y), x, -b // g)
        a = g
    if a < 0:
        a, cols[0] = -a, scale(-1, cols[0])
    return a, cols


def kernel(rows):
    cols = identities(len(rows[0]))
    for row in rows:
        g, cols = eliminate(cols, row)
        if g:
            cols = cols[1:]
    return cols


def slice_row(v):
    g, cols = eliminate(identities(6), v)
    require(g == 1, "nonprimitive direction")
    return cols[0]


def metric(v):
    n = dot(v, v)

    def inner(x, y):
        return n * dot(x, y) - dot(x, v) * dot(y, v)

    return inner


def nearest(n, d):
    return (2 * n + d) // (2 * d)


def reduce_basis(cols, inner=dot):
    """Shorten by unimodular operations. Exact size reduction in rank 2 or 3."""
    cols = sorted(cols, key=lambda v: inner(v, v))
    require(len(cols) in (2, 3), "basis rank")
    i = 1
    while i < len(cols):
        a, b = cols[:2]
        A, B, C = inner(a, a), inner(a, b), inner(b, b)
        if i == 1:
            cols[1] = add(b, a, -nearest(B, A))
            swap = 4 * inner(cols[1], cols[1]) < 3 * A
        else:
            c = cols[2]
            k = nearest(A * inner(c, b) - B * inner(c, a), A * C - B * B)
            c = add(c, b, -k)
            c = add(c, a, -nearest(inner(c, a), A))
            cols[2] = c
            swap = 4 * (A * inner(c, c) - inner(c, a) ** 2) < 3 * (A * C - B * B)
        if swap:
            cols[i - 1], cols[i] = cols[i], cols[i - 1]
            i = max(i - 1, 1)
        else:
            i += 1
    return tuple(cols)


def lattice(v):
    u = slice_row(v)
    L = reduce_basis(kernel((*eqs(v), u)), metric(v))
    require(len(L) == 3 and minors(tuple(zip(*L))) == 1, "saturated slice")
    return u, L


def form(v, U, V, z):
    """Polar matrix for z Q0 + 2 Q1."""
    t = coeff(v, add(U, V))[1] - coeff(v, U)[1] - coeff(v, V)[1]
    return z * dot(signed(U), V) - t


def pencil(v, L):
    a, b = v[:3], v[3:]
    norm, P = dot(a, a), prod(a)
    k = determinant(*(tuple(dot(signed(x), y) for y in L) for x in L))
    require(k and norm**3 > 27 * P**2, "singular conic or pencil")
    for z in (-1, 0, 1, 2):
        matrix = [tuple(form(v, x, y, z) for x in L) for y in L]
        require(determinant(*matrix) == k * (z**3 - norm * z + 2 * P), "pencil identity")
    return k


def rotation(q, x, inv=False):
    """Vector part of q*x*conjugate(q), or the transpose map."""
    t, v = q[0], q[1:]
    if inv:
        t = -t
    return add(add(scale(t * t - dot(v, v), x), v, 2 * dot(v, x)), cross(v, x), 2 * t)


def quaternions(v):
    a, b = v[:3], v[3:]
    i, j, k = add(a, b)
    x, y, z = add(a, b, -1)
    return reduce_basis(kernel(((0, x, y, z), (x, 0, k, -j), (y, -k, 0, i), (z, j, -i, 0))))


def conic(v, basis=None, u=None):
    """Return slice, quaternion basis, vector quadratic rows and maximal minor gcd."""
    a, b = v[:3], v[3:]
    if u is None:
        u = slice_row(v)
    require(dot(v, u) == 1, "slice")
    if basis is None:
        basis = quaternions(v)
    q, r = basis

    def point(h):
        n = dot(h, h)
        require(rotation(h, a) == scale(n, b), "rotation")
        left = cross(a, add(rotation(h, cof(b), True), cof(a), -n))
        right = cross(b, add(scale(n, cof(b)), rotation(h, cof(a)), -1))
        Z = left + right
        return add(Z, v, -dot(u, Z))

    A, C = point(q), point(r)
    B = add(point(add(q, r)), add(A, C), -1)
    g = gcd(*A, *B, *C)
    require(g, "zero coefficient matrix")
    D = tuple(tuple(x // g for x in row) for row in zip(A, B, C))
    delta = minors(D)
    require(delta, "rank deficient conic")
    for t in (-2, -1, 0, 1, 2):
        W = evaluate(D, t, 1)
        require(
            not any(dot(row, W) for row in (*eqs(v), u)) and not dot(W, signed(W)),
            "conic equations",
        )
    return u, basis, D, delta


def evaluate(D, r, s):
    p, t, q = r * r, r * s, s * s
    return tuple(a * p + b * t + c * q for a, b, c in D)


def factor(n, limit=2_000_000):
    require(n > 0, "positive factorization")
    d = 2
    out = {}
    while d * d <= n:
        if d > limit:
            raise Incomplete("trial-division limit")
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out[n] = 1
    return out


def divisors(n):
    out = [1]
    for q, e in factor(abs(n)).items():
        out += [i * q**j for i in out for j in range(1, e + 1)]
    return sorted(out)
