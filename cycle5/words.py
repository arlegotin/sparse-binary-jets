"""Signed primitive lines, exact exceptions and concrete sparse words."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from .algebra import add, coeff, div, dot, eqs, require, scale, signed


def H(z):
    x, y, z = z
    return (x + y + z, x - y - z, -x + y - z, -x - y + z)


def offsets(v):
    return H(v[:3]) + H(v[3:])


def encode_fraction(q):
    return [str(q.numerator), str(q.denominator)]


def numbers(v):
    return list(map(str, v))


def moments(raw):
    require(
        len(raw) == 8 and all(type(x) is int and x % 2 == i // 4 for i, x in enumerate(raw)),
        "raw quartet parity",
    )
    return tuple(sum(t**i for t in raw[4:]) - sum(t**i for t in raw[:4]) for i in range(1, 4))


def check(word, m):
    require(
        type(m) is int
        and len(word) == 8
        and all(type(x) is int and x >= 0 for x in word)
        and all(a < b for a, b in zip(word, word[1:])),
        "strict sparse support",
    )
    jet = tuple(sum((1 - 2 * ((t - j) % 2)) * comb(t, j) for t in word) for j in range(4))
    require(jet == (0, 0, 0, m), "signed Taylor data")


def collisions(c, d):
    bad = set()
    for i, j in combinations(range(8), 2):
        a, b = c[i] - c[j], d[j] - d[i]
        require(a or b, "permanent collision")
        if b and a % b == 0:
            bad.add(a // b)
    return tuple(sorted(bad))


def raw_lines(v, U):
    A, B = offsets(U), offsets(v)
    return tuple(div(i - A[0], 2) for i in A), tuple(i - B[0] for i in B)


def valid(v, U):
    """Report the earliest rejection of an integral conic lift."""
    require(not dot(U, signed(U)) and all(dot(U, w) == 0 for w in eqs(v)), "off conic")
    E, T = coeff(v, U)
    if not all(i % 2 for i in U) or E % 4 != 2:
        return "parity"
    if not T:
        return "zero_step"
    if gcd(E // 2, T) != 1:
        return "nonprimitive"
    if len(set(zip(offsets(v), offsets(U)))) < 8:
        return "permanent_collision"
    return "line"


def lift(v, w):
    i = next(i for i, j in enumerate(v) if j % 2)
    return add(w, v, (1 - w[i]) % 2)


def price(v, U):
    E, T = coeff(v, U)
    A = offsets(add(scale(T, U), v, -E))
    return Fraction(max(A) - min(A), 2 * abs(T))


@dataclass(frozen=True)
class Line:
    U: tuple
    v: tuple

    def __post_init__(self):
        require(
            len(self.U) == len(self.v) == 6 and all(type(i) is int for i in self.U + self.v),
            "integer line data",
        )
        from .directions import canonical

        require(canonical(self.v)[1]["scale"] == 1, "slope gcd")
        require(valid(self.v, self.U) == "line", "invalid primitive line")
        m, T = self.target()
        c, d = self.arrays()
        require(T % 2 == 0 and all(i % 2 == 0 for i in d), "step parity")
        for k in (-1, 0, 1, 2):
            require(moments(add(c, d, k)) == (0, 0, 6 * (m + T * k)), "affine identity")

    def arrays(self):
        return raw_lines(self.v, self.U)

    def target(self):
        E, T = coeff(self.v, self.U)
        return div(E, 2), T

    def raw(self, p, s, reciprocal):
        require(
            type(p) is int
            and p > 0
            and p % 2
            and type(s) is int
            and s in (-1, 1)
            and type(reciprocal) is bool,
            "odd input, sign and mode",
        )
        m, T = self.target()
        c, d = self.arrays()
        if reciprocal:
            return add(scale(p, c), d, div(s - p * m, T))
        return add(c, d, div(s * p - m, T))

    def specialize(self, p, s=1, reciprocal=False, target_sign=1):
        require(type(target_sign) is int and target_sign in (-1, 1), "target sign")
        raw = self.raw(p, s, reciprocal)
        M = p * p if reciprocal else p
        require(moments(raw) == (0, 0, 6 * s * M) and len(set(raw)) == 8, "collision or moments")
        h = -min(raw)
        h += (int(s != target_sign) - h) % 2
        W = sorted(x + h for x in raw)
        check(W, target_sign * M)
        return dict(
            base=str(p),
            raw_sign=s,
            mode="reciprocal" if reciprocal else "ordinary",
            target=str(target_sign * M),
            word=numbers(W),
            shift=str(h),
            degree=str(W[-1]),
            weight=8,
            status="verified_word",
        )

    def transfer(self, s):
        """Raw p=a+|T|j, with positive normalized target. Keep the exact offset."""
        m, T = self.target()
        a = s * pow(m, -1, abs(T)) % abs(T)
        first = self.raw(a, s, True)
        step = add(self.raw(a + abs(T), s, True), first, -1)
        require(all(i % 2 == 0 for i in step), "reciprocal parity")
        for k in (0, 1, 2, 3):
            require(
                moments(add(first, step, k)) == (0, 0, 6 * s * (a + k * abs(T)) ** 2),
                "reciprocal identity",
            )
        bad = numbers(a + abs(T) * i for i in collisions(first, step))
        lo, hi = min(zip(step, first)), max(zip(step, first))
        R = Fraction(hi[0] - lo[0], abs(T))
        offset = hi[1] - lo[1] + (lo[1] + int(s < 0)) % 2 - R * a
        require(R == price(self.v, self.U), "limiting span")
        return dict(
            sign=s,
            residue=str(a),
            c=numbers(first),
            d=numbers(step),
            exceptions=bad,
            offset=encode_fraction(offset),
        )

    def record(self):
        m, T = self.target()
        c, d = self.arrays()
        bad = collisions(c, d)
        return dict(
            U=numbers(self.U),
            v=numbers(self.v),
            m=str(m),
            T=str(T),
            c=numbers(c),
            d=numbers(d),
            R=encode_fraction(price(self.v, self.U)),
            bad_k=numbers(bad),
            bad_targets=numbers(m + i * T for i in bad),
            ordinary=numbers(s * m % abs(T) for s in (1, -1)),
            reciprocal=[self.transfer(s) for s in (1, -1)],
        )


def normal(v, U):
    """Fix step sign, centered positive residue, then break a possible tie by U."""
    E, T = coeff(v, U)
    V = scale(1 if T > 0 else -1, v)
    candidates = []
    for h in (1, -1):
        k, m = divmod(h * div(E, 2), abs(T))
        Z = add(scale(h, U), V, -2 * k)
        candidates.append((m, Z, h, -k))
    _, Z, h, k = min(candidates)
    return Line(Z, V), dict(reverse=1 if T > 0 else -1, start_sign=h, shift=str(k))


def sample(line):
    m, T = line.target()
    bad = set(collisions(*line.arrays()))
    k = 0
    while k in bad or m + T * k < 3:
        k += 1 if T > 0 else -1
    return line.specialize(m + k * T)
