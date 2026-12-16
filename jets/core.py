"""Exact Taylor coordinates, public binary words and internal Laurent series."""
from dataclasses import dataclass
from math import comb
import re


def integer(x):
    if type(x) is not int:
        raise ValueError("expected an integer")
    return x


def decimal(s):
    if type(s) is not str or not re.fullmatch(r"0|-?[1-9][0-9]*", s):
        raise ValueError("expected canonical decimal")
    return int(s)


def word(s):
    values = tuple(integer(k) for k in s)
    if any(k < 0 for k in values) or len(set(values)) != len(values):
        raise ValueError("negative or repeated position")
    return tuple(sorted(values))


def dimension(n):
    if integer(n) < 1:
        raise ValueError("empty jet")
    return n


def jet(s, n=4):
    total = [0] * dimension(n)
    for k in word(s):
        sign = 1 - 2 * (k % 2)
        for j in range(min(n, k + 1)):
            total[j] += sign * comb(k, j)
            sign = -sign
    return tuple(total)


def multiply(a, b):
    return tuple(sum(a[i] * b[j-i] for i in range(j+1)) for j in range(len(a)))


def powers(s, n=4):
    """Independent truncated powering, caching only powers of two."""
    one = (1,) + (0,) * (dimension(n)-1)
    squares = [(-1, 1)[:n] + (0,) * max(n-2, 0)]
    total = (0,) * n
    for k in word(s):
        term = one
        while k:
            i = (k & -k).bit_length() - 1
            while len(squares) <= i:
                squares.append(multiply(squares[-1], squares[-1]))
            term = multiply(term, squares[i])
            k &= k - 1
        total = tuple(x+y for x, y in zip(total, term))
    return total


def horner(s, n=4):
    digits = set(word(s))
    z = [0] * dimension(n)
    for k in range(max(digits, default=-1), -1, -1):
        for j in range(n-1, 0, -1):
            z[j] = z[j-1] - z[j]
        z[0] = (k in digits) - z[0]
    return tuple(z)


def residue(target):
    dimension(len(target))
    return sum(integer(x) << j for j, x in enumerate(target)) % (1 << len(target))


def signed_binomial(k, j):
    b = comb(k, j) if k >= 0 else (-1)**j * comb(j-k-1, j)
    return -b if (k-j) % 2 else b


def shift_jet(target, k):
    return multiply(tuple(signed_binomial(integer(k), j) for j in range(len(target))), target)


@dataclass(frozen=True)
class Laurent:
    positions: tuple

    def __post_init__(self):
        s = tuple(sorted(integer(k) for k in self.positions))
        if len(set(s)) != len(s):
            raise ValueError("repeated Laurent position")
        object.__setattr__(self, "positions", s)

    def series(self, n):
        return tuple(sum(signed_binomial(k, j) for k in self.positions)
                     for j in range(dimension(n)))

    def public(self):
        gap = max(0, -min(self.positions, default=0))
        return word(k + gap + gap % 2 for k in self.positions)


def product(steps):
    s = (0,)
    for h in steps:
        if integer(h) < 1 or h % 2 == 0:
            raise ValueError("positive odd steps required")
        s = word(s + tuple(k+h for k in s))
    return s


def append(s, block, parity=0, cutoff=-1):
    start = max(max(s, default=-1), cutoff) + 1
    start += (parity-start) % 2
    return word(tuple(s) + tuple(start+k for k in block))
