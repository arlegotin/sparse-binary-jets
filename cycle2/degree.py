"""Larger divisor budget for C2.6. Separate from the measured menus."""
from math import isqrt
from .split import _grid, integer


def degree_search(m):
    n = abs(integer(m))
    root = isqrt(n)
    base = root if root*root==n else n
    return _grid(m,"degree",n.bit_length(),isqrt(base))
