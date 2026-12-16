"""Integer consequences only, assuming the period-ring hypotheses in docs/cost.md."""
from .core import dimension, integer, jet, word


def valuation(x, p):
    if not x:
        raise ValueError("finite valuation requires a nonzero integer")
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return v


def costs(s, n, p):
    if integer(p) < 2:
        raise ValueError("expected prime p")
    s = word(s)
    full = max(s, default=0)
    z = jet(s, dimension(n))
    truncated = max([0]+[j-valuation(a,p) for j,a in enumerate(z) if a])
    return full, truncated
