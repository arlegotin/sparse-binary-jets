"""Small exact prefix oracle. Explicit supports serve as backpointers."""
from .core import dimension, integer, jet


def prefixes(n, degree, exact=True):
    zero = (0,) * dimension(n)
    states = {(zero, 0) if exact else zero: ()}
    yield states
    for k in range(integer(degree)+1):
        add = jet((k,), n)
        new = states.copy()
        for key, s in states.items():
            z = key[0] if exact else key
            value = tuple(x+y for x, y in zip(z, add))
            dest = (value, len(s)+1) if exact else value
            if dest not in new or len(s)+1 < len(new[dest]):
                new[dest] = s + (k,)
        states = new
        yield states


def frontier(target, degree):
    best = degree + 2
    for states in prefixes(len(target), degree):
        weights = [w for z, w in states if z == target and w < best]
        if weights:
            best = min(weights)
            yield states[target, best]
