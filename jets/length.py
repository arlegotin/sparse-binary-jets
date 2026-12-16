"""Integer Chebyshev selection and exact triangular repairs."""
from .core import append, dimension, integer, jet, product, word
from .construct import checked, constants, pure
from math import factorial


def last_true(test):
    lo, hi = 0, 1
    while test(hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if test(mid):
            lo = mid
        else:
            hi = mid
    return lo


def scale_power(r, m):
    return 2*4**dimension(r)*factorial(r)*abs(integer(m))


def c(j, n):
    return n*(2*n+1)**j*3**(j*(j-1)//2)


def greedy(j, m):
    if not j:
        return constants(m)
    left = abs(m)
    s = ()
    while left >= c(j, 1):
        n = last_true(lambda x: c(j, x) <= left)
        steps = [(2*n+1)*3**i for i in range(j)]
        block = [k+2*i for k in product(steps) for i in range(n)]
        s = append(s, block, m < 0)
        left -= c(j, n)
    if left:
        s = append(s, pure(j, left), m < 0)
    return checked(s, (0,)*j+(m,))


def chebyshev(r, k, d):
    a = 2*(2*k-d)
    u, v = 1, a
    for _ in range(r):
        u, v = v, a*v - d*d*u
    return u


def sharp(r, m, repair=greedy):
    p = scale_power(r, m)
    d = last_true(lambda x: x**(r+1) <= p) if m else -1
    s = tuple(k for k in range(d+1) if m*(-1)**((k-r)%2)*chebyshev(r,k,d) > 0)
    target = (0,)*r+(m,)
    errors = tuple(x-y for x, y in zip(target, jet(s, r+1)))
    repairs = []
    initial = end = max(s, default=-1)
    for j in range(r+1):
        error = target[j]-jet(s, j+1)[j]
        if error:
            block = repair(j, error)
            s = append(s, block, 0, end)
            length = s[-1]-end
            end = s[-1]
        else:
            length = 0
        repairs.append(dict(error=str(error), length=length))
    return checked(s, target), dict(grid=str(d), initial_degree=str(initial), errors=list(map(str, errors)),
                                    repairs=repairs)


def linear_optimum(m):
    """Minimum degree, all weights. Realize every allowed pair of subset sums."""
    if integer(m) == 0:
        return ()

    def maximum(d):
        # Number of low positions, high positions and difference of parity offsets.
        ne, no = d//2+1, (d+1)//2
        a, b, delta = (ne, no, 1) if m > 0 else (no, ne, -1)
        # Concave h*(2*b+delta-2*h), h has prescribed parity.
        peak = (2*b+delta)//4
        for h in range(max(1, peak-2), min(a,b,peak+2)+1):
            if (h-m) % 2 == 0 and h*(2*b+delta-2*h) >= abs(m):
                return h
        return 0

    d = last_true(lambda x: not maximum(x))+1
    h = maximum(d)
    low = tuple(2*i+int(m < 0) for i in range(h))
    q, rem = divmod((abs(m)-h*(1 if m > 0 else -1))//2, h)
    high = tuple(2*(i+q+(i >= h-rem))+int(m > 0) for i in range(h))
    return checked(low+high, (0,m))


def compact(j, m):
    """Smaller repair blocks with signed overshoot allowed, orders 0 to 3."""
    if not j:
        return constants(m)
    if j == 1:
        return linear_optimum(m)
    if j not in (2,3):
        raise ValueError("compact repairs support orders through three")

    def steps(n):
        return (2*n-1, 4*n-1, 8*n-3)[:j]

    def amount(n):
        a,b,*tail = steps(n)
        return a*b*n*(tail[0] if tail else 1)

    s = ()
    left = m
    while abs(left) >= amount(1):
        n = last_true(lambda x: amount(x) <= abs(left))
        if amount(n+1)-abs(left) < abs(left)-amount(n):
            n += 1
        block = [t+2*i for t in product(steps(n)) for i in range(n)]
        s = append(s, block, left < 0)
        left -= amount(n)*(1 if left>0 else -1)
    if left:
        s = append(s, pure(j, left))
    return checked(s, (0,)*j+(m,))
