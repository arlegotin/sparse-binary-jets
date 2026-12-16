"""Existence algorithms. Degree is deliberately free here."""
from itertools import combinations_with_replacement
from math import comb, prod

from .core import append, dimension, integer, jet, product, residue, word

UNIT = (0, 1, 137, 142, 234, 251, 257, 270)
LOWER = (0, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 15, 16, 27,
         257, 258, 281, 282, 293, 294, 474, 475)


def obstruction():
    # Generate the order-three binomial columns by Pascal addition.
    rows = [(1, 0, 0, 0)]
    for _ in range(81):
        a, b, c, d = rows[-1]
        rows.append((a, a+b, b+c, c+d))
    if any(v % 27 for v in rows.pop()[1:]):
        raise ArithmeticError("period")
    values = {tuple((x[i]+y[i]+z[i]) % 27 for i in range(1, 4))
              for x, y, z in combinations_with_replacement(rows, 3)}
    return len(values), sum((x, y, (z+4) % 27) in values for x, y, z in values)


def checked(s, target, weight=None):
    s = word(s)
    if jet(s, len(target)) != tuple(target) or weight not in (None, len(s)):
        raise ArithmeticError("construction failed")
    return s


def solve(a, b, m):
    """Solve a*x-b*y=m for coprime positive a,b."""
    x = m * pow(a, -1, b) % b
    return x, (a*x-m)//b


def pure(r, m):
    """General bound. For r=2 also attain minimum weight."""
    dimension(r)
    if not integer(m):
        return ()
    if r == 1 and m % 2:
        return append((), product([abs(m)]), m < 0)
    if r == 2 and m % 2 and abs(m) > 1:
        return append((), product([1, abs(m)]), m < 0)
    if r == 3 and abs(m) == 1:
        return append((), UNIT, m < 0)
    if m % 2:
        steps = [3**i for i in range(r)]
        return append(product(steps), pure(r, m-prod(steps)))
    left, right = ([base**i for i in range(r-1)] for base in (3, 5))
    a, b = prod(left), prod(right)
    u, v = solve(a, b, m)
    t = max((sum(left)-u)//b, (sum(right)-v)//a) + 1
    t += 1 - (u+b*t) % 2
    return append(product(left+[u+b*t]), product(right+[v+a*t]), 1)


def constants(a):
    return tuple(range(int(a < 0), 2*abs(a), 2))


def linear(b, cutoff):
    s = ()
    for v in ([] if not b else [b] if b % 2 else [1, b-1]):
        s = append(s, product([abs(v)]), v < 0, cutoff)
    return s


def small(target):
    """C1, C2, C3 upper bounds."""
    residue(target)
    a, *tail = target
    s = constants(a)
    if not tail:
        return s
    b = tail[0]-jet(s, 2)[1]
    part = linear(b, max(s, default=-1))
    if len(target) == 2:
        return word(s+part)
    if len(target) != 3:
        raise ValueError("use the four-coordinate constructor")
    c = tail[1]-jet(s+part, 3)[2]
    while b and abs(c) == 1:
        part = tuple(k+2 for k in part)
        c += 2*b
    return checked(append(s+part, pure(2, c)), target)


def quadratic_unit(k):
    if integer(k) % 2 == 0:
        return append(quadratic_unit(k-15), product([1, 3, 5]))
    t, v = solve(5, 3, (k-9)//2)
    h = max(1, (4+t-v)//2+1)
    t, v = t+3*h, v+5*h
    s = [x+start for start, step in [(0, 3), (2*v, 3), (2*t+1, 5)]
         for x in product([1, step])]
    return checked(s, (0, 0, 1, k), 12)


def upper_tail(b, c, d, cutoff=-1):
    target = (0, b, c, d)
    if not b and not c:
        return append((), pure(3, d), 0, cutoff)
    s = linear(b, cutoff)
    rem = c-jet(s)[2]
    if not rem:
        s = tuple(k+2 for k in s)
        rem = 2*b
    if rem % 2:
        step = 5 if rem == 3 else 3
        s = append(s, product([1, step]), 0, cutoff)
        rem -= step
    u = 2*abs(rem)+1
    v = u-rem
    p = append((), product([1, u]), 0, cutoff)
    q = append((), product([1, v]), 1, cutoff)
    current = jet(s)[3]+jet(p)[3]+jet(q)[3]
    if (current-d) % 2:
        s = append(s, product([1, 3, 5]), 0, cutoff)
        current += 15
    i, j = solve(u, v, (current-d)//2)
    h = 1
    while True:
        x = tuple(k+2*(i+v*h) for k in p)
        y = tuple(k+2*(j+u*h) for k in q)
        if min(x[0], y[0]) > max(s, default=cutoff) and (x[-1] < y[0] or y[-1] < x[0]):
            return checked(s+x+y, target)
        h *= 2


def upper(target):
    a, b, c, d = target
    residue(target)
    s = constants(a)
    _, x, y, z = jet(s)
    return checked(s + upper_tail(b-x, c-y, d-z, max(s, default=-1)), target)


def mixed(b, c, d, cutoff=-1):
    target = (0, b, c, d)
    if residue(target) != 8 or not b:
        raise ValueError("requires nonzero b and weight class 8")
    r, s = 1+max(b, 0), 1+max(-b, 0)
    x, y = solve(r, s, -c-comb(r, 2)+comb(s, 2))

    def cubic(step, pos):
        return step*pos*(pos-1)//2 + comb(step, 2)*pos + comb(step, 3)

    def difference(t, u):
        return cubic(r, t)-cubic(s, u)-d

    def f(h):
        return difference(x+s*h, y+r*h)

    h0 = next(i for i in range(3) if f(i))
    q = f(h0) & -f(h0)
    k = 1
    while (m := abs(f(h := h0+4*q*k))//q) < 3:
        k *= 2
    sigma = 1 if b < 0 else -1
    first, second = solve(r, s, sigma)
    t0, u0 = x+s*h+m*first, y+r*h+m*second
    l = t0 % 2
    delta = 2
    while True:
        t, u = t0+m*s*l, u0+m*r*l
        v = difference(t, u)//(sigma*m) - (m-1)//2
        if min(t, u) > cutoff and (t+r < u or u+s < t) and v > max(t+r, u+s):
            return checked((t, t+r, u, u+s, v, v+1, v+m, v+m+1), target, 8)
        l += delta
        delta *= 2


def specified(target, weight=None, limit=100000):
    """The >=8 extra digits theorem, with a symbolic fallback."""
    a, b, c, d = target
    base = abs(a)+8
    first = base+(residue(target)-base) % 16
    if weight is None:
        weight = first
    if integer(weight) < base or (weight-first) % 16:
        raise ValueError("requires compatible weight with at least eight extra ones")
    if weight > limit:
        return dict(status="incomplete", requested=str(weight), limit=limit,
                    warning="size limit, no expanded witness verified",
                    constants=str(abs(a)), pairs=str((weight-base)//2),
                    recipe="Place constants and consecutive even/odd pairs, move last "
                           "position by 2 if needed, then apply mixed (Decision D6).")
    if weight == 8:
        if b:
            return mixed(b, c, d)
        if c:
            return checked(upper_tail(b, c, d), target, 8)
        if abs(d) == 1:
            return pure(3, d)
        return dict(status="incomplete", warning="pure cubic needs separate witness")
    s = constants(a) + tuple(range(2*abs(a), 2*abs(a)+weight-base))
    if jet(s)[1] == b:
        s = s[:-1] + (s[-1]+2,)
    _, x, y, z = jet(s)
    return checked(s+mixed(b-x, c-y, d-z, s[-1]), target, weight)
