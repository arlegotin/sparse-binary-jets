"""Sparse integer words. Public exponents are strictly increasing."""
from decimal import Decimal
from fractions import Fraction
from math import comb, prod
import re


def require(ok, label):
    if not ok:
        raise ValueError(label)


def integer(x):
    require(type(x) is int, "expected integer")
    return x


def base(p):
    require(integer(p) >= 3 and p % 2, "base must be odd and at least three")
    return p


def sign(s):
    require(integer(s) in (1, -1), "expected sign +1 or -1")
    return s


def exact(a, b):
    require(b != 0, "zero divisor")
    q, r = divmod(a, b)
    require(not r, "nonintegral quotient")
    return q


def parse(s):
    require(type(s) is str and re.fullmatch("0|-?[1-9][0-9]*", s), "canonical decimal")
    return int(Decimal(s))


def dec(x):
    integer(x)
    return str(x) if x.bit_length() < 1900 else format(Decimal(x), "f")


def rational(s):
    require(type(s) is str, "expected rational string")
    parts = s.split("/")
    require(len(parts) in (1, 2), "expected integer or numerator/denominator")
    a = parse(parts[0])
    b = parse(parts[1]) if len(parts) == 2 else 1
    require(a >= 0 and b > 0, "nonnegative radius with positive denominator required")
    return Fraction(a, b)


def ratio(q):
    return [dec(q.numerator), dec(q.denominator)]


def word(s):
    s = tuple(s)
    require(len(s) == 8 and all(integer(k) >= 0 for k in s)
            and all(a < b for a,b in zip(s, s[1:])), "eight increasing nonnegative exponents")
    return s


def multiply(x, y):
    a,b,c,d = x
    e,f,g,h = y
    return (a*e, a*f+b*e, a*g+b*f+c*e, a*h+b*g+c*f+d*e)


def powers(s):
    result = [0]*4
    for k in word(s):
        x = (-1,1,0,0)
        y = (1,0,0,0)
        while k:
            if k & 1:
                y = multiply(x, y)
            k >>= 1
            if k:
                x = multiply(x, x)
        for i in range(4):
            result[i] += y[i]
    return tuple(result)


def taylor(s):
    s = word(s)
    return tuple(sum((1-2*((k-i) % 2))*comb(k,i) for k in s) for i in range(4))


def check(s, m):
    s = word(s)
    require(powers(s) == (0,0,0,integer(m)), "incorrect signed target")
    return s


def reflect(s):
    s = word(s)
    R = s[-1] + s[-1] % 2
    return tuple(R-x for x in reversed(s))


def classify(p, s, target_sign=1):
    m = sign(target_sign)*base(p)**2
    s = check(s,m)
    E,O = (sorted(x%p for x in s if x%2 == i) for i in (0,1))
    return dict(matched=E==O, shared=bool(set(E).intersection(O)),
                constant=(prod(E)-prod(O))%p==0)


def moments(raw):
    """Signed parity moments, including interpolation points with repetitions."""
    require(len(raw)==8 and all(integer(x)%2 == i//4 for i,x in enumerate(raw)),
            "wrong quartet parity")
    return tuple(sum(x**j for x in raw[4:])-sum(x**j for x in raw[:4])
                 for j in (1,2,3))


def normalize(raw, raw_target, target):
    require(abs(integer(raw_target))==abs(integer(target)) and target, "sign change only")
    require(moments(raw)==(0,0,6*raw_target), "raw moments")
    require(len(set(raw))==8, "position collision")
    k = -min(raw)
    k += (int(raw_target!=target)-k)%2
    return check(sorted(x+k for x in raw), target), k
