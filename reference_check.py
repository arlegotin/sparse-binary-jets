from itertools import combinations, combinations_with_replacement
from math import comb, gcd


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def jet(s, n=4):
    s = tuple(s)
    if type(n) is not int or n < 1:
        raise ValueError("invalid jet length")
    if any(type(x) is not int or x < 0 for x in s) or len(set(s)) != len(s):
        raise ValueError("invalid support")
    return tuple(sum((-1 if (x-j) % 2 else 1) * comb(x, j)
                     for x in s if x >= j) for j in range(n))


def odd_gaps(s):
    return {y-x for x, y in combinations(sorted(s), 2) if (y-x) % 2}


def check():
    require(jet([]) == (0, 0, 0, 0), "zero")
    require(jet([0, 1, 3, 4]) == (0, 0, 3, -3), "quadratic")
    require(jet([1, 2, 4, 5]) == (0, 0, -3, 6), "shift")
    require(jet([0, 1, 2, 3, 5, 6, 7, 10, 12, 13, 14, 15], 3)
            == (0, 0, 1), "twelve")
    for bad in ([0, 0], [-1], [True], [1.0]):
        try:
            jet(bad)
        except ValueError:
            continue
        raise AssertionError("bad support accepted")

    a = [0, 1, 137, 142, 234, 251, 257, 270]
    b = [0, 11, 101, 154, 168, 227, 283, 300]
    c = [1, 44, 138, 265, 285, 374, 938, 943]
    for s in (a, b, c):
        require(jet(s) == (0, 0, 0, 1), "cubic unit")
    require(odd_gaps(a) & odd_gaps(b) == {17, 115}, "pair gaps")
    require(not (odd_gaps(a) & odd_gaps(b) & odd_gaps(c)), "common gaps")
    for m in range(1, 1002, 2):
        s = next(s for s in (a, b, c) if m not in odd_gaps(s))
        require(jet(s + [x+m for x in s], 5) == (0, 0, 0, 0, m), "lift")

    w = [0, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 15, 16, 27,
         257, 258, 281, 282, 293, 294, 474, 475]
    require(len(w) == 22 and jet(w) == (0, 27, 0, 4), "22 ones")
    require(jet([10, 13, 39, 40, 113, 114, 118, 119]) == (0, 2, 1, 0),
            "positive mixed")
    require(jet([5, 8, 24, 25, 44, 45, 49, 50]) == (0, -2, -1, 0),
            "negative mixed")
    require(jet([0, 19, 97, 128, 408, 431, 571, 582]) == (0, 0, 0, 17),
            "cap trap")

    values = {tuple(sum(comb(x, j) for x in t) % 27 for j in (1, 2, 3))
              for t in combinations_with_replacement(range(81), 3)}
    require(len(values) == 2403, "residue count")
    require(values.isdisjoint({(x, y, (z+4) % 27) for x, y, z in values}),
            "six-term obstruction")
    require(gcd(4003, 5102) == 1, "primitive progression")
    for k in range(5):
        s = [0, 88+118*k, 30+76*k, 36+42*k,
             89+112*k, 7+6*k, 41+90*k, 17+28*k]
        require(jet(s) == (0, 0, 0, 4003+5102*k), "affine family")
    print("PASS | 2403 residue triples | 501 odd lifts | finite checks only")


if __name__ == "__main__":
    check()
