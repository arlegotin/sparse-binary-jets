"""The fixed seed, both transfers, and reconciliation with the pinned catalogue."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm, prod
import json
from pathlib import Path

from .algebra import add, coeff, conic, div, evaluate, factor, require, unit
from .directions import canonical
from .local import chart
from .words import Line, encode_fraction, numbers

ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT / "cycle4/results/catalogue.json"
V = (7, 30, 36, 9, 20, 42)
SEED = Line((-37, -767, -761, -47, -473, -971), V)


def multiply(*polys):
    t = [1]
    for q in polys:
        out = [0] * (len(t) + len(q) - 1)
        for i, x in enumerate(t):
            for j, y in enumerate(q):
                out[i + j] += x * y
        t = out
    return t


def binary_forms(v, D):
    E = add(multiply(*D[3:]), multiply(*D[:3]), -1)
    F = (0,) * 5
    for i, x in enumerate(v):
        j = i // 3 * 3
        F = add(F, multiply(*(D[k] for k in range(j, j + 3) if k != i)), x if j else -x)
    return F, E


def resultant(F, E):
    """Leibniz determinant by subset recursion for a small Sylvester matrix."""
    rows = []
    for p, n in ((F, len(E) - 1), (E, len(F) - 1)):
        rows.extend([0] * i + list(p) + [0] * (n - 1 - i) for i in range(n))
    minors = {0: 1}
    for row in rows:
        layer = Counter()
        for mask, m in minors.items():
            for j, t in enumerate(row):
                if t and not mask >> j & 1:
                    layer[mask | 1 << j] += (-1) ** ((mask >> (j + 1)).bit_count()) * t * m
        minors = layer
    return minors.get((1 << len(rows)) - 1, 0)


def seed():
    u, B, D, delta = conic(V)
    F, E = binary_forms(V, D)
    res = abs(resultant(F, E))
    W = evaluate(D, -42, 13)
    g = gcd(*W)
    w = unit(W)
    require(res and w == add(SEED.U, V, -1820), "seed lift")
    step = 4 * 3 * 5 * 7 * 13 * g
    M = step * 2551
    r = -42 + step
    W1 = evaluate(D, r, 13)
    t1 = coeff(V, unit(W1))[1]
    require(gcd(*W1) == g and gcd(13913, t1) == 1 and t1 % 4 == 2, "family")
    charts = [chart(V, D, delta, q) for q in (2, 3, 5, 7, 13)]
    mass = prod(Fraction(sum(c["pass_counts"]), sum(c["sizes"])) for c in charts)
    return dict(
        line=SEED.record(),
        F=numbers(F),
        E=numbers(E),
        resultant=str(res),
        parameter=["-42", "13"],
        content=str(g),
        W_primitive=numbers(w),
        shift_to_seed="910",
        increment=str(step),
        joint_mod=str(M),
        next_step_mod_13913=str(t1 % 13913),
        parameter_mass=encode_fraction(mass),
    )


def center(values, scale):
    values = tuple(map(int, values))
    A = div(sum(values[:4]), 2)
    return tuple(div(values[j] + values[j + i] - A, scale) for j in (0, 4) for i in (1, 2, 3))


def reconcile(old, zero):
    expected = Counter(
        (tuple(row["v"]), entry["factor"]) for row in zero for entry in row.get("lines", ())
    )
    seen = Counter()
    records = []
    for i, row in enumerate(old["lines"]):
        U, v = center(row["c"], 1), center(row["d"], 2)
        require(coeff(v, U) == (2 * int(row["a"]), int(row["T"])), "old line")
        if row["matched"]:
            require(sorted(row["d"][:4]) == sorted(row["d"][4:]), "matching label")
            records.append(dict(index=i, matched=True))
            continue
        V0, trace = canonical(v)
        require(not V0[0] and not V0[3] and trace["scale"] == 1, "old unmatched branch")
        W = tuple(s * U[j] for j, s in zip(trace["order"], trace["flips"]))
        _, p, q, _, r, s = V0
        w, z = p * W[2] - q * W[1], r * W[5] - s * W[4]
        f = abs(w - z)
        seen[(V0, f)] += 1
        records.append(
            dict(
                index=i,
                matched=False,
                v=list(V0),
                trace=trace,
                transformed=numbers(W),
                transverse=[w, z],
                factor=f,
            )
        )
    require(
        seen.keys() == expected.keys() and all(n == 1 for n in expected.values()),
        "historical determinant classes",
    )
    return records


def coverage(zero):
    old = json.loads(OLD.read_bytes())
    period = lcm(*(int(row["T"]) for row in old["lines"]))
    m, T = SEED.target()
    require(
        period == int(old["period"]) and gcd(T, period) == 2 and factor(T) == {2: 1, 13913: 1},
        "catalogue periods",
    )
    classes = {(int(item["a"]), int(row["T"])) for row in old["lines"] for item in row["transfers"]}
    require(not any(a == 1 or 213329 % t == a for a, t in classes), "old reciprocal miss")
    u = Fraction(*map(int, old["total"]))
    change = (1 - u) * Fraction(2, T // 2 - 1)
    return dict(
        period=str(period),
        common=gcd(period, T),
        before=encode_fraction(u),
        after=encode_fraction(u + change),
        gain=encode_fraction(change),
        miss="1",
        old_classes=len(classes),
        trace=reconcile(old, zero),
    )


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def cases():
    old = json.loads(OLD.read_bytes())
    first = next(row for row in old["lines"] if row["a"] == "4003" and row["T"] == "5102")
    benchmark = Line(center(first["c"], 1), center(first["d"], 2))
    p = 530591227
    out = []
    for reciprocal, base in ((False, p), (True, 213329)):
        a = SEED.transfer(-1)["residue"] if reciprocal else SEED.record()["ordinary"][1]
        q = int(a)
        while not prime(q):
            q += 27826
        for sign, n in ((1, base), (-1, q)):
            require(prime(n), "prime input")
            word = SEED.specialize(n, sign, reciprocal)
            if reciprocal:
                require(len({int(t) % n for t in word["word"]}) == 8, "unmatched")
            out.append(dict(source="seed", **word))
    square = benchmark.specialize(p, 1, True)
    require(int(square["degree"]) < 33 * p and int(out[0]["degree"]) ** 4 < p**3, "joint bounds")
    out.append(dict(source="4003", **square))
    return out


def cost_examples(row):
    """First prime above the step spread per raw sign and column, skipping collisions."""
    line = Line(tuple(map(int, row["U"])), tuple(map(int, row["v"])))
    _, d = line.arrays()
    out = []
    for mode in (False, True):
        for i, s in enumerate((1, -1)):
            rec = row["reciprocal"][i]
            p = int(rec["residue"] if mode else row["ordinary"][i])
            bad = rec["exceptions"] if mode else [str(s * int(t)) for t in row["bad_targets"]]
            while p <= max(d) - min(d) or str(p) in bad or not prime(p):
                p += int(row["T"])
            out.append(line.specialize(p, s, mode))
    return out
