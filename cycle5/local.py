"""Complete finite tests for a fixed pair of primitive slopes."""

from collections import Counter
from math import gcd, prod
from .algebra import (
    Incomplete,
    add,
    coeff,
    conic,
    div,
    divisors,
    dot,
    evaluate,
    factor,
    lattice,
    pencil,
    require,
    unit,
)
from .directions import canonical, invariant, parity
from .words import lift, normal, numbers, offsets, sample, valid


def join(a, m, b, n):
    g = gcd(m, n)
    require((b - a) % g == 0, "inconsistent CRT")
    k = (b - a) // g * pow(m // g, -1, n // g) % (n // g)
    return a + m * k, m * (n // g)


def chart(v, D, delta, q, limit=100000):
    power, d = 1, delta
    while d % q == 0:
        power *= q
        d //= q
    L = power * (4 if q == 2 else q)
    if L > limit:
        raise Incomplete("projective chart modulus")
    winner = None
    counts = [0, 0]
    for i, step in enumerate((1, q)):
        for t in range(0, L, step):
            r, s = (t, 1) if i == 0 else (1, t)
            W = evaluate(D, r, s)
            g = gcd(*W, L)
            require(power % g == 0, "minor valuation")
            w = tuple(x // g for x in W)
            if q == 2:
                U = lift(v, w)
                ok = all(x % 2 for x in U) and coeff(v, U)[0] % 4 == 2
            else:
                E, T = coeff(v, w)
                ok = E % q != 0 or T % q != 0
            if ok:
                counts[i] += 1
                if winner is None:
                    winner = [r, s]
    return dict(prime=q, mod=L, pass_counts=counts, sizes=[L, L // q], first=winner)


def exceptional(v, D):
    # Five samples certify the quartic and each potential permanent coincidence.
    W = [evaluate(D, i, 1) for i in range(5)]
    if not any(coeff(v, w)[1] for w in W):
        return "zero_step"
    f = list(zip(offsets(v), *(offsets(w) for w in W)))
    if len(set(f)) < 8:
        return "permanent_collision"
    return None


def witness(v, D, charts):
    R = S = 0
    M = 1
    for row in charts:
        x, y = row["first"]
        R, _ = join(R, M, x, row["mod"])
        S, M = join(S, M, y, row["mod"])
    s = S or M
    f = s
    while (d := gcd(f, M)) > 1:
        f //= d
    r, step = join(R, M, 1, f)
    # At most 4 zeros of T and 2 per potential coincidence (12 pairs).
    for i in range(29):
        z = r + i * step
        W = evaluate(D, z, s)
        U = lift(v, unit(W))
        require(gcd(z, s) == 1 and z % M == R and s % M == S, "CRT parameter")
        status = valid(v, U)
        if status == "line":
            line, trace = normal(v, U)
            return dict(
                crt=numbers((R, S, M)),
                parameter=numbers((z, s)),
                content=str(gcd(*W)),
                transform=trace,
                line=line.record(),
                example=sample(line),
            )
        require(status in ("zero_step", "permanent_collision"), "local sufficiency")
    raise ValueError("exception bound")


def nonzero(v, limit):
    u, B, D, delta = conic(v)
    _, L = lattice(v)
    bad = factor(abs(2 * prod(v[:3]) * invariant(v)))
    charts = [chart(v, D, delta, q, limit) for q in bad]
    result = dict(
        slice=numbers(u),
        basis=[numbers(q) for q in B],
        D=[numbers(r) for r in D],
        rank=3,
        delta=str(delta),
        delta_factors=sorted(map(list, factor(delta).items())),
        bad_factors=sorted(map(list, bad.items())),
        charts=charts,
        pencil=str(pencil(v, L)),
    )
    fails = [c["prime"] for c in charts if c["first"] is None]
    special = exceptional(v, D)
    if fails:
        result.update(status="excluded", prime=fails[0])
    elif special:
        result.update(status=special)
    else:
        require(parity(v), "parity lemma")
        result.update(status="infinite", witness=witness(v, D, charts))
    return result


def zero_solutions(v):
    _, p, q, _, r, s = v
    n = p * p + q * q
    g = gcd(p * q, r * s)
    A, B = r * s // g, p * q // g
    D = n * (B * B - A * A)
    require(D, "matched slope pairs")
    for d in divisors(D):
        for f in (d, -d):
            j = D // f
            if (f - j) % 2:
                yield f, "factor_parity", None
                continue
            w, z = (f + j) // 2, (j - f) // 2
            h, m = 0, 1
            for a, b in ((p, n + q * w), (q, n - p * w), (r, n + s * z), (s, n - r * z)):
                common = gcd(2 * n, a)
                if b % common:
                    break
                modulus = 2 * n // common
                t = (b // common) * pow(a // common, -1, modulus) % modulus
                if (h - t) % gcd(m, modulus):
                    break
                h, m = join(h, m, t, modulus)
            else:
                require(m == 2 * n, "axial period")
                U = (
                    A,
                    div(p * h - q * w, n),
                    div(q * h + p * w, n),
                    B,
                    div(r * h - s * z, n),
                    div(s * h + r * z, n),
                )
                yield f, valid(v, U), U
                continue
            yield f, "axial", None


def zero(v):
    if v[1] == 0:
        return dict(status="two_zeros")
    if not parity(v):
        return dict(status="parity")
    _, p, q, _, r, s = v
    if (p * q - r * s) % (2 * gcd(p * q, r * s)):
        return dict(status="cofactor_parity")
    counts = Counter()
    accepted = []
    for f, status, U in zero_solutions(v):
        counts[status] += 1
        if status == "line" and f > 0:
            line, trace = normal(v, U)
            accepted.append(
                dict(factor=f, transform=trace, line=line.record(), example=sample(line))
            )
    require(2 * len(accepted) == counts["line"], "zero-product symmetry")
    return dict(status="finite" if accepted else "no_line", counts=dict(counts), lines=accepted)


def classify(v, limit=100000):
    v, trace = canonical(v)
    info = dict(
        v=list(v),
        height=max(v),
        norm=dot(v[:3], v[:3]),
        product=prod(v[:3]),
        C=invariant(v),
        parity=parity(v),
        canonical=trace,
    )
    try:
        answer = nonzero(v, limit) if info["product"] else zero(v)
    except Incomplete as error:
        answer = dict(status="incomplete", reason=str(error))
    return dict(info, **answer)
