"""Finite menus separated from the unbounded proof algorithm."""
from functools import lru_cache
from math import gcd

from .certificate import factors
from .panels import primes
from .split import construct, integer, order, pattern, proof

FIVE = (7,11,23,31,43)
EXTRA = tuple(t for t in range(7,128,4) if gcd(t,15)==1)
MODES = ("one","prime","positive","frozen","proof","practical")
CEILING = 16384


def settings(mode):
    if mode not in MODES:
        raise ValueError("unknown mode")
    if mode=="proof":
        return {"t_max":"bits","L_max":"bits","signs":[1]}
    return dict(templates=list(EXTRA if mode=="practical" else FIVE),
                signs=[1] if mode=="positive" else [1,-1],
                prime_limit={"one":1,"practical":4093}.get(mode,251),
                products=mode in ("frozen","practical"),
                max_trials=CEILING if mode=="practical" else None)


@lru_cache(maxsize=32)
def filters(t):
    """Necessary also for a nonunit L. Include zero in every image."""
    a = pattern(t)
    return [(q,frozenset(a.alpha*x*x%q for x in range(1+q//2)))
            for q in factors(a.H//2)]


def possible(t,delta):
    return all(delta%q in residues for q,residues in filters(t))


def divisors(n,limit,products,stats,cap=None):
    """Test distinct primes and extract prime powers without expanding n positions."""
    if n<=0 or n%2==0:
        raise ValueError("positive odd shifted magnitude required")
    rest = n
    values = [1]
    for q in primes(limit)[1:]:
        if rest==1:
            break
        stats["factor_tests"] += 1
        if rest%q:
            continue
        if not products:
            values.append(q)
            continue
        size = len(values)
        power = 1
        while rest%q==0:
            rest //= q
            power *= q
            room = size if cap is None else min(size,cap+1-len(values))
            values.extend(x*power for x in values[:room])
            if cap is not None and len(values)>cap:
                # A deterministic subset, with its complementary divisors.
                break
        if cap is not None and len(values)>cap:
            break
    if not products:
        return values
    return sorted(set(values).union(n//x for x in values))


def solve(m,mode="practical"):
    if integer(m)%2!=1:
        raise ValueError("odd m required")
    if mode=="proof":
        return proof(m)
    config = settings(mode)
    stat = dict.fromkeys(("templates","mod_reject","zero","factor_tests","trials",
                          "wrong_class","collisions","hits","unit_hits","cutoff"),0)
    cap = config["max_trials"]
    best = None
    # t order is increasing H. Cheap local tests precede factor extraction.
    for t in config["templates"]:
        a = pattern(t)
        for sign in config["signs"]:
            stat["templates"] += 1
            sigma = sign if m>0 else -sign
            delta = sigma*m-a.N
            if not delta:
                stat["zero"] += 1
                continue
            if not possible(t,delta):
                stat["mod_reject"] += 1
                continue
            remaining = None if cap is None else cap-stat["trials"]
            for L in divisors(abs(delta),config["prime_limit"],config["products"],stat,remaining):
                if stat["trials"]==cap:
                    stat["cutoff"] = 1
                    break
                stat["trials"] += 1
                K,r = divmod(delta,L)
                if r:
                    raise ArithmeticError("extracted a nondivisor")
                if (K-a.alpha*L)%a.H:
                    stat["wrong_class"] += 1
                    continue
                try:
                    hit = construct(m,t,L,K,sigma)
                except ValueError as exc:
                    if str(exc)!="collision":
                        raise
                    stat["collisions"] += 1
                    continue
                stat["hits"] += 1
                stat["unit_hits"] += int(gcd(L,a.H)==1)
                if best is None or order(hit)<order(best):
                    best = hit
            if stat["cutoff"]:
                break
        if stat["cutoff"]:
            break
    return dict(method=mode,budget=config,stats=stat,
                status="minimum_weight" if best else "attempted_without_hit",best=best)
