"""Two independent complete weight-eight searches. All degree caps inclusive."""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb

from .core import integer, jet, word


def validate(degree, targets):
    if integer(degree) < 0:
        raise ValueError("negative cap")
    if targets is not None and (not targets or any(integer(m) % 2 == 0 for m in targets)):
        raise ValueError("nonempty list of odd coefficients required")


def offsets(a, b, c):
    return (a+b+c, a-b-c, b-a-c, c-a-b)


def reconstruct(x, y):
    e, o = offsets(*x), offsets(*y)
    lower = -min(*e, *o)
    center = lower + (-lower-e[0]) % 4
    if (center+o[0]) % 4 != 2:
        raise ArithmeticError("wrong parity class")
    return word((center+k)//2 for k in e+o)


class Hits:
    """One representative per even translation orbit, plus multiplicities."""
    def __init__(self, degree, targets, collect):
        validate(degree, targets)
        self.degree = degree
        self.targets = None if targets is None else set(targets)
        self.best, self.counts = {}, Counter()
        self.all = defaultdict(list) if collect else None
        self.stats = Counter()

    def add(self, m, s):
        if self.targets is not None and m not in self.targets:
            self.stats["other_target"] += 1
        elif s[-1] > self.degree:
            self.stats["over_cap"] += 1
        else:
            if len(s) != 8 or jet(s) != (0, 0, 0, m):
                raise ArithmeticError("bad reconstruction")
            self.counts[m] += 1
            prev = self.best.get(m)
            if prev is None or (s[-1], s) < (prev[-1], prev):
                self.best[m] = s
            if self.all is not None:
                self.all[m].append(s)
            self.stats["accepted"] += 1


def triples(degree, targets=None, collect=False, part=0, parts=1):
    out = Hits(degree, targets, collect)
    if not 0 <= part < parts:
        raise ValueError("partition out of range")
    stats = out.stats
    by_norm = defaultdict(list)
    # For each b, bucket a<b by the varying part of the partition key.
    # Odd squares are 1 mod 8, hence no carry in adding the three remainders.
    by_a = defaultdict(list)
    for b in range(3, degree//2+1, 2):
        a = b-2
        by_a[(a*a//8) % parts].append((a, a*a))
        for c in range(b+2, degree-b+1, 2):
            bc, norm = b*c, b*b+c*c
            for a, square in by_a[(part-norm//8) % parts]:
                by_norm[norm+square].append((a*bc, a, b, c))
    stats["norms"] = len(by_norm)
    stats["unsigned_triples"] = sum(map(len, by_norm.values()))
    wanted = {2*abs(m) for m in targets} if targets is not None else None
    limit = max(wanted) if wanted else 2*degree**3
    # Positive differences first. Reversing the ordered pair supplies -m.
    for group in by_norm.values():
        group.sort()
        size = len(group)
        stats["product_pairs"] += size*(2*size-1)
        for i, (p, a, b, c) in enumerate(group):
            for j in range(i+1, size):
                diff = group[j][0]-p
                if diff > limit:
                    stats["above_window"] += 2*(size-j)
                    break
                if (wanted is None and diff % 4 != 2) or (wanted is not None and diff not in wanted):
                    stats["outside_request"] += 2
                    continue
                _, d, e, f = group[j]
                match(out, diff//2, (a,b,c), (d,e,f))
                match(out, diff//2, (-d,-e,-f), (-a,-b,-c))
            for j in range(size):
                diff = p+group[j][0]
                if diff > limit:
                    stats["above_window"] += size-j
                    break
                if (wanted is None and diff % 4 != 2) or (wanted is not None and diff not in wanted):
                    stats["outside_request"] += 1
                    continue
                match(out, diff//2, (-a,-b,-c), group[j][1:])
    return out


def match(out, m, x, y):
    out.stats["matched_pairs"] += 1
    out.add(m, reconstruct(x, y))
    out.add(-m, reconstruct(y, x))


def quartets(degree, targets=None, collect=False):
    out = Hits(degree, targets, collect)
    # Anchor 0. Bucket on the first two moments, stream the third join.
    even = defaultdict(list)
    sq = [k*k for k in range(degree+1)]
    cube = [k**3 for k in range(degree+1)]
    for a, b, c in combinations(range(2, degree+1, 2), 3):
        even[a+b+c, sq[a]+sq[b]+sq[c]].append((cube[a]+cube[b]+cube[c], a, b, c))
    out.stats["anchored"] = comb(degree//2, 3)
    out.stats["buckets"] = len(even)
    out.stats["odd_quartets"] = comb((degree+1)//2, 4)
    joined = pairs = 0
    wanted = {6*abs(m) for m in targets} if targets is not None else None
    lookup = even.get
    for i, j, k in combinations(range(1, degree, 2), 3):
        first, second = i+j+k, sq[i]+sq[j]+sq[k]
        for l in range(k+2, degree+1, 2):
            bucket = lookup((first+l, second+sq[l]))
            if not bucket:
                continue
            joined += 1
            total = cube[i]+cube[j]+cube[k]+cube[l]
            for third, a, b, c in bucket:
                pairs += 1
                delta = total-third
                if wanted is not None and abs(delta) not in wanted:
                    continue
                if delta % 6 or delta//6 % 2 != 1:
                    raise ArithmeticError("factorial or parity")
                s = tuple(sorted((0, a, b, c, i, j, k, l)))
                out.stats["matched_pairs"] += 1
                out.add(delta//6, s)
                out.add(-delta//6, tuple(x+1 for x in s))
    out.stats["no_bucket"] = out.stats["odd_quartets"]-joined
    out.stats["moment_pairs"] = pairs
    out.stats["outside_request"] = pairs-out.stats["matched_pairs"]
    return out
