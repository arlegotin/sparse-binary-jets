from collections import Counter
from pathlib import Path
import tempfile
import unittest

from jets.core import powers
from jets.records import aggregate, definition, partition, sweep
from jets.search import quartets, triples


class Search(unittest.TestCase):
    def test_keep_ties_and_full_sets(self):
        for d in (0, 9, 20, 32, 45, 70):
            a, b = [engine(d, collect=True) for engine in (triples, quartets)]
            self.assertEqual(a.best, b.best)
            self.assertEqual({m: Counter(v) for m,v in a.all.items()},
                             {m: Counter(v) for m,v in b.all.items()})
            if d == 32:
                self.assertEqual(a.stats["unsigned_triples"], 140)
                self.assertEqual(sum(a.counts.values()), 380)
                self.assertEqual(b.stats["anchored"], 560)
            for m, hits in a.all.items():
                self.assertEqual(len(hits), len(set(hits)))
                for s in hits:
                    self.assertEqual(powers(s), (0,0,0,m))

    def test_inclusive_boundary(self):
        for engine in (triples, quartets):
            self.assertFalse(engine(8, [15]).best)
            self.assertEqual(engine(9, [15,-15]).best, {15: (0,1,3,4,5,6,8,9)})
            self.assertEqual(engine(10, [-15]).best[-15][-1], 10)
        a = triples(270, [1,-1])
        self.assertEqual((a.stats["norms"], a.stats["unsigned_triples"]), (7601, 100232))
        self.assertEqual({m:s[-1] for m,s in a.best.items()}, {-1:270, 1:270})
        self.assertFalse(triples(269, [1,-1]).best)
        self.assertFalse(triples(360, [17]).best)
        self.assertEqual(powers([0,19,97,128,408,431,571,582]), (0,0,0,17))

    def test_interruption_and_stale(self):
        with tempfile.TemporaryDirectory() as folder:
            case = definition("triples", 45, [15], 2)
            p = partition(case, 0, folder)
            self.assertEqual(aggregate(case, [p])["status"], "incomplete")
            self.assertRaises(ValueError, aggregate, case, [p,p])
            Path(folder, "1.partial").write_text("{")
            actual = sweep("triples", 45, [15], 2, folder=folder, resume=True)
            self.assertEqual(actual, sweep("triples", 45, [15], 2))
            self.assertRaises(ValueError, sweep, "triples", 46, [15], 2, 1, folder, True)
