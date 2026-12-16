from itertools import combinations
import unittest

from jets.core import powers
from jets.cost import costs
from jets.length import compact, sharp


class Cost(unittest.TestCase):
    def test_denominators(self):
        for p in (2,3,5,7):
            self.assertEqual(costs([], 1, p), (0,0))
            for w in range(10):
                for s in combinations(range(9),w):
                    z = powers(s,6)
                    e = next(e for e in range(6) if all((a*p**e) % p**j == 0
                                                       for j,a in enumerate(z)))
                    self.assertEqual(costs(s,6,p), (max(s, default=0),e))
        for p,e in [(2,2),(3,1)]:
            self.assertEqual(costs([0,1,3,4], 3, p), (4,e))
            self.assertEqual(costs([8,9,11,12], 3, p), (12,e))

    def test_compact(self):
        for j in (1,2,3):
            for m in (-1000, -15, 0, 3, 5, 15, 999, 100000):
                s,_ = sharp(j,m,compact)
                self.assertEqual(powers(s,j+1), (0,)*j+(m,))
