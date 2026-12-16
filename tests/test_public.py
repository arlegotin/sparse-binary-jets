import unittest
from jets.core import powers
from jets.solve import solve_target


class Public(unittest.TestCase):
    def test_solve(self):
        for t in ((0,), (-3,), (0,0,1), (0,0,0,15), (0,0,0,-20477), (0,0,0,0,9),
                  (0,0,0,0,0,-7), (0,0,0,0,6), (0,27,0,4), (-3,1,7,9)):
            self.assertEqual(powers(solve_target(t),len(t)),t)
        self.assertEqual(len(solve_target((0,0,0,20477),8)),8)
        self.assertEqual(len(solve_target((0,0,1,10))),20)
        self.assertEqual(solve_target((0,)*13+(5,))["status"],"incomplete")
        self.assertEqual(solve_target((0,0,0,0),16*10**10)["status"],"incomplete")
        self.assertRaises(ValueError, solve_target, ())

    def test_length(self):
        for r in (1,2,3):
            t = (0,)*r+(-1001,)
            self.assertEqual(powers(solve_target(t,objective="length"),r+1),t)

    def test_exact_frontiers(self):
        from frontiers import endpoints
        from collections import defaultdict
        rows = defaultdict(list)
        for m,s in endpoints():
            rows[m].append((len(s),max(s,default=-1)))
        self.assertEqual(len(rows),503)
        self.assertEqual(sum(map(len,rows.values())),661)
        self.assertEqual(rows[1],[(8,270),(24,30)])
        self.assertEqual(rows[0],[(0,-1)])
        for m,row in rows.items():
            shortest = solve_target((0,0,0,m),objective="length")
            self.assertEqual((len(shortest),max(shortest,default=-1)),row[-1])
            if len(row)>1:
                self.assertLess(row[0][0],row[1][0])
                self.assertGreater(row[0][1],row[1][1])
