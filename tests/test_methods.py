"""계산 방법을 작은 그래프에서 모든 경우를 세는 방법과 견준다."""
import itertools
import unittest
from fractions import Fraction
import numpy as np
from ccn.bounds import balanced
from ccn.conflict import largest
from ccn.index import Block, index, score
from ccn.isolation import colors, curve, independent, single_cells


def random_graph(rng, n, p):
    m = np.triu(rng.random((n, n)) < p, 1)
    return m | m.T


def inside(m, labels):
    return sum(m[i, j] for i, j in itertools.combinations(range(len(m)), 2) if labels[i] == labels[j])


class Methods(unittest.TestCase):
    def test_balanced(self):
        for q, k in itertools.product(range(1, 8), range(1, 5)):
            best = min(sum(x * (x - 1) // 2 for x in np.bincount(z)) for z in itertools.product(range(k), repeat=q))
            self.assertEqual(balanced(q, k), best)

    def test_isolation(self):
        rng = np.random.default_rng(2)
        for trial in range(40):
            n = int(rng.integers(2, 8))
            m = random_graph(rng, n, rng.choice([.3, .5, .8]))
            free = [s for r in range(n + 1) for s in itertools.combinations(range(n), r) if not m[np.ix_(s, s)].any()]
            weight = rng.integers(1, 6, n)
            self.assertEqual(independent(m, weight)[0], max(sum(weight[i] for i in s if m[i].any()) for s in free))
            self.assertEqual(single_cells(m), min(n - len(s) for s in free))
            self.assertEqual(colors(m), next(k for k in range(1, n + 1) if any(inside(m, z) == 0 for z in itertools.product(range(k), repeat=n))))

    def test_cells_curve(self):
        """추가 칸의 수마다 남는 쌍: 새 칸에는 비적합 쌍이 없어야 한다."""
        rng = np.random.default_rng(3)
        for trial in range(12):
            m = random_graph(rng, 6, .6)
            got = curve(m, np.zeros(6, int), 3)
            for cells in range(4):
                best = min(inside(m, [0 if c == 0 else 10 + c for c in z]) for z in itertools.product(range(cells + 1), repeat=6)
                           if not any(m[i, j] and z[i] == z[j] > 0 for i, j in itertools.combinations(range(6), 2)))
                self.assertEqual(got[cells], best)

    def test_largest(self):
        rng = np.random.default_rng(4)
        for trial in range(60):
            n = int(rng.integers(1, 9))
            price, cost = rng.integers(0, 7, n).tolist(), np.triu(rng.integers(0, 3, (n, n)), 1)
            cost = (cost + cost.T).tolist()
            best = max(sum(price[i] for i in s) - sum(cost[i][j] for i, j in itertools.combinations(s, 2)) for r in range(n + 1) for s in itertools.combinations(range(n), r))
            self.assertEqual(largest(price, cost), best)

    def test_index(self):
        self.assertEqual(index(Block(4, 6, 1, 2)), Fraction(100, 3))
        s = score([Block(1, 0, 0, 0), Block(2, 1, 1, 0), Block(2, 1, 0, 1)])
        self.assertEqual((s["groups"], s["mean"], s["maximum"]), (2, 75, 100))


if __name__ == "__main__":
    unittest.main()
