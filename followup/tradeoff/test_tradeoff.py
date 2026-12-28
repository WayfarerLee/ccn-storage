"""Small reference calculations independent of the public witnesses."""
from itertools import combinations, permutations
from random import Random
import unittest

import numpy as np

from verify import moves, score


class TradeoffTests(unittest.TestCase):
    def test_movement_by_exhaustive_injections(self):
        rng = Random(4923)
        for k in range(2, 7):
            for _ in range(12):
                a = list(range(k)) + rng.choices(range(k), k=13)
                b = list(range(k - 1)) + rng.choices(range(k - 1), k=14)
                rng.shuffle(b)
                best = min(sum(x != renaming[y] for x, y in zip(a, b))
                           for renaming in permutations(range(k), k - 1))
                self.assertEqual(moves(a, b), best)
                self.assertEqual(moves(np.array(a) * 41, 19 - np.array(b)), best)

    def test_pairs_and_relabeling(self):
        # Cells 0 and 1 merge under parent 0. Record 48 is in cell 0.
        cell = np.array([*range(48), 0])
        parent = np.maximum(cell - 1, 0)
        incompatible = {(0, 1), (2, 3), (12, 44)}
        caution = {(0, 48), (1, 48), (4, 5), (30, 44)}
        edges = [np.array(sorted(s)).T for s in (incompatible, caution)]
        wanted = [sum((i, j) in s and lab[i] == lab[j] for i, j in combinations(range(49), 2))
                  for lab in (parent, cell) for s in (incompatible, caution)]
        self.assertEqual(wanted, [1, 2, 0, 1])
        self.assertEqual(score(47, 100 - parent, 3 * cell, edges, {47: 1}), wanted)
        with self.assertRaises(ValueError):
            score(47, parent, cell, edges, {47: 0})
        split = parent.copy()
        split[48] = parent[2]
        with self.assertRaises(ValueError):
            score(47, split, cell, edges, {47: 1})
        invalid = cell.copy()
        invalid[48], invalid[1] = 1, 0
        with self.assertRaises(ValueError):
            score(47, parent, invalid, edges, {47: 1})


if __name__ == "__main__":
    unittest.main()
