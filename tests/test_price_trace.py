import itertools
import random
import unittest
from fractions import Fraction

import numpy as np

from ccn import price_trace as trace


class TraceTests(unittest.TestCase):
    def test_trace(self):
        stats = trace.verify()
        self.assertEqual([stats[n]["positive"] for n in ("records", "classes")], [135, 134])
        self.assertEqual([stats[n]["support_blocks"] for n in ("records", "classes")], [53, 58])
        self.assertEqual(stats["optima"], {27: 31, 28: 28, 29: 25, 30: 22, 31: 19})

    def test_wrong_id(self):
        old = trace.read_json(trace.CERTIFICATES / "price_records.json")
        cert, = [c for c in trace.read_json(trace.CERTIFICATES / "bounds.json") if c["name"] == "27-31"]
        old["price"]["unknown"] = 1
        with self.assertRaises(ValueError):
            trace.expand(old, cert)

    def test_against_all_subsets(self):
        rng = random.Random(135134)
        for _ in range(32):
            edges = np.zeros((8, 8), dtype=bool)
            for i, j in itertools.combinations(range(8), 2):
                edges[i, j] = edges[j, i] = bool(rng.getrandbits(1))
            prices = [Fraction(rng.randrange(10), 4) for i in range(8)]
            edges[7] = edges[6]
            edges[:, 7] = edges[:, 6]
            prices[7] = prices[6]
            best = max(sum(prices[i] for i in s) - sum(int(edges[i, j]) for i, j in itertools.combinations(s, 2))
                       for n in range(9) for s in itertools.combinations(range(8), n))
            self.assertEqual(trace.maximum(edges, prices)[0], best)
