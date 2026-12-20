"""증명서 검사가 틀린 것을 정말로 걸러 내는지 확인한다."""
import copy
import itertools
import os
import tempfile
import unittest
from pathlib import Path
import numpy as np
from ccn import bounds
from ccn.data import CERTIFICATES, minimum, read_json
from ccn.graph import graph, inside


class Small:
    """모든 경우를 셀 수 있는 작은 문제"""

    def __init__(self, rng, n):
        size = rng.integers(1, 3, n)
        link = np.triu(rng.random((n, n)) < .6, 1)
        link = link | link.T
        self.A, self.link, self.anchor = link * np.outer(size, size), link, np.zeros(n, int)
        for k in range(n):
            if size[k] == 1 and all(link[k, a] for a in np.flatnonzero(self.anchor)):
                self.anchor[k] = 1


def top(g, w, d, triples=()):
    n, best = len(g.A), 0
    for r in range(n + 1):
        for s in itertools.combinations(range(n), r):
            pairs = sum(int(g.A[i, j]) for i, j in itertools.combinations(s, 2))
            best = max(best, sum(int(w[i]) for i in s) - d * pairs - sum(f for f, *t in triples if len(set(t) & set(s)) >= 2))
    return best


class Proofs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reduced = {k: bounds.Reduced(k) for k in ("reduced", "without35")}
        cls.all = {c["name"]: c for c in read_json(CERTIFICATES / "bounds.json")}
        cls.folder = tempfile.TemporaryDirectory()
        given = os.environ.get("CCN_PROGRAMS")
        cls.programs = {n: str(next(Path(given).glob(n + "*"))) for n in ("price", "partition")} if given else bounds.compiler(cls.folder.name)

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def test_price_check_on_small_graphs(self):
        """한도가 참값이면 통과하고, 참값보다 1 작으면 걸러야 한다."""
        rng = np.random.default_rng(5)
        for trial in range(60):
            g, d = Small(rng, int(rng.integers(2, 9))), int(rng.integers(1, 4))
            w = rng.integers(0, 4 * d, len(g.A)).astype(object)
            triples = []
            if len(w) >= 3 and trial % 2:
                triples = [(int(rng.integers(1, 3)), *rng.choice(len(w), 3, replace=False).tolist())]
            anchor = g.anchor.copy()
            anchor[[i for _, *t in triples for i in t]] = 0
            real = top(g, w, d, triples)
            for program in (None, self.programs and self.programs["price"]):
                for limit, good in ((real, True), (real - 1, False)):
                    if limit < 0:
                        continue
                    if program:
                        code, out = bounds.call(program, [len(w), d, limit, -1, len(triples), *w, *anchor, *g.A.ravel(), *itertools.chain(*triples)])
                        self.assertEqual(code == 0 and out.startswith("ok"), good)
                    elif good:
                        bounds.price_python(g, w, d, limit, triples, anchor)
                    else:
                        with self.assertRaises(ValueError):
                            bounds.price_python(g, w, d, limit, triples, anchor)

    def test_tampered_certificate(self):
        for name in ("27-31", "22", "without35 23-24"):
            c = copy.deepcopy(self.all[name])
            bounds.certificate(c, self.reduced)
            c["limit"] -= 1
            with self.assertRaises(ValueError):
                bounds.certificate(c, self.reduced)
            c["limit"] += 1
            t = max(c["prices"], key=c["prices"].get)
            c["prices"][t] += 3 * c["scale"] + c["limit"]
            with self.assertRaises(ValueError):
                bounds.certificate(c, self.reduced)

    def test_bounds_meet_allocations(self):
        for c in self.all.values():
            if min(c["groups"]) >= 16 and c["graph"] == "reduced":
                for k, low in bounds.certificate(c, self.reduced)[0].items():
                    self.assertEqual(low, inside(graph(), minimum(k)))

    def test_python_and_cpp_agree(self):
        if not self.programs:
            self.skipTest("C++ 컴파일러 없음")
        for name in ("14", "17", "19-20", "without35 21-22"):
            c = self.all[name]
            a, b = (bounds.certificate(c, self.reduced, p, near=0) for p in (None, self.programs["price"]))
            self.assertEqual(a[0], b[0])
            self.assertEqual(a[2], b[2])                             # 한도에 꼭 맞는 군의 목록까지 같다

    def test_partition_finds_the_optimum(self):
        """찾는 값을 1 늘리면 최솟값을 이루는 배치가 나와야 한다."""
        if not self.programs:
            self.skipTest("C++ 컴파일러 없음")
        g = self.reduced["reduced"]
        for k, target, depth in ((2, 28805, 0), (3, 12997, 6)):
            code, out = bounds.call(self.programs["partition"], [len(g.A), k, target + 1, 0, 1, depth, *g.anchor, *g.A.ravel()])
            word, value, *labels = out.split()
            labels = np.array(labels[:len(g.A)], int)
            self.assertEqual((word, int(value)), ("found", target))
            self.assertEqual(int(g.A[labels[:, None] == labels[None, :]].sum()) // 2, target)


if __name__ == "__main__":
    unittest.main()
