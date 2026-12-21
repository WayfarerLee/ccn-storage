"""Table 4.8 경계 검산. 4군 전체 분기 재실행은 별도 심층 검산에서 한다."""
from collections import Counter
from itertools import combinations, product
import tempfile
from unittest.mock import patch
import unittest

from ccn import rg48_bounds as rg


class Bounds(unittest.TestCase):
    def test_public_boundaries(self):
        out = rg.check()
        self.assertEqual(len(out), 446)
        self.assertEqual(Counter(r["method"] for r in out.values()), {"pair": 431, "projection": 13, "dual": 2})
        for (k, a, b), result in out.items():
            self.assertTrue(a <= b and result["lower"] > result["upper"] >= 0)
        for key, values in [((4, 7, 8), (3, 0)), ((5, 1, 8), (63, 45)), ((9, 8, 59), (12, 10)),
                            ((11, 44, 76), (10, 8)), ((21, 42, 71), (3, 0)), ((21, 42, 76), (3, 0))]:
            self.assertEqual((out[key]["lower"], out[key]["upper"]), values)

    def test_bad_event_and_pair_labels(self):
        data = rg._read()
        data["events"][0] = data["events"][1]
        with self.assertRaisesRegex(ValueError, "중복"):
            rg._check(data)
        data = rg._read()
        data["pairs"]["2"] = data["pairs"]["2"].replace("M", "A", 1)
        with self.assertRaisesRegex(ValueError, "기본 배치와 쌍 경계"):
            rg._check(data)

    def test_zero_dual_is_detected(self):
        # 연립식의 우변 합 0만 확인하는 버그는 이 입력을 통과시킨다.
        data = rg._read()
        data["dual"]["20"] = [0] * len(data["dual"]["20"])
        with self.assertRaisesRegex(ValueError, "후보의 정수 부등식"):
            rg._middle(data)

    def test_weighted_test_on_all_partitions_of_a_small_graph(self):
        # 5개 부류의 완전그래프. 4군에서 반드시 크기 1인 두 부류가 동반한다.
        groups = [[0], [1], [2, 3], [4, 5], [6, 7, 8]]
        pairs = list(combinations(range(5), 2))

        def minimum_minus_cutoff(labels):
            g, cutoff = rg._weighted(groups, pairs, labels, 4, 1)
            self.assertEqual(max(g.anchor), len(pairs))
            return min(sum(g.A[i, j] for i, j in pairs if z[i] == z[j]) for z in product(range(4), repeat=5)) - cutoff

        self.assertEqual(minimum_minus_cutoff("M" + "A"*9), 0)
        self.assertLess(minimum_minus_cutoff("A" + "M" + "A"*8), 0)
        self.assertLess(minimum_minus_cutoff("A"*10), 0)

    def test_small_proof_uses_integer_weights_and_all_parts(self):
        # 분기 자체를 통과한 것으로 표기하지 않는다. 이 시험은 호출 인수만 확인한다.
        def examine(g, k, target, program, parts, depth, workers):
            self.assertEqual(max(g.anchor), 8435 if k == 4 else 0)
            if k == 4:
                clique = [i for i, v in enumerate(g.anchor) if v]
                self.assertEqual(len(clique), 41)
                self.assertTrue(all(g.A[i, j] >= 8435 for i, j in combinations(clique, 2)))
            self.assertEqual(g.A.shape, (172, 172))
            self.assertLess(int(g.A.sum()) // 2, 2**30)
            self.assertLess(int(g.A.sum(1).max()), 2**29)
            self.assertEqual((parts, depth), {2: (1, 0), 3: (7, 6), 4: (257, 10)}[k])
            self.assertEqual(workers, 3)
            return parts

        with patch.object(rg.bounds, "branch", side_effect=examine):
            self.assertEqual(rg.verify_small("partition", workers=3), {2: 1, 3: 7, 4: 257})

    def test_cpp_weighted_anchor_against_exhaustive_costs(self):
        folder = self.enterContext(tempfile.TemporaryDirectory())
        programs = rg.bounds.compiler(folder, ("partition",))
        if not programs:
            self.skipTest("C++ 컴파일러 없음")
        n = 6
        pairs = list(combinations(range(n), 2))

        def run(a, anchor, limit):
            words = [n, 4, limit, 0, 1, 0, *anchor, *(v for row in a for v in row)]
            return rg.bounds.call(programs["partition"], words)

        for step in (1, 7, 8435):
            with self.subTest(step=step):
                a = [[0]*n for _ in range(n)]
                anchor = [step]*5 + [0]
                for i, j in pairs:
                    extra = 0 if step == 1 and j < 5 else (i + 2*j) % 3
                    a[i][j] = a[j][i] = step + extra
                optimum = min(sum(a[i][j] for i, j in pairs if z[i] == z[j])
                              for z in product(range(4), repeat=n))
                code, msg = run(a, anchor, optimum)
                self.assertEqual(code, 0)
                self.assertTrue(msg.startswith("complete "))
                code, msg = run(a, anchor, optimum + 1)
                self.assertEqual(code, 3)
                self.assertEqual(msg.split()[:2], ["found", str(optimum)])
        self.assertEqual(run(a, [1, 8435, 0, 0, 0, 0], optimum)[0], 2)
        self.assertEqual(run(a, [2**30]*n, optimum)[0], 2)
        a[0][1] = a[1][0] = 8434
        self.assertEqual(run(a, anchor, optimum)[0], 2)


if __name__ == "__main__":
    unittest.main()
