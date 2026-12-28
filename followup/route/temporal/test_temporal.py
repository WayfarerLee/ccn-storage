"""Independent small-case and negative tests. Run this file directly."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_temporal import (HERE, check, compile_cpp, optimal_edges, records,
                             verify_witness)


def slot_tests(rng):
    for t in range(80):
        n = 2 + t % 6
        m = rng.randint(1, min(n, 5))
        a = np.array([[rng.randrange(4) for _ in range(m)] for _ in range(n)])
        values = [(sum(a[i, j] for j, i in enumerate(p)), p)
                  for p in permutations(range(n), m)]
        best = min(x for x, _ in values)
        edges = np.zeros((n, m+1), bool)
        for val, p in values:
            if val == best:
                cols = [m]*n
                for j, i in enumerate(p):
                    cols[i] = j
                edges[range(n), cols] = True
        score, permitted = optimal_edges(a)
        check(score == best and np.array_equal(edges, permitted), ("bad slots", t))
    print("PASS 80 small seat assignments. All minimum values and all permitted edges.")


def synthetic(app, rng):
    # 120*720 = 86,400 paired injections. For each middle parent independently
    # check whether this record could stay before and after that stage.
    first = np.array(list(permutations(range(5), 4)))
    second = np.array(list(permutations(range(6), 5)))
    for t in range(12):
        sizes = [1]*172
        for j in range(767-172):
            sizes[27+rng.randrange(145)] += 1
        groups = {}
        for k in range(4, 15):
            row = [1 << (j % k) for j in range(27)]
            for j in range(145):
                row.append(rng.randint(1, (1 << k)-1) if j < 10 else 1)
            groups[k] = row
        weights = Counter()
        for i, s in enumerate(sizes):
            weights[tuple(groups[k][i] for k in (4, 5, 6))] += s
        cost = np.full((len(first), len(second)), 80, dtype=int)
        for (a, b, c), size in weights.items():
            best = np.full(cost.shape, 2, dtype=int)
            for y in range(5):
                if b & (1 << y):
                    f = ~np.any(first[:, [j for j in range(4) if a & (1 << j)]] == y, axis=1)
                    g = (c & (1 << second[:, y])) == 0
                    best = np.minimum(best, f[:, None].astype(int) + g[None, :])
            cost += size*best
        optimum = int(cost.min())
        lines = [[172, 767], sizes, [27, *range(27)]]
        for k, row in groups.items():
            seats = [row[:27].count(1 << g) for g in range(k)]
            lines.extend([[k, 1], [80 if k == 4 else 0, *row, *seats]])
        data = "".join(" ".join(map(str, line))+"\n" for line in lines)
        for value, status, label in [(optimum-1, 0, "excluded"), (optimum, 3, "retained")]:
            proc = subprocess.run([str(app), "6", str(value)], input=data, text=True,
                                  stdout=subprocess.PIPE)
            check(proc.returncode == status and
                  proc.stdout.splitlines()[-1] == f"{label} 6 {value}", ("bad bound", t))
    print("PASS 12 synthetic segments with 86,400 pairs of injections each.")


def damaged(root):
    iso = root / "followup/isolation"
    sys.path.insert(0, str(iso))
    from independent import load
    graph, _ = load(root)
    ids = list(graph)
    pos = {v: i for i, v in enumerate(ids)}
    edges = np.array([(i, pos[x]) for i, y in enumerate(ids)
                      for x in graph[y] if i < pos[x]]).T
    expected = {int(r["k"]): int(r["upper"]) for r in records(iso / "results48.csv")}
    for top in (8, 14):
        clean = records(HERE / f"witness_{top}.csv")
        verify_witness(top, ids, edges, expected, clean)
        for issue in ("id", "parent", "cell", "value"):
            rows = [dict(r) for r in clean]
            targets = dict(expected)
            if issue == "id":
                rows[0]["id"] = rows[1]["id"]
            elif issue == "parent":
                rows[0][f"group{top}"] = str(top+1)
            elif issue == "cell":
                i, j = edges[:, 0]
                rows[i][f"color{top}"] = rows[j][f"color{top}"]
            else:
                targets[top] -= 1
            try:
                verify_witness(top, ids, edges, targets, rows)
            except ValueError:
                continue
            raise RuntimeError(("accepted invalid input", top, issue))
    print("PASS 8 damaged witnesses or targets rejected.")


if __name__ == "__main__":
    rng = random.Random(182017)
    root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE.parents[2]
    slot_tests(rng)
    with TemporaryDirectory(prefix="temporal_test_") as tmp:
        synthetic(compile_cpp(tmp), rng)
    damaged(root)
