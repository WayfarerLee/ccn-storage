"""Verify the continuous route and the separate optima used as a comparator."""
from pathlib import Path
from collections import defaultdict
import sys, csv
import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ISO = ROOT / "followup/isolation"
sys.path.insert(0, str(ISO))
from independent import load, rows
from verify48 import assignments, column


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def compare(x, y, u, v):
    """First maximize retained parents, then retained subcells inside them."""
    freq = np.zeros((max(x), max(y)), int)
    keep = np.zeros_like(freq)
    cross = defaultdict(lambda: defaultdict(int))
    for a, b, c, d in zip(x, y, u, v):
        freq[a - 1, b - 1] += 1
        cross[a - 1, b - 1][c, d] += 1
    for (a, b), data in cross.items():
        left = {c: i for i, c in enumerate(sorted({c for c, d in data}))}
        right = {d: i for i, d in enumerate(sorted({d for c, d in data}))}
        mat = np.zeros((len(left), len(right)), int)
        for (c, d), w in data.items():
            mat[left[c], right[d]] = w
        keep[a, b] = mat[linear_sum_assignment(mat, maximize=True)].sum()
    i, j = linear_sum_assignment(freq * (len(x) + 1) + keep, maximize=True)
    stayed = int(freq[i, j].sum())
    need(stayed == int(freq[linear_sum_assignment(freq, maximize=True)].sum()), "primary tie")
    return len(x) - stayed, stayed - int(keep[i, j].sum())


def costs():
    g, anchors = load(ROOT)
    ids = list(g)
    index = {a: i for i, a in enumerate(ids)}
    ix, jx = np.array([(index[a], index[b]) for a in g for b in g[a] if a < b]).T
    need(len(ix) == 100662 and len(ids) == 767, "data")

    def count(v):
        a = np.array(v)
        return int((a[ix] == a[jx]).sum())

    base = ROOT / "certificates/allocations"
    first = assignments(base / "minimum.csv", ids, "id")
    other = assignments(base / "other.csv", ids, "id")
    split = assignments(ROOT / "followup/sequence/00_source/refinements.csv", ids, "id")
    src = {}
    for a, b in [(2, 4), (5, 11), (12, 15), (16, 21)]:
        root = ISO / "search" if a == 12 else ISO
        tab = assignments(root / f"witnesses_{a}_{b}.csv", ids)
        for k in range(a, b + 1):
            src[k] = tab
    route = assignments(HERE / "route.csv", ids, "id")
    target = {int(row["k"]): int(row["upper"]) for row in rows(ISO / "results48.csv")}
    old = column(first, "K49", 49)
    need(
        column(route, "group49", 49) == old and column(route, "color49", 49) == old and count(old) == 0,
        "fixed origin",
    )
    refp = refc = rp = rc = old
    pub = actual = internal = secondary = 0
    table = []
    details = []
    for k in range(48, 0, -1):
        if k in src:
            x = column(src[k], f"group{k}", k)
            y = column(src[k], f"color{k}", 48)
        elif 22 <= k <= 26:
            x = column(other, f"final48_K{k}", k)
            y = column(other, f"final48_K{k}_cell", 48)
        else:
            x = column(first, f"K{k}", k)
            y = column(split, f"K{k}", 48)
        a = column(route, f"group{k}", k)
        b = column(route, f"color{k}", 48)
        for par, cell in [(x, y), (a, b)]:
            need(
                len(set(zip(par, cell))) == 48 and count(par) == target[k] and count(cell) == 0,
                ("invalid nested layout", k),
            )
        d, e = compare(refp, x, refc, y)
        t, s = compare(rp, a, rc, b)
        pub += d
        actual += t
        internal += s
        secondary += e
        table.append([k, target[k], d, pub, t, actual])
        details.append([k, d, e, secondary, pub + secondary, t, s, internal, actual + internal, 48, 0])
        refp, refc, rp, rc = x, y, a, b
    need(pub == 10025, "independent layouts")
    print(
        "PASS 49 states, 48 optimum costs, all nested, zero residual. Published",
        pub,
        "+",
        secondary,
        "route",
        actual,
        "+",
        internal,
    )
    return table, details


def to23():
    """A different witness, checked at every stop from the very same origin."""
    g, _ = load(ROOT)
    ids = list(g)
    its = {v: i for i, v in enumerate(ids)}
    i, j = np.array([(its[x], its[y]) for x in g for y in g[x] if x < y]).T
    target = {int(r["k"]): int(r["upper"]) for r in rows(ISO / "results48.csv")}
    old = column(assignments(ROOT / "certificates/allocations/minimum.csv", ids, "id"), "K49", 49)
    a, b = (assignments(HERE / "prefix" / (name + "23.csv"), ids, "id") for name in ["parents", "colors"])
    before = before_c = old
    need(column(a, "K49", 49) == old, "alternative origin")
    total = 0
    by_k = {}
    for k in range(48, 22, -1):
        p = column(a, "K" + str(k), k)
        c = column(b, "K" + str(k), 48)
        need(
            len(set(zip(p, c))) == 48
            and int((np.array(p)[i] == np.array(p)[j]).sum()) == target[k]
            and not (np.array(c)[i] == np.array(c)[j]).any(),
            ("alternative layout", k),
        )
        step, _ = compare(before, p, before_c, c)
        total += step
        by_k[k] = total
        before, before_c = p, c
    need([by_k[k] for k in (26, 25, 24, 23)] == [128, 131, 144, 203], "alternative route")
    print("PASS stopping at 26..23, cumulative transfers 128, 131, 144, 203.")
    return by_k


def report(table, details, bounds):
    stops = to23()
    data = rows(HERE / "results.csv")
    more = rows(HERE / "internal.csv")
    need(len(data) == len(more) == 48, "length")
    for row, aux, r, h in zip(table, details, data, more):
        k = row[0]
        lo = bounds[k]
        hi = lo if k >= 27 else min(row[-1], stops.get(k, row[-1]))
        need(lo <= hi <= row[-1] and (lo == hi) == (k >= 27), ("bound", k))
        need(
            list(r.values()) == list(map(str, row + [lo, hi])) + ["exact" if lo == hi else "open"],
            ("result", k),
        )
        need(list(h.values()) == list(map(str, aux)), ("internal", k))
    print("PASS results.csv and internal.csv. Exact 22, open 26. Full range", bounds[1], table[-1][-1])


if __name__ == "__main__":
    t, d = costs()
    report(t, d, {int(r["k"]): int(r["lower"]) for r in rows(HERE / "results.csv")})
    print("Allocations and arithmetic only. Run verify.py for lower bounds.")
