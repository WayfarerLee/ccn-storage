"""Exhaust the affordable group patterns for the 16..20 parent-group optima.
See README.md for the twin-class reduction, score deficits and matching conditions.
Run from the repository root with python -B followup/isolation/exclude.py .
"""
from pathlib import Path
import sys, json, collections
import numpy as np

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root))
from ccn.conflict import leaves
from ccn.graph import graph
from ccn.data import IDS

sys.path.insert(0, str(root / "followup/isolation"))
from verify_prices import check_price

found, names = leaves()
g = graph()


def bits(m):
    while m:
        v = m & -m
        yield v.bit_length() - 1
        m ^= v


def mask(it):
    return sum(1 << j for j in it)


def exclude(c, maximum):
    """Exclude costs at most maximum using necessary conditions for every group."""
    k = c["k"]
    D = found[tuple(c["branch"])]
    lower, num, scale, stats = check_price(c, D, names, IDS, g)
    assert scale >= 1
    H = [j for j, v in enumerate(names) if IDS[v] in c["heavy"]]
    C = [j for j in range(48) if j not in H]
    B = [[i for i, d in enumerate(D) if d == {j}] for j in H]
    U = {}
    for i, d in enumerate(D):
        if len(d) > 1:
            U.setdefault(g[i].tobytes(), []).append(i)
    free = {IDS[t[0]]: t for t in U.values()}
    B.extend(free[t] for t in c["classes"])
    labels = [IDS[names[j]] for j in H] + list(c["classes"])
    weights = [c["heavy"][t] if i < 16 else c["classes"][t] for i, t in enumerate(labels)]
    n = len(B)
    L = c["limit"]
    R = c["core"]
    slack = maximum * scale - num
    target = L - slack
    if slack < 0:
        print("K", k, *c["branch"], "excluded by price", lower)
        return
    print("K", k, *c["branch"], "budget", slack, "scale", scale)
    assert sum(weights) + 32 * R - k * L == num
    core = [names[j] for j in C]
    edge = [[scale * int(g[np.ix_(a, b)].sum()) for b in B] for a in B]
    cg = [[scale * int(g[a, j].sum()) for j in core] for a in B]
    assert all(not edge[j][j] for j in range(n))
    # All 16 heavy anchors have nonnegative prices. The tail is the set of positive classes.
    valid = {}
    nodes = [0, 0]

    # A group's individual deficit is at most the available total slack.
    # A priced auxiliary contributing less than -slack could be removed while
    # retaining every anchor, contradicting the certified per-group cap.
    def add(chosen, val, rest, rates):
        nodes[1] += 1
        ordered = sorted(rates, reverse=True)
        up = peak = val
        if chosen & 65535 and val >= target:
            if all(any(edge[i][j] == 0 for j in bits(chosen & 65535)) for i in bits(chosen & ~65535)):
                valid[chosen, 0] = L - val
        for t, h in enumerate(ordered, 1):
            up += h - scale * (t - 1)
            peak = max(peak, up)
            assert up <= L, (up, L)
            if up >= target and all(
                any(edge[i][j] == 0 for j in bits(chosen & 65535))
                or any(row >= h - (up - target) and not p for row, p in zip(rates, cg[i]))
                for i in bits(chosen & ~65535)
            ):
                valid[chosen, t] = L - up
            if up < target and h - t * scale < 0:
                break
        if peak + sum(max(m, 0) for _, m in rest) < target:
            return
        for l, (i, m) in enumerate(rest):
            if any(
                sum(edge[j][z] for z in bits(chosen)) + edge[i][j] > weights[j] + slack
                for j in bits(chosen & ~65535)
            ):
                continue
            add(
                chosen | 1 << i,
                val + m,
                [(j, b - edge[j][i]) for j, b in rest[l + 1 :] if b + slack >= edge[j][i]],
                [y - p for y, p in zip(rates, cg[i])],
            )

    def heavy(chosen, val, rest, others, rate):
        nodes[0] += 1
        up = val + sum(max(0, rate - j * scale) for j in range(32)) + sum(max(m, 0) for _, m in others)
        if up + sum(max(0, m) for _, m in rest) < target:
            return
        if up >= target:
            avail = [(i, m) for i, m in others if 0 in cg[i] or any(not edge[i][j] for j in bits(chosen))]
            add(chosen, val, avail, [rate] * 32)
        for a, (i, m) in enumerate(rest):
            heavy(
                chosen | 1 << i,
                val + m,
                [(j, z - edge[i][j]) for j, z in rest[a + 1 :]],
                [(j, z - edge[i][j]) for j, z in others if z + slack >= edge[i][j]],
                rate - scale * len(B[i]),
            )

    heavy(0, 0, list(enumerate(weights[:16])), list(enumerate(weights[16:], 16)), R)
    print(k, "price", lower, "nodes", nodes, "cols", len(valid), collections.Counter(t for m, t in valid))
    # For each special group, even in a relaxation, every paid class needs
    # a compatible color in the heavy anchors or in a tied core subset.
    unpriced = [q[0] for t, q in free.items() if t not in c["classes"]]
    xbad = [mask(i for i, b in enumerate(B) if g[x, b].any()) for x in unpriced]
    xsafe = [mask(j for j, v in enumerate(core) if not g[x, v]) for x in unpriced]
    edges = [mask(j for j, y in enumerate(unpriced) if g[x, y]) for x in unpriced]

    def colorable(dom, near):
        if not dom:
            return True
        if not all(dom.values()):
            return False
        j = min(dom, key=lambda z: dom[z].bit_count())
        for a in bits(dom[j]):
            if colorable(
                {i: (d & ~(1 << a) if near[j] >> i & 1 else d) for i, d in dom.items() if i != j}, near
            ):
                return True
        return False

    allowed = {}
    anchors = {}

    # Slots corresponding to the 32 singleton anchors must be assigned distinct
    # anchors. Each slot may spend the entire remaining slack here (a relaxation).
    def matching(part, spare):
        slots = []
        for p in part:
            m, t = p
            if not t:
                continue
            ranks = anchors[p]
            lim = sorted(ranks)[t - 1] + spare
            options = mask(j for j, z in enumerate(ranks) if z <= lim)
            slots.extend([options] * t)
        assigned = {}

        def augment(i):
            for j in bits(slots[i]):
                if j in seen:
                    continue
                seen.add(j)
                if j not in assigned or augment(assigned[j]):
                    assigned[j] = i
                    return True
            return False

        for i in range(len(slots)):
            seen = set()
            if not augment(i):
                return False
        return True

    near = [mask(i for i, z in enumerate(row) if z) for row in edge]
    for m, t in valid:
        if not m:
            continue
        rates = [sum(cg[i][j] for i in bits(m)) for j in range(32)]
        anchors[m, t] = rates
        h = sorted(rates)[t - 1] if t else -1
        gap = slack - valid[m, t] if t else 0
        domains = {
            i: mask(j for j in bits(m & 65535) if not edge[i][j])
            | mask(j + 16 for j, z in enumerate(rates) if z <= h + gap and not cg[i][j])
            for i in bits(m & ~65535)
        }
        if not colorable(domains, near):
            continue
        eligible = mask(j for j, z in enumerate(rates) if z <= h + gap)
        mandatory = mask(j for j, z in enumerate(rates) if z < h - gap)
        allowed[m, t] = mask(
            j
            for j, b in enumerate(xbad)
            if not m & b and (xsafe[j] & eligible).bit_count() >= t and not mandatory & ~xsafe[j]
        )
    deficits = valid
    valid = set(allowed)
    print("simplified", len(valid), flush=True)
    choices = [[(m, t) for m, t in sorted(valid) if m >> j & 1] for j in range(n)]

    loads = collections.Counter()

    # When only singleton anchors remain, convex pair costs are smallest
    # at sizes differing by at most one. Return the minimum scaled deficit.
    def expense(r, s):
        if r == 0:
            return 0 if s == 0 else slack + 1
        if s < r:
            return slack + 1
        n, t = divmod(s, r)
        return L * r - s * R + scale * (r * n * (n - 1) // 2 + t * n)

    def solve(rem, r, s, part, limit):
        loads["nodes"] += 1
        if s < 0 or r < 0:
            return
        if not rem:
            if expense(r, s) <= limit:
                loads["candidate"] += 1
                # When the budget is exhausted all unpriced classes must add zero
                # edges. Those that cannot fit in a pure group need consistent slots
                # among the already chosen groups. More slack only relaxes this test.
                dom = {
                    i: mask(j for j, p in enumerate(part) if allowed[p] >> i & 1)
                    for i, w in enumerate(xsafe)
                    if not r
                    or not any(
                        w.bit_count() >= v and expense(1, v) + expense(r - 1, s - v) <= limit
                        for v in range(1, s + 1)
                    )
                }
                if limit == expense(r, s) and not colorable(dom, edges):
                    return
                loads["color"] += 1
                if not matching(part, limit - expense(r, s)):
                    return
                loads["matched"] += 1
                return True
            return
        if not r:
            return
        best = None
        for i in bits(rem):
            q = [(m, t) for m, t in choices[i] if not m & ~rem and t <= s and deficits[m, t] <= limit]
            if not q:
                return
            if best is None or len(q) < len(best):
                best = q
        for m, t in best:
            if solve(rem ^ m, r - 1, s - t, part + [(m, t)], limit - deficits[m, t]):
                return True

    solved = solve((1 << n) - 1, k, 32, [], slack)
    if solved:
        raise ValueError(("possible cheaper cover", k, c["branch"]))
    print("excluded through", maximum, "search", dict(loads))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    import csv
    from ccn.data import minimum

    base = Path(__file__).resolve().parent
    with (base / "intervals.csv").open(encoding="utf-8-sig", newline="") as f:
        results = list(csv.DictReader(f))
    expected = [(16, 178, 195), (17, 147, 162), (18, 123, 135), (19, 102, 111), (20, 87, 92), (21, 73, 77)]
    if [[int(row[x]) for x in ("k", "free", "lower", "upper")] for row in results] != [
        [k, b, z, z] for k, b, z in expected
    ]:
        raise ValueError("unexpected results table")
    assert set(found) == {("T0752",), ("T0798", "T0681"), ("T0798", "T0738")}
    assert len(names) == len(set(names)) == 48 and g[np.ix_(names, names)].sum() == 48 * 47
    assert (
        g.shape == (767, 767)
        and not g.diagonal().any()
        and g.sum() == 201324
        and np.array_equal(g, g.T)
        and np.isin(g, [0, 1]).all()
    )
    certs = json.loads((base / "prices.json").read_text(encoding="utf8"))
    required = {(branch, k) for branch in found for k in range(16, 21)}
    for cert in certs:
        k = cert["k"]
        required.remove((tuple(cert["branch"]), k))
        exclude(cert, expected[k - 16][2] - 1)
    if required:
        raise ValueError("missing branch or group count")
    for k, cost, goal in expected:
        a = minimum(k)
        assert len(a) == 767 and len(set(a)) == k and int(g[a[:, None] == a].sum()) == 2 * cost
    print(
        "PASS all fifteen branch bounds for K=16..20, given 48 final compartments. Check the witnesses and K=21 separately."
    )


if __name__ == "__main__":
    main()
