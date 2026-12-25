"""Integer-price lower bounds for 48-compartment refinements. Run with the public repository root."""
import json
import sys
from pathlib import Path

import numpy as np


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def nonnegative(value):
    require(type(value) is int and value >= 0, ("price", value))
    return value


def check_price(cert, domains, names, ids, graph):
    """Check one branch and return (ceiling, raw numerator, denominator, enumeration counts)."""
    scale = nonnegative(cert["scale"])
    limit = nonnegative(cert["limit"])
    rate = nonnegative(cert["core"])
    require(scale > 0, "scale")
    heavy_ids = cert["heavy"]
    heavy = [j for j, v in enumerate(names) if ids[v] in heavy_ids]
    core = [j for j in range(len(names)) if j not in heavy]
    n = len(heavy)
    require(n == len(heavy_ids) == 16 and len(core) == 32, "anchor sets")
    blocks = [[i for i, d in enumerate(domains) if d == {j}] for j in heavy + core]
    require(all(blocks) and all(len(a) == 1 for a in blocks[n:]), "forced blocks")
    free = {}
    for v, d in enumerate(domains):
        require(d, "empty domain")
        if len(d) > 1:
            free.setdefault(graph[v].tobytes(), []).append(v)
    by_key = {ids[vs[0]]: vs for vs in free.values()}
    classes = cert["classes"]
    require(set(classes) <= set(by_key), "unknown class")
    items = blocks[:n] + [by_key[t] for t in sorted(classes)]
    weights = [nonnegative(heavy_ids[ids[names[j]]]) for j in heavy] + [
        nonnegative(classes[t]) for t in sorted(classes)
    ]
    size = list(map(len, items))
    prices = dict(zip(range(n, len(items)), weights[n:]))
    C = [a[0] for a in blocks[n:]]
    require(all(not graph[np.ix_(a, a)].any() for a in items), "internal edge")
    require(int(graph[np.ix_(C, C)].sum()) == len(C) * (len(C) - 1), "core edges")
    require(all(graph[np.ix_(a, C)].all() for a in items[:n]), "heavy to core")
    cost = [[scale * int(graph[np.ix_(a, b)].sum()) for a in items] for b in items]
    charges = {j: [scale * size[j] * int(graph[items[j][0], v]) for v in C] for j in prices}

    # Every selected free record needs a compatible anchor in its original group.
    # We relax this by allowing *any* of the 32 core anchors as a potential seat.
    # A free class need not use the same seat as any other member in an actual solution.
    def cap(gains, must_use):
        ordered = sorted(gains, reverse=True)
        return sum(max(0, v - t * scale) if t or not must_use else v for t, v in enumerate(ordered))

    require(cap([rate] * len(C), False) <= limit, "core alone")
    counts = [0, 0, 0]

    def expand(value, gains, available, must_use):
        counts[2] += 1
        # For a fixed set of included auxiliary classes, sort the 32 core marginal
        # gains and pay one additional edge to each prior core vertex.
        top = value + cap(gains, must_use)
        require(top <= limit, ("cap violated", top, limit))
        if top + sum(m for _, m in available) <= limit:
            return
        for idx, (j, m) in enumerate(available):
            # Adding items cannot increase another item's marginal contribution.
            # A nonpositive marginal may be dropped without lowering the score.
            later = [(h, y - cost[j][h]) for h, y in available[idx + 1 :] if y > cost[j][h]]
            expand(value + m, [u - p for u, p in zip(gains, charges[j])], later, must_use)

    # For each subset of heavy blocks use a max-gain bound over the remaining blocks.
    # This never removes a chosen heavy block based on its marginal alone.
    def heavy_sets(selected, value, rest, available, load):
        counts[0] += 1
        gain = rate - load * scale
        allowance = cap([gain] * len(C), False)
        upper = value + allowance + sum(w for _, w in available)
        if upper + sum(max(0, w) for _, w in rest) <= limit:
            return
        if upper > limit:
            counts[1] += 1
            allowed = [
                (j, w)
                for j, w in available
                if min(charges[j]) == 0 or any(cost[j][a] == 0 for a in selected)
            ]
            expand(value, [gain] * len(C), allowed, not selected)
        for idx, (j, m) in enumerate(rest):
            later = [(h, w - cost[j][h]) for h, w in rest[idx + 1 :]]
            inc = [(h, w - cost[j][h]) for h, w in available if w > cost[j][h]]
            heavy_sets(selected + (j,), value + m, later, inc, load + size[j])

    heavy_sets((), 0, list(enumerate(weights[:n])), list(prices.items()), 0)
    total = sum(weights) + rate * len(C)
    numerator = total - nonnegative(cert["k"]) * limit
    return -(-numerator // scale), numerator, scale, counts


def verify(root, path=None):
    sys.path.insert(0, str(Path(root).resolve()))
    from ccn.conflict import leaves
    from ccn.data import IDS
    from ccn.graph import graph

    E = graph()
    require(
        E.shape == (767, 767)
        and np.array_equal(E, E.T)
        and not E.diagonal().any()
        and int(E.sum()) == 201324
        and np.isin(E, [0, 1]).all(),
        "baseline graph",
    )
    found, names = leaves()
    require(set(found) == {("T0752",), ("T0798", "T0681"), ("T0798", "T0738")}, "branches")
    certificates = json.loads((path or Path(__file__).with_name("prices.json")).read_text(encoding="utf-8"))
    results = {}
    for c in certificates:
        key, k = tuple(c["branch"]), c["k"]
        require((key, k) not in results, "duplicate")
        lb, num, den, counts = check_price(c, found[key], names, IDS, E)
        results[key, k] = lb
        print("branch", *key, "K", k, "price", str(num) + "/" + str(den), "lower", lb, "nodes", *counts)
    require(set(results) == {(key, k) for key in found for k in range(16, 21)}, "incomplete grid")
    lower = {k: min(results[key, k] for key in found) for k in range(16, 21)}
    print("PASS 15 exact price checks. Lower bounds:", lower)
    return lower


if __name__ == "__main__":
    verify(sys.argv[1])
