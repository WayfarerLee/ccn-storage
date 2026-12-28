"""Necessary conditions on a parent's anchors and its original predecessor."""
from collections import Counter
from itertools import combinations


def init(graph, clique, domains, start):
    global g, C, D, K, B, W, U, H
    g, C, D, K = graph, clique, list(domains.values()), start
    # W numbers identify anchors, independent of labels in the path CSVs.
    W = K | {"T0752": 22, "T0749": 14}
    B = {W[a]: a for a in C}
    if len(B) != 48:
        raise ValueError("anchors")
    for idx, d in enumerate(D):
        h = {a for v in d if v not in C and len(d[v]) == 1 for a in d[v]}
        if idx == 0:
            H = h
        if len(h) != 16 or h != H:
            raise ValueError("heavy")
    U = C-H


def refine(d, paired):
    # When a record can share a tight parent containing only U anchors,
    # it can occupy any of those anchors' cells. The only mixed exception
    # at K=27 is handled separately for the original forced records of H19.
    while True:
        forced = {a: set() for a in C}
        for v, t in d.items():
            if len(t) == 1:
                forced[next(iter(t))].add(v)
        ans = {}
        for v, t in d.items():
            possible = {a for a in t if g[v].isdisjoint(forced[a])}
            if v not in C and len(possible & U) < 2:
                possible -= paired
            if not possible:
                raise ValueError("empty domain")
            ans[v] = possible
        if ans == d:
            return d
        d = ans


def columns(case, b):
    paired, alone = set(), set()
    if case in ("p3", "p16"):
        paired = {B[int(case[1:])]}
    if case in ("s", "s4"):
        alone = {B[3], B[16]}
    if case in ("full", "fullG"):
        paired = U
    d = refine(D[b], paired)
    for m in (1, 2):
        for A in combinations(sorted(C), m):
            if m == 2 and set(A) & (H | alone) or m == 1 and A[0] in paired:
                continue
            require_four = B[int(case[1:])] in A if case.startswith("m") else None
            cost = Counter(K[a] for a in A)
            cost.update(K[v] for v in d if v not in C and all(a in d[v] for a in A))
            pair_g = m == 2 and {W[a] for a in A} <= {21, 25, 39}
            for j in range(50):
                if require_four is not None and (j == 4) != require_four:
                    continue
                if j == 4 and ((case == "s4" and pair_g) or (case == "fullG" and not pair_g)):
                    continue
                yield A, j, cost[j]


def columns27(b):
    d = refine(D[b], U)
    allowed = {a: {v for v in g if v not in C and a in d[v]} for a in C}
    bundles = [(a,) for a in sorted(H)]
    bundles.extend(combinations(sorted(U), 2))
    bundles.extend(combinations(sorted(U), 3))
    if b == 1:
        bundles.extend((B[19], a) for a in sorted(U))
    for A in bundles:
        eligible = set.intersection(*(allowed[a] for a in A))
        if b == 1 and B[19] in A and len(A) == 2:
            eligible |= {v for v in allowed[B[19]] if d[v] == {B[19]}}
        counts = Counter(K[v] for v in set(A) | eligible)
        for j, n in sorted(counts.items()):
            yield A, j, n
        # Dummy covers a predecessor with no eligible record. It has no price
        # and may be used repeatedly, so it can only weaken a lower bound.
        yield A, 0, 0
