"""Movement lower bounds between conditional optima. Run from repository root.

    python -B followup/route/middle/middle.py .
"""
from pathlib import Path
from itertools import combinations
import json, sys
from functools import lru_cache
from bisect import bisect_right
import numpy as np
from scipy.optimize import linear_sum_assignment


def init(root):
    if not __debug__:
        raise RuntimeError("Run without python -O")
    p = Path(root).resolve() / "followup/isolation"
    sys.path.insert(0, str(p))
    from independent import load, branch_domains, rows
    from verify_exact5_11 import contract

    graph, names = load(p.parents[1])
    ds = branch_domains(graph, names)
    models = {b: contract(graph, names, v) for b, v in ds.items()}
    assert len({tuple(model[0][16:48]) for model in models.values()}) == 1
    values = {int(r["k"]): int(r["lower"]) for r in rows(p / "results48.csv")}
    certs = {}
    for f in [p / "prices.json", p / "prices15.json"]:
        for c in json.loads(f.read_text()):
            b = tuple(c["branch"])
            ids, M, H, S = models[b]
            W = [
                c["heavy"].get(x, c["classes"].get(x, c["core"] if 16 <= i < 48 else 0))
                for i, x in enumerate(ids)
            ]
            assert sum(W) == sum(c["heavy"].values()) + sum(c["classes"].values()) + 32 * c["core"]
            certs[c["k"], b] = W, c["limit"], c["scale"]
    for c in json.loads((p.parents[1] / "certificates/conflict.json").read_text()):
        b = tuple(c["branch"])
        ids, M, H, S = models[b]
        W = [c["compartment_prices"][x] for x in ids[:48]] + [
            sum(v for y, v in c["record_prices"].items() if graph[x] == graph[y]) for x in ids[48:]
        ]
        assert sum(W) == sum(c["compartment_prices"].values()) + sum(c["record_prices"].values())
        for k in range(21, 24) if c["limit"] == 10 else range(24, 27):
            certs[k, b] = W, c["limit"], 1
    return graph, ds, models, values, certs


def pattern(model, cap, B, d, W, graph, ds):
    from independent import can_fit

    ids, M, H, S = model
    assert all(type(w) == int and 0 <= w <= 10**6 for w in W) and all(
        type(w) == int and 0 < w <= 10**6 for w in (d, B)
    )
    core = W[16]
    assert all(t * core - d * t * (t - 1) // 2 <= B for t in range(33))
    assert all(v == core for v in W[16:48])
    aux = [i for i in range(48, len(W)) if W[i] > 0]
    assert all(S[i] == 1 for i in range(16, 48)) and all(
        M[i][j] == S[i] for i in range(16) for j in range(16, 48)
    )
    high = B - max(0, cap)
    patterns = {}
    host = set(ids[16:48])
    ceiling = sum(W[i] for i in aux)
    choices = {i: [0] for i in aux}
    for i in aux:
        for w in sorted(M[i][16:48]):
            choices[i].append(choices[i][-1] + d * w)

    def dfs(heavy, count, U, score, rest):
        # Independent cheapest core sets bound the gain from adding each class.
        # Only a real common set of core slots can be used by a parent.
        if score + sum(max(0, w) for _, w in rest) < high:
            return
        if score >= high:
            charges = {j: d * sum(M[i][j] for i in U) for j in range(16, 48)}
            raw = score + sum(choices[i][count] for i in U)
            val = raw - sum(sorted(charges.values())[:count])
            if val >= high:
                offer = {ids[i] for i in heavy}
                if U and count:
                    for j, charge in charges.items():
                        if (
                            charge + sum(sorted(w for i, w in charges.items() if i != j)[: count - 1])
                            <= raw - high
                        ):
                            offer.add(ids[j])
                if not U or can_fit({ids[i]: ds[ids[i]] & offer for i in U}, graph):
                    if val > B:
                        offer = {ids[i] for i in heavy}
                        if count:
                            for j, charge in charges.items():
                                if (
                                    charge
                                    + sum(sorted(w for i, w in charges.items() if i != j)[: count - 1])
                                    < raw - B
                                ):
                                    offer.add(ids[j])
                        assert not can_fit({ids[i]: ds[ids[i]] & offer for i in U}, graph)
                    score2 = min(val, B)
                    patterns[tuple(sorted(heavy + U)), count] = B - score2

        for j, (v, w) in enumerate(rest):
            later = [(u, a - d * M[u][v]) for u, a in rest[j + 1 :]]
            dfs(heavy, count, U + (v,), score + w, later)

    def visit(start, A, score, s):
        if score + ceiling + B + sum(W[start:16]) < high:
            return
        hosts = set(ids[i] for i in A)
        available = [(i, W[i] - d * sum(M[i][j] for j in A)) for i in aux if ds[ids[i]] & (hosts | host)]
        poss = sum(max(0, w) for _, w in available)
        if score + B + poss >= high:
            for t in range(0 if A else 1, 33):
                base = score + t * core - d * (t * s + t * (t - 1) // 2)
                if base + poss < high:
                    continue
                rest = sorted(
                    [(i, w - choices[i][t]) for i, w in available if t or ds[ids[i]] & hosts],
                    key=lambda x: (-x[1], x[0]),
                )
                dfs(A, t, (), base, rest)
        for i in range(start, 16):
            visit(i + 1, A + (i,), score + W[i] - d * sum(M[i][j] for j in A), s + S[i])

    visit(0, (), 0, 0)
    return patterns


def bits(x):
    while x:
        t = x & -x
        yield t.bit_length() - 1
        x -= t


def covers(P, k, budget, W):
    # Core-only parents have no rows in the exact-cover matrix.
    pure = {t: v for (r, t), v in P.items() if not r}

    @lru_cache(None)
    def tail(count, s):
        if not count:
            return 0 if s == 0 else 10000
        if s < 0:
            return 10000
        return min((v + tail(count - 1, s - t) for t, v in pure.items()), default=10000)

    def fill(c, s, b, lo=1):
        if c == 0:
            if s == 0:
                yield ()
            return
        for t in sorted(pure):
            if t >= lo and pure[t] + tail(c - 1, s - t) <= b:
                for z in fill(c - 1, s - t, b - pure[t], t):
                    yield (((), t),) + z

    rows = sorted([(d, t, sum(1 << j for j in r)) for (r, t), d in P.items() if r])
    byv = {i: 0 for i, w in enumerate(W) if i < 16 or (i >= 48 and w > 0)}
    for u, (_, _, r) in enumerate(rows):
        for v in bits(r):
            byv[v] |= 1 << u
    allowed = []
    for _, _, r in rows:
        a = (1 << len(rows)) - 1
        for v in bits(r):
            a &= ~byv[v]
        allowed.append(a)
    allv = sum(1 << i for i in byv)
    afford = [(1 << bisect_right([d for d, _, _ in rows], t)) - 1 for t in range(budget + 1)]

    def rec(v, c, s, b, a, parent):
        if not v:
            if tail(c, s) <= b:
                for z in fill(c, s, b):
                    yield parent + z
            return
        if not c:
            return
        a &= afford[b]
        m = 1 << 30
        opts = 0
        for x in bits(v):
            t = a & byv[x]
            n = t.bit_count()
            if n < m:
                if not n:
                    return
                m = n
                opts = t
        for u in bits(opts):
            d, t, r = rows[u]
            if s >= t:
                yield from rec(
                    v ^ r, c - 1, s - t, b - d, a & allowed[u], parent + ((tuple(bits(r)), t),)
                )

    return rec(allv, k, 32, budget, afford[-1], ())


def reduced_cost(A):
    n = len(A)
    i, j = linear_sum_assignment(A)
    assert sorted(i) == sorted(j) == list(range(n))
    f = np.argsort(j)
    # Reorder the rows so that diagonal entries are the selected assignment.
    # Integer shortest paths certify both optimality and forced-slot penalties.
    X = A[i[f]]
    shift = X - X.diagonal()[:, None]
    path = shift.copy()
    for t in range(n):
        np.minimum(path, path[:, t, None] + path[None, t, :], out=path)
    assert (path.diagonal() == 0).all()
    reduced = shift + path.T
    assert np.min(reduced) == 0
    return int(X.trace()), reduced[j[np.argsort(i)]]


def project(model, book, goal):
    ids, M, H, S = model
    n = len(ids)
    k = len(book)
    base = 0
    Z = []
    masks = [0] * n
    for g, (r, t) in enumerate(book):
        base += sum(M[i][j] for i, j in combinations(r, 2)) + t * (t - 1) // 2
        for i in r:
            masks[i] = 1 << g
        if t:
            a = [sum(M[i][j] for i in r) for j in range(16, 48)]
            Z.extend([a] * t)
    assert len(Z) == 32
    floor, delta = reduced_cost(np.array(Z, dtype=np.int64))
    extra = goal - base - floor
    if extra < 0:
        return None
    at = 0
    for g, (r, t) in enumerate(book):
        if not t:
            continue
        for i in np.flatnonzero(np.min(delta[at : at + t, :], axis=0) <= extra):
            masks[int(i) + 16] |= 1 << g
        at += t
    assert all(masks[:48])
    # An unpriced record may introduce at most the unspent pair budget.
    # Restrict only by mandatory blocks, slot counts and individually possible hosts.
    free = {i for i in range(48, n) if not masks[i]}
    for i in free:
        masks[i] = (1 << k) - 1
    optional = sorted(free | set(range(16, 48)))
    changed = True
    while changed:
        changed = False
        fixed = [[] for _ in book]
        possible = [[] for _ in book]
        for i, m in enumerate(masks):
            if not m:
                return None
            if not m & (m - 1):
                fixed[m.bit_length() - 1].append(i)
            if 16 <= i < 48:
                for g in bits(m):
                    possible[g].append(i)
        for g, (r, t) in enumerate(book):
            core = [j for j in fixed[g] if 16 <= j < 48]
            if len(core) > t or len(possible[g]) < t:
                return None
            if len(possible[g]) == t:
                for j in possible[g]:
                    if masks[j] != (1 << g):
                        if not masks[j] & (1 << g):
                            return None
                        masks[j] = 1 << g
                        changed = True
            needed = t - len(core)
            may = [j for j in possible[g] if j not in core]
            hosts = sum(1 << v for v in r if v < 16) + sum(1 << v for v in possible[g])
            for i in r:
                if i >= 48 and not hosts & H[i]:
                    return None
            for i in optional:
                if not masks[i] & (1 << g):
                    continue
                if i >= 48:
                    bad = not hosts & H[i] or sum(M[i][j] for j in fixed[g]) > extra
                    if not bad and needed:
                        bad = (
                            sum(M[i][j] for j in fixed[g]) + sum(sorted(M[i][j] for j in may)[:needed])
                            > extra
                        )
                else:
                    bad = (i not in core and not needed) or sum(
                        M[i][j] for j in fixed[g] if j in free
                    ) > extra
                if bad:
                    masks[i] ^= 1 << g
                    changed = True
                    if not masks[i]:
                        return None
    return tuple(masks)


def families(root, ks=range(15, 27)):
    graph, ds, models, values, certs = init(root)
    out = {k: [] for k in ks}
    for ib, (b, dom) in enumerate(ds.items()):
        model = models[b]
        ids, M, H, S = model
        ix = {frozenset(graph[x]): i for i, x in enumerate(ids) if i >= 48}
        order = [
            ids.index(next(iter(dom[x]))) if len(dom[x]) == 1 else ix[frozenset(graph[x])] for x in graph
        ]
        assert [order.count(i) for i in range(len(ids))] == S
        # The same 172 twin classes may be kept together across this whole segment.
        twins = {}
        for i, x in enumerate(graph):
            twins.setdefault(frozenset(graph[x]), set()).add(order[i])
        assert len(twins) == 172 and all(len(v) == 1 for v in twins.values())
        for k in ks:
            W, B, d = certs[k, b]
            budget = k * B + d * values[k] - sum(W)
            pat = pattern(model, budget, B, d, W, graph, dom)
            if budget < 0:
                print("K", k, "branch", ib, "excluded by price", flush=True)
                continue
            ct = 0
            before = len(out[k])
            for book in covers(pat, k, budget, W):
                ct += 1
                m = project(model, book, values[k])
                if m is not None:
                    out[k].append((tuple(m[i] for i in order), tuple(t for _, t in book), ib))
            print(
                "K",
                k,
                "branch",
                ib,
                "patterns",
                len(pat),
                "covers",
                ct,
                "retained",
                len(out[k]) - before,
                flush=True,
            )
    assert all(out.values())
    return out


def core_positions(root):
    from independent import load, branch_domains

    graph, names = load(Path(root).resolve())
    ds = branch_domains(graph, names)
    all_core = {
        tuple(i for i, x in enumerate(graph) if x in names and sum(v == {x} for v in d.values()) == 1)
        for d in ds.values()
    }
    assert len(all_core) == 1
    (core,) = all_core
    assert len(core) == 32
    return list(core)


def transition(A, B, core):
    """Lower bound from two retained projected families."""
    a, c0, _ = A
    b, c1, _ = B
    k = len(c0)
    m = len(c1)
    assert k > m and sum(c0) == sum(c1) == 32
    x = np.array(a)
    y = np.array(b)
    x[core] = 0
    y[core] = 0
    # Flexible at both ends is credited one stay for free. Every other
    # non-core record can contribute to at most one matched pair.
    exclusive = (x & (x - 1) == 0) | (y & (y - 1) == 0)
    stay = (x[exclusive, None] & (1 << np.arange(k)) > 0).astype(np.int64).T @ (
        y[exclusive, None] & (1 << np.arange(m)) > 0
    )
    left = np.array(a)[core, None] & (1 << np.arange(k)) > 0
    right = np.array(b)[core, None] & (1 << np.arange(m)) > 0
    common = left.astype(np.int64).T @ right
    stay += np.minimum(common, np.minimum(np.array(c0)[:, None], np.array(c1)))
    # The unmatched old parents correspond to zero columns. Use the integer
    # cycle test independently of the assignment optimizer.
    score, _ = reduced_cost(np.pad(-stay, ((0, 0), (0, k - m))))
    return int(exclusive.sum() + score)


def solve(root):
    f = families(root)
    core = core_positions(root)
    expected = {16: 10, 17: 7, 18: 23, 19: 6, 20: 5, 21: 5, 22: 4, 23: 4, 24: 4, 25: 3, 26: 3}
    dp = np.zeros(len(f[15]), dtype=int)
    for k in range(16, 27):
        costs = np.array([[transition(a, b, core) for b in f[k - 1]] for a in f[k]])
        dp = (costs + dp).min(axis=1)
        print("PASS K", k, "step lower", costs.min(), "joint lower to K=15", dp.min(), flush=True)
        assert costs.min() == expected[k]
    assert dp.min() == 76
    print("PASS projected lower bound 26 -> 15 is 76. Attainment is not claimed.")
    return f


if __name__ == "__main__":
    solve(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3])
