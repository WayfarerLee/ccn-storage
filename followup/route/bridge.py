"""Bound movement from the fixed origin using a relaxation with sampled stages.
Rebuild sparse integer inequalities and verify nonnegative integer multipliers.
No LP optimizer is used in normal verification. See README_KO.md.
"""
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from itertools import product
import json, hashlib, sys
from pathlib import Path
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent


def bits(m):
    m = int(m)
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m -= b


def matrix(K, records):
    groups = sorted(Counter(zip(*records)).items())
    cost = []
    I = []
    J = []
    B = []

    def variable(w=0):
        i = len(cost)
        cost.append(w)
        return i

    def inequality(items, b=1, r=-1):
        i = len(B)
        I.extend([i] * len(items))
        J.extend(items)
        if isinstance(r, list):
            I.extend([i] * len(r))
            J.extend([~v for v in r])
        elif r != -1:
            I.append(i)
            J.append(~r)
        B.append(b)

    X = []
    for a, b in zip(K, K[1:]):
        xs = [[variable() for j in range(b)] for i in range(a)]
        X.append(xs)
        for vals in xs:
            inequality(vals)
        for vals in zip(*xs):
            inequality(vals)
    Z = {}
    for i in range(len(K) - 2):
        for z in range(i + 2, len(K)):
            xs = [[variable() for j in range(K[z])] for a in range(K[i])]
            Z[i, z] = xs
            for vals in xs:
                inequality(vals)
            for vals in zip(*xs):
                inequality(vals)
    for t, w in groups:
        dom = [list(bits(a)) for a in t]
        loc = []
        for j, ds in enumerate(dom):
            if len(ds) > 1 and 0 < j < len(t) - 1:
                h = {v: variable() for v in ds}
                inequality(list(h.values()))
            else:
                h = {}
            loc.append(h)
        use = []
        for i, x in enumerate(X):
            if len(dom[i]) == len(dom[i + 1]) == 1:
                q = x[dom[i][0]][dom[i + 1][0]]
                cost[q] += w
                use.append([q])
                continue
            y = {(a, b): variable(w) for a in dom[i] for b in dom[i + 1]}
            use.append(list(y.values()))
            for (a, b), v in y.items():
                inequality([v], 0, x[a][b])
            for c in loc[i]:
                inequality([y[c, b] for b in dom[i + 1]], 0, loc[i][c])
            for c in loc[i + 1]:
                inequality([y[a, c] for a in dom[i]], 0, loc[i + 1][c])
            if not loc[i] and not loc[i + 1]:
                inequality(list(y.values()))
        for (i, z), xs in Z.items():
            # If all successive edges are retained, endpoints are matched.
            inequality(sum(use[i:z], []), z - i - 1, [xs[a][b] for a in dom[i] for b in dom[z]])
    J = np.array(J)
    A = coo_matrix(
        (np.where(J < 0, -1, 1), (I, np.where(J < 0, ~J, J))), shape=(len(B), len(cost)), dtype=np.int64
    ).tocsr()
    B = np.array(B)
    C = np.array(cost)
    return A, B, C


SCALE = 1000000
CHAINS = [
    (49, 19, 18, 17),
    (49, 19, 18, 17, 16),
    (49, 19, 18, 17, 16, 14),
    (49, 19, 18, 17, 16, 12),
    (49, 19, 18, 17, 16, 15, 12, 11),
]


def check(K, records, u):
    A, B, C = matrix(K, records)
    assert u.shape == B.shape and u.dtype == np.int64 and min(u) >= 0 and max(u) <= 10**10
    # All variables are in [0,1]. Exact positive residual replaces any missing
    # dual weight. The bounds here keep every reduction below signed int64.
    assert A.nnz < 2000000 and len(B) < 200000 and len(C) < 100000
    assert max(B) <= 8 and min(B) >= 0 and max(C) <= 767 and max(abs(A.data)) <= 1
    gap = np.maximum(0, C * SCALE - A.T @ u)
    assert int(max(gap)) * len(gap) < 10**18
    reward = (int(u @ B) + int(gap.sum())) // SCALE
    return 767 * (len(K) - 1) - reward


def key(K, rows):
    return "-".join(map(str, K)) + "-" + hashlib.sha256(np.asarray(rows, dtype="<i8").tobytes()).hexdigest()


def encode(u):
    return [[int(j), int(u[j])] for j in np.flatnonzero(u)]


def decode(data):
    n, terms = data
    assert type(n) == int and 1 <= n <= 200000
    u = np.zeros(n, dtype=np.int64)
    for j, w in terms:
        assert type(j) == type(w) == int and 0 <= j < n and 0 < w <= 10**10 and u[j] == 0
        u[j] = w
    return u


def project(k, rows, H):
    # Normalize by the first occurrence among the 16 fixed anchor IDs.
    # The remaining groups can be permuted arbitrarily. Take the union across
    # all representatives with the same anchor partition, not one chosen plan.
    groups = {}
    for row in rows:
        row = np.asarray(row, dtype=np.int64)
        assert len(row) == 767 and min(row) > 0 and max(row) < 1 << k
        rank = {}
        for x in row[H]:
            assert int(x).bit_count() == 1
            rank.setdefault(int(x), len(rank))
        signature = tuple(rank[x] for x in row[H])
        rest = (1 << k) - (1 << len(rank))
        masks = np.where(row & ~sum(rank), rest, 0)
        for x, y in rank.items():
            masks |= ((row & x) > 0).astype(np.int64) << y
        assert np.all(masks)
        groups[signature] = groups.get(signature, 0) | masks
    return list(groups.values())


def masks(root, f, reps, middle):
    iso = root / "followup/isolation"
    sys.path.insert(0, str(iso))
    from independent import load, branch_domains, rows
    from verify_exact5_11 import contract

    g, a = load(root)
    ids = list(g)
    orders = [contract(g, a, v)[0][:16] for v in branch_domains(g, a).values()]
    assert all(u == orders[0] for u in orders)
    H = [ids.index(x) for x in orders[0]]
    tw = {frozenset(g[ids[r]]): i for i, r in enumerate(reps)}
    ix = [tw[frozenset(g[x])] for x in ids]
    origin = rows(root / "certificates/allocations/minimum.csv")
    assert [r["id"] for r in origin] == ids
    S = {49: [np.array([1 << (int(r["K49"]) - 1) for r in origin])]}
    for k in range(11, 15):
        S[k] = project(k, np.array(f[k])[:, ix], H)
    for k in range(15, 27):
        S[k] = project(k, [t[0] for t in middle[k]], H)
    return S


def direct(S, k):
    base = np.array([int(a).bit_length() - 1 for a in S[49][0]])
    costs = []
    for row in S[k]:
        stay = ((row[:, None] & (1 << np.arange(k))) != 0).T @ np.eye(49, dtype=int)[base]
        cost = 767 - int(stay[linear_sum_assignment(stay, maximize=True)].sum())
        costs.append(cost)
    return min(costs)


def transfer(f, size, k):
    # A class flexible on both sides is optimistically retained at no cost.
    x = np.asarray(f[k])
    y = np.asarray(f[k - 1])
    s = np.asarray(size)
    mx = (x[:, :, None] & (1 << np.arange(k))) != 0
    my = (y[:, :, None] & (1 << np.arange(k - 1))) != 0
    multi = my.sum(-1) > 1
    lower = 767
    for i, a in enumerate(mx):
        both = multi & (a.sum(-1) > 1)
        weights = (my * (s * ~both)[:, :, None]).transpose(0, 2, 1) @ a
        for mat, b in zip(weights, both @ s):
            lower = min(lower, 767 - int(b) - int(mat[linear_sum_assignment(mat, maximize=True)].sum()))
    return lower


def regenerate(S, out):
    # Optional rediscovery. The optimum basis need not be identical.
    files = {}
    for K in CHAINS:
        for rows in product(*(S[k] for k in K)):
            A, B, C = matrix(K, rows)
            ans = linprog(-C, A_ub=A, b_ub=B, method="highs-ipm")
            assert ans.success
            u = np.maximum(0, np.rint(-ans.ineqlin.marginals * SCALE)).astype(np.int64)
            files[key(K, rows)] = [len(u), encode(u)]
            print(K, check(K, rows, u), flush=True)
    with Path(out).open("x", encoding="ascii") as fp:
        json.dump(files, fp, separators=(",", ":"))


def audit(root, f, size, reps, middle, dp4, exact):
    S = masks(root, f, reps, middle)
    bank = json.loads((HERE / "bridge.json").read_text(encoding="ascii"))
    # Prefix optima are checked separately before calling this function.
    bound = {
        k: (
            50 - k
            if k >= 38
            else 88 - 2 * k
            if k >= 34
            else 38
            if k == 33
            else 70 + 2 * (32 - k)
            if k >= 28
            else 101
        )
        for k in range(27, 49)
    }
    for k in range(26, 10, -1):
        bound[k] = direct(S, k)
    for K in CHAINS:
        values = []
        for rows in product(*(S[k] for k in K)):
            u = decode(bank.pop(key(K, rows)))
            values.append(check(K, rows, u))
        print("PASS sampled stages", K, "bounds", values, flush=True)
        bound[K[-1]] = max(bound[K[-1]], min(values))
    assert not bank and bound[11] == 466
    # Necessary per-step bounds also tested by middle.solve().
    step = {27: 3, 17: 7, 18: 23, 19: 6, 20: 5, 21: 5, 22: 4, 23: 4, 24: 4, 25: 3, 26: 3, 16: 10}
    for k in range(26, 10, -1):
        bound[k] = max(bound[k], bound[k + 1] + step.get(k + 1, 1))
    f = dict(f)
    f[4] = [tuple(1 << (x[j] - 1) for j in reps) for x in dp4]
    for k in range(11, 4, -1):
        term = transfer(f, size, k)
        print("PASS transition lower", k, "->", k - 1, term)
        bound[k - 1] = bound[k] + term
    for k, v in [(4, 105), (3, 328), (2, 208)]:
        bound[k - 1] = bound[k] + v
    bound[1] = max(bound[1], bound[11] + exact[11])
    return bound
