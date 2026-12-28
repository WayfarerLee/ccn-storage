"""Audit the unweighted mean C.H.I. minimum for the public three-group problem.

From repository root: python -B followup/mean/verify.py .
Only NumPy, the published inputs and a small integer certificate are needed.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import csv
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SCALE = 10**7
DEN = SCALE**2
N = 767
M = 267


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def inputs(root):
    src = read(root / "data/materials.csv")
    ids = [row["id"] for row in src]
    require(len(set(ids)) == len(ids) == N, "record IDs")
    records = [list(map(int, row["groups"].split(";"))) for row in src]
    rules = {}
    grades = {"Compatible": 0, "Caution": 1, "Incompatible": 2}
    for row in read(root / "data/group_pairs.csv"):
        x, y = int(row["group_a"]), int(row["group_b"])
        require((x, y) not in rules, "duplicate grade")
        rules[x, y] = rules[y, x] = grades[row["compatibility"]]
    require(len(rules) == 68**2, "group pair count")
    mat = [bytearray(N) for _ in ids]
    for i, j in combinations(range(N), 2):
        mat[i][j] = mat[j][i] = max(rules[x, y] for x in records[i] for y in records[j])
    # First occurrence in materials.csv defines the order used by the Gram certificate.
    types = {}
    index = [types.setdefault(bytes(row), len(types)) for row in mat]
    require(len(types) == M, "number of identical-row classes")
    rep = [index.index(t) for t in range(M)]
    weight = [[mat[i][j] for j in rep] for i in rep]
    require(all(weight[i][i] == 0 for i in range(M)), "nonzero diagonal")
    require(all(weight[x][y] == mat[i][j] for i, x in enumerate(index)
                for j, y in enumerate(index)), "compressed graph")
    size = [index.count(i) for i in range(M)]
    degree = [sum(row) for row in types]
    total = sum(map(sum, mat)) // 2
    require(total == 270493, "total 2I+C")
    return ids, mat, index, size, degree, weight, total


def witness(root, ids, mat, k):
    rows = read(root / "certificates/allocations/other.csv")
    assignment = {row["id"]: int(row[f"mean_K{k}"]) for row in rows}
    require(len(rows) == N and assignment.keys() == set(ids), "witness IDs")
    require(set(assignment.values()) == set(range(1, k + 1)), "K nonempty groups")
    blocks = []
    for group in range(1, k + 1):
        members = [i for i, key in enumerate(ids) if assignment[key] == group]
        counts = Counter(mat[i][j] for i, j in combinations(members, 2))
        blocks.append((len(members), counts[2], counts[1]))
    scores = [Fraction(100 * (2 * i + c), n * (n - 1)) for n, i, c in blocks if n > 1]
    return sum(scores) / len(scores), sorted(blocks, reverse=True)


def certify_gram(size, weight, path):
    """Check A/2 >= (p1^T+1p^T+BB^T+lambda diag(1/a)) / DEN entrywise."""
    with np.load(path, allow_pickle=False) as data:
        require(set(data.files) == {"B", "p", "alpha", "tangents"}, "Gram fields")
        B, p, lam, tangents = (data[name] for name in ("B", "p", "alpha", "tangents"))
        for arr, shape in [(B, (M, M)), (p, (M,)), (lam, ()), (tangents, (1, M))]:
            require(arr.shape == shape and arr.dtype == np.int64, "certificate type")
    # Only this product uses fixed-width arithmetic. Check every partial dot product.
    vmax = max(abs(int(B.min())), abs(int(B.max())))
    require(M * vmax**2 < 2**63, "Gram product may overflow")
    gram = B @ B.T
    p, lam = p.tolist(), int(lam)
    require(lam <= 0, "sign of diagonal correction")
    for i in range(M):
        for j in range(i, M):
            rem = (DEN // 2) * weight[i][j] - int(gram[i, j]) - p[i] - p[j]
            require(size[i] * rem >= (lam if i == j else 0), "invalid Gram support")
    # t has denominator SCALE. The stored tangent has denominator 1000.
    t = [v * (SCALE // 1000) for v in tangents[0].tolist()]
    projection = [sum(x * y for x, y in zip(row, t)) for row in B.tolist()]
    return p, lam, projection, sum(v * v for v in t)


def medium_bound(s, index, degree, total, cert):
    """For the two smaller blocks use alpha <= s(s-1)/(u-2), where u=N-s."""
    p, lam, proj, norm = cert
    u = N - s
    d = s * (s - 1)
    alpha = min(1100, d // (u - 2))
    # Multiply by DEN*u. All operations below are Python integers.
    const = u * (DEN * total + (u + 2 * alpha) * lam) - (u + alpha) * norm
    linear = [u * (2 * (u + alpha) * p[i] - DEN * degree[i]) +
              2 * (u + alpha) * proj[i] for i in range(M)]
    lowest = sum(sorted(linear[i] for i in index)[:u])
    return Fraction(100 * (const + lowest), 3 * d * DEN * u)


def upper_dp(size, weight, gain, penalty, order):
    """An upper bound for selecting whole classes. Keep the best bound per size."""
    earlier = []
    best = {0: 0}
    for i in order:
        # Of r earlier records, at most z have cost 0, at most h cost <= 1.
        z = sum(size[j] for j in earlier if weight[i][j] == 0)
        h = sum(size[j] for j in earlier if weight[i][j] <= 1)
        nxt = best.copy()
        for r, val in best.items():
            mandatory = max(0, r - z) + max(0, r - h)
            take = val + size[i] * (gain[i] - penalty * mandatory)
            target = r + size[i]
            if target not in nxt or take > nxt[target]:
                nxt[target] = take
        earlier.append(i)
        best = nxt
    return max(best.values())


def prove_cap(size, weight, degree, gain, penalty, cap):
    """Prove gain.x - penalty*Z(x) <= cap without a cardinality condition."""
    leaves = 0

    def visit(g, fixed, depth):
        nonlocal leaves
        require(fixed <= cap and depth <= 12, "price certificate failed")
        active = [i for i, value in enumerate(g) if value > 0]
        if fixed + sum(g[i] * size[i] for i in active) <= cap:
            leaves += 1
            return
        for desc in (True, False):
            order = sorted(active, key=lambda i: degree[i], reverse=desc)
            if fixed + upper_dp(size, weight, g, penalty, order) <= cap:
                leaves += 1
                return
        pivot = max(active, key=lambda i: size[i] * g[i])
        skip = g.copy()
        skip[pivot] = 0
        visit(skip, fixed, depth + 1)
        take = [v - penalty * size[pivot] * w for v, w in zip(skip, weight[pivot])]
        visit(take, fixed + size[pivot] * g[pivot], depth + 1)

    visit(gain, 0, 0)
    return leaves


def prices(size, weight, degree):
    """Derive upper bounds on the savings outside the largest block."""
    leaves = 0

    def test(gain, penalty, cap):
        nonlocal leaves
        leaves += prove_cap(size, weight, degree, gain, penalty, cap)
        return cap

    # A common penalty of 48 is available when both small blocks are small enough.
    common = []
    pivot, other = 16, 28
    for mu, one, restricted, opposite in [(560, 15249, 13300, 14421),
                                           (650, 13179, 11166, 12351)]:
        g = [v - mu for v in degree]
        fixed = size[pivot] * g[pivot]
        g[pivot] = 0
        charge = [size[pivot] * w for w in weight[pivot]]
        require(all(v <= 48 * cost for v, cost in zip(g, charge)), "pivot companion")
        omit = g.copy()
        omit[other] = 0
        none = test(g, 48, one) + test(omit, 48, restricted)
        used = fixed + test([v - cost for v, cost in zip(g, charge)], 48, opposite)
        common.append((mu, max(none, used)))
    g = [v - 500 for v in degree]
    narrow = test(g, 141, 16629)
    split = [(k, test(g, k, upper) + narrow) for k, upper in [(19, 19500), (22, 18504)]]
    return common, split, leaves


def unique_corner(size, weight, degree, common):
    """At s=726 every equality corner has one block {16} and one {0, 28}."""
    pivot = 16
    require(size[pivot] == 18 and degree[pivot] == 1348 and
            size[0] == 9 and size[28] == 14, "equality classes")
    require(common[0] == (560, 28605) and 15249 + 13300 < 28605,
            "strict bound in the no-pivot case")
    require(all(degree[i] - 560 < 48 * 18 * weight[pivot][i]
                for i in range(M) if i != pivot), "pivot cannot have a companion")
    gain = [v - 560 - 18 * w for v, w in zip(degree, weight[pivot])]
    gain[pivot] = 0
    leaves = 0
    for i in (0, 28):
        omitted = gain.copy()
        omitted[i] = 0
        leaves += prove_cap(size, weight, degree, omitted, 48, 14420)
    require(weight[0][28] == 0 and gain[0] * size[0] + gain[28] * size[28] == 14421,
            "opposite side score")
    require(all(gain[i] < 48 * (size[0] * weight[0][i] + size[28] * weight[28][i])
                for i in range(M) if i not in (0, 16, 28)), "opposite side companion")
    return leaves


def large_bound(s, total, common, split):
    """Enumerate all t>=r>=1 for a given largest size s."""
    d = s * (s - 1)
    u = N - s
    worst = None
    count = 0
    for t in range((u + 1) // 2, u):
        r = u - t
        # Z(x+y) already contains both within-block costs once.
        if d >= 47 * t * (t - 1):
            saving = min(mu * u + extra for mu, extra in common)
        else:
            require(d >= 140 * r * (r - 1), "narrow-block penalty unavailable")
            options = [extra for k, extra in split if d >= (k - 1) * t * (t - 1)]
            require(bool(options), "wide-block penalty unavailable")
            saving = 500 * u + min(options)
        worst = saving if worst is None else max(worst, saving)
        count += 1
    return Fraction(100 * (total - worst), 3 * d), count


def run(root):
    ids, mat, index, size, degree, weight, total = inputs(root)
    upper, blocks = witness(root, ids, mat, 3)
    require(blocks == [(726, 76674, 65580), (23, 0, 0), (18, 0, 0)], "K3 witness")
    cert = certify_gram(size, weight, HERE / "mean3.npz")
    p, lam = cert[:2]
    trace = 2 * sum(p[i] for i in index) + 3 * lam
    common, split, leaves = prices(size, weight, degree)
    lower = {}
    triples = 0
    for s in range((N + 2) // 3, N - 1):
        if s <= 460:
            lower[s] = Fraction(100 * trace, 3 * DEN * (s - 1))
        elif s <= 621:
            lower[s] = medium_bound(s, index, degree, total, cert)
        else:
            lower[s], count = large_bound(s, total, common, split)
            triples += count
    require(len(lower) == 510 and min(lower.values()) == upper, "K3 lower vs upper")
    require([s for s, b in lower.items() if b == upper] == [726], "tight largest size")
    # For s=726, all possible t,r use the common 48-penalty bound.
    require(726 * 725 > 47 * 40 * 39, "penalty at equality")
    require(Fraction(100 * (total - 560 * 41 - 28605), 3 * 726 * 725) == upper,
            "equality requires the common cap to be tight")
    tie_leaves = unique_corner(size, weight, degree, common)
    print("PASS K=3 mean CHI", upper, "sizes", len(lower), "triples", triples,
          "price leaves", leaves, "blocks (size,I,C)", blocks)
    print("PASS unique K=3 partition up to labels, extra price leaves", tie_leaves)
    for k in (4, 5):
        score, groups = witness(root, ids, mat, k)
        print("K", k, "witness only, no optimality claim:", score, groups)


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd())
