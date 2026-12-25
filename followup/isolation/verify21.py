"""Exact integer certificate for Phi_21 on the 767-record baseline. Supply repository root as argv[1]."""
import sys, csv, json, itertools, hashlib
from pathlib import Path
from collections import defaultdict, Counter

if not __debug__:
    raise SystemExit("Do not use -O")
here = Path(__file__).resolve().parent
repo = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(repo))
import numpy as np
from ccn.conflict import leaves, lines
from ccn.data import IDS, POSITION
from ccn.graph import graph

E = graph()
assert E.shape == (767, 767) and np.array_equal(E, E.T) and not E.diagonal().any() and E.sum() == 201324
found, names = leaves()
assert set(found) == {("T0752",), ("T0798", "T0681"), ("T0798", "T0738")}
prices = json.loads((repo / "certificates/conflict.json").read_text(encoding="utf8"))
assert all((286, 10) in m for m in lines().values())


def mask(idx):
    return sum(1 << i for i in idx)


def prove(key):
    D = found[key]
    (cert,) = [c for c in prices if tuple(c["branch"]) == key and c["limit"] == 10]
    items = [[i for i, s in enumerate(D) if s == {k}] for k in range(48)] + [
        [POSITION[s]] for s in cert["record_prices"]
    ]
    weights = [cert["compartment_prices"][IDS[i]] for i in names] + list(cert["record_prices"].values())
    assert sum(weights) == 286 and all(x == 1 for x in weights[48:])
    assert len(set(sum(items, []))) == sum(map(len, items))
    A = {i for i in range(48) if weights[i] > 4}
    C = set(range(48)) - A
    U = set(range(48, len(items)))
    assert len(C) == 32 and all(weights[i] == 4 for i in C)
    cost = [[int(E[np.ix_(a, b)].sum()) for b in items] for a in items]
    assert not any(cost[i][i] for i in range(len(items)))
    assert all(cost[i][j] == 1 for i, j in itertools.combinations(C, 2))
    # Any positive auxiliary has <=3 zero-cost core neighbours, so a core-only block of size >=4
    # receives no extra positive gain. Six or more core nodes therefore cannot meet the target.
    zeros = {u: sum(cost[u][i] == 0 for i in C) for u in U}
    assert max(zeros.values()) <= 3

    def expand(chosen, active, net):
        assert net <= 10
        if net == 10:
            yield chosen
        if net + sum(v for _, v in active) < 10:
            return
        for pos, (j, v) in enumerate(active):
            # Marginal zero is kept. A negative marginal cannot occur in any maximizer:
            # interactions are nonnegative costs, and dropping that item would exceed the proven cap.
            yield from expand(
                chosen + (j,),
                [(z, w - cost[j][z]) for z, w in active[pos + 1 :] if w >= cost[j][z]],
                net + v,
            )

    short = []
    for r in range(1, 4):
        for seq in itertools.combinations(sorted(C), r):
            gains = [(u, 1 - sum(cost[u][i] for i in seq)) for u in sorted(U)]
            short.extend(expand(seq, [(u, a) for u, a in gains if a >= 0], 4 * r - r * (r - 1) // 2))
    m0 = min([4] + [len(C.intersection(x)) for x in short])
    optional = set.union({u for u, z in zeros.items() if z >= 3}, *(U.intersection(q) for q in short))
    assert m0 >= 3
    # For r=4, only auxiliary records with at least three zeros can join.
    # For r=5 none can join. Each specialization below is a necessary condition.
    cols = []
    order = sorted(A) + sorted(C) + sorted(U)
    for pos, i in enumerate(sorted(A)):
        for q in expand(
            (i,),
            [(j, weights[j] - cost[i][j]) for j in order[pos + 1 :] if weights[j] >= cost[i][j]],
            weights[i],
        ):
            fixed = set(q) - U
            if all(any(k in D[items[u][0]] and cost[u][k] == 0 for k in fixed) for u in U.intersection(q)):
                cols.append(q)
    # Select only one unpriced record per equal neighbourhood for this relaxation.
    unpriced = set(range(len(IDS))) - set(sum(items, []))
    free = list({E[v].tobytes(): v for v in sorted(unpriced)}.values())
    must = A | (U - optional)
    rows = defaultdict(list)
    bits = [mask(q) for q in cols]
    allowed = []
    for j, q in enumerate(cols):
        for item in q:
            rows[item].append(j)
        all_ids = sum([items[i] for i in q], [])
        anchors = set(q) - U
        allowed.append(mask(i for i, v in enumerate(free) if D[v] & anchors and not E[v, all_ids].any()))
    priority = sorted(must, key=lambda i: (len(rows[i]), i))
    after = [0] * (len(priority) + 1)
    for r in range(len(priority) - 1, -1, -1):
        after[r] = after[r + 1]
        for j in rows[priority[r]]:
            after[r] |= allowed[j]
    hist = Counter()
    domain = [D[v] & C for v in free]
    small = lambda m: mask(i for i, s in enumerate(domain) if len(s) < m)
    mC = mask(C)
    mU = mask(U)

    def colorable(choices):
        if not choices:
            return True
        i = min(choices, key=lambda a: (choices[a].bit_count(), a))
        avail = choices.pop(i)
        while avail:
            bit = avail & -avail
            avail ^= bit
            others = {v: (w & ~bit if E[free[v], free[i]] else w) for v, w in choices.items()}
            if all(others.values()) and colorable(others):
                return True
        return False

    def cover(pos, used, selected, can):
        hist["visited"] += 1
        while pos < len(priority) and used >> priority[pos] & 1:
            pos += 1
        if required & ~(can | after[pos]):
            hist["no_domain_early"] += 1
            return
        if pos < len(priority):
            for j in rows[priority[pos]]:
                if not bits[j] & used:
                    cover(pos + 1, used | bits[j], selected + (j,), can | allowed[j])
            return
        count = 21 - len(selected)
        remaining = mC & ~used
        n = remaining.bit_count()
        if count < 0 or not count * m0 <= n <= 5 * count:
            hist["capacity"] += 1
            return
        min_size = max(m0, n - 5 * (count - 1))
        if (not count or min_size >= 5) and (mU & ~used):
            hist["aux_capacity"] += 1
            return
        # Each residual block can use only remaining core anchors.
        cond = [
            i for i, q in enumerate(domain) if not count or (remaining & mask(q)).bit_count() < min_size
        ]
        choices = {i: mask(h for h, j in enumerate(selected) if allowed[j] >> i & 1) for i in cond}
        if not all(choices.values()):
            hist["no_domain"] += 1
            return
        if not colorable(choices):
            hist["list_coloring"] += 1
            return
        hist["undecided"] += 1

    required = small(m0)
    cover(0, 0, (), 0)
    print(
        "BRANCH",
        *key,
        "forced",
        sum(len(x) == 1 for x in D),
        "tight_special",
        len(cols),
        "min_core",
        m0,
        "short",
        len(short),
        "tested",
        dict(hist)
    )
    if hist["undecided"]:
        raise ValueError("Equality not excluded")


for key in found:
    prove(key)
print("NO 76-COST SOLUTION. Lower bound at least 77.")
# Verify the stored 767-record witnesses and the earlier integer lower bounds.
archive = sum(
    [
        json.loads((here / ("conflict_" + name + ".json")).read_text(encoding="utf-8-sig"))
        for name in ("phi", "more", "extra")
    ],
    [],
)


def extra_bound(d, cert):
    assert cert["factor"] == 1 and cert["beta"] in (6, 10, 15, 21, 28, 36)
    v = [[i for i, s in enumerate(d) if s == {k}] for k in range(48)] + [
        [POSITION[a]] for a in cert["supplement"]
    ]
    assert len(set(sum(v, []))) == sum(map(len, v))
    assert set(cert["anchor"]) == {IDS[i] for i in names}
    weights = [cert["anchor"][IDS[i]] for i in names] + list(cert["supplement"].values())
    assert all(type(w) == int and w >= 0 for w in weights)
    matrix = [[int(E[np.ix_(a, b)].sum()) for b in v] for a in v]
    assert all(row[j] == 0 for j, row in enumerate(matrix))
    limit = cert["beta"]
    # Bound a clique by taking descending residual weights and subtracting at least one per pair.
    core = [j for j, i in enumerate(names) if prices[0]["compartment_prices"][IDS[i]] == 4]
    assert all(matrix[i][j] >= 1 for i, j in itertools.combinations(core, 2))

    def dfs(value, rest, c):
        bound = sum(max(0, a - m) for m, a in enumerate(sorted(c, reverse=True)))
        if value + bound + sum(vv for _, vv in rest) <= limit:
            return
        if not rest:
            raise ValueError("certificate inconclusive")
        i, x = rest[0]
        dfs(
            value + x,
            [(j, y - matrix[i][j]) for j, y in rest[1:] if y > matrix[i][j]],
            [y - matrix[i][j] for j, y in zip(core, c)],
        )
        dfs(value, rest[1:], c)

    others = sorted([(i, v) for i, v in enumerate(weights) if i not in core], key=lambda a: -a[1])
    dfs(0, others, [weights[i] for i in core])
    return sum(weights), limit


slopes = {
    key: [extra_bound(d, c) for c in archive if tuple(filter(None, c["branch"])) == key]
    for key, d in found.items()
}
assert len(archive) == 18 and all(len(q) == 6 for q in slopes.values())
rows = list(csv.DictReader((here / "witnesses_16_21.csv").open(encoding="utf-8-sig")))
assert [r["target_id"] for r in rows] == IDS
for k in range(16, 22):
    g = np.array([int(r["group" + str(k)]) for r in rows])
    z = np.array([int(r["color" + str(k)]) for r in rows])
    assert (
        len(set(g)) == k and len(set(z)) == len(set(zip(g, z))) == 48 and not (E & (z[:, None] == z)).any()
    )
    upper = int((E & (g[:, None] == g)).sum() // 2)
    lower = min(max(a - k * b for a, b in pairs) for pairs in slopes.values())
    print(
        "K",
        k,
        "rechecked_price_bound",
        lower,
        "bound_before_16_20_exclusion",
        lower + (k == 21),
        "verified_feasible",
        upper,
    )
    assert upper == [195, 162, 135, 111, 92, 77][k - 16]
    if k == 21:
        assert upper == 77 and lower == 76
print("PASS Phi(21)=77 under baseline 48-cell refinement, six upper bounds and eighteen dual checks")
