"""Independent 21-group equality-case exhaustion. Python >=3.10, standard library only."""
import csv, json, sys, hashlib, itertools, collections
from pathlib import Path

if not __debug__:
    raise SystemExit("assertions required")
if len(sys.argv) not in (2, 3):
    raise SystemExit("Usage: python -B crosscheck.py PUBLIC_REPO [WITNESS_CSV]")
root = Path(sys.argv[1])
here = Path(__file__).resolve().parent


def read(p):
    print(p.name, hashlib.sha256(p.read_bytes()).hexdigest())
    if p.suffix == ".json":
        return json.loads(p.read_text(encoding="utf-8-sig"))
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def bits(m):
    while m:
        x = m & -m
        yield x.bit_length() - 1
        m ^= x


def mask(a):
    return sum(1 << i for i in a)


pairs = lambda l: itertools.combinations(l, 2)
mat = read(root / "data/materials.csv")
rules = read(root / "data/group_pairs.csv")
rel = {
    tuple(sorted((int(z["group_a"]), int(z["group_b"])))): z["compatibility"] == "Incompatible"
    for z in rules
}
assert len(rel) == len(rules) == 2346 and all(
    v["compatibility"] in {"Incompatible", "Compatible", "Caution"} for v in rules
)
G = {r["id"]: tuple(map(int, r["groups"].split(";"))) for r in mat}
assert len(G) == len(mat) == 767
adj = {n: set() for n in G}
for x, y in pairs(G):
    if any(rel[tuple(sorted((i, j)))] for i in G[x] for j in G[y]):
        adj[x].add(y)
        adj[y].add(x)
assert sum(map(len, adj.values())) == 2 * 100662
rows = read(Path(sys.argv[2]) if len(sys.argv) > 2 else here / "witnesses_16_21.csv")
assert len(rows) == len(G) and {r["target_id"] for r in rows} == set(G)
for k in range(16, 22):
    group = {r["target_id"]: int(r["group" + str(k)]) for r in rows}
    color = {r["target_id"]: int(r["color" + str(k)]) for r in rows}
    assert len(set(group.values())) == k and len(set(color.values())) == 48
    assert len(set(zip(group.values(), color.values()))) == 48
    assert not any(color[i] == color[j] for i in G for j in adj[i])
    cost = sum(group[i] == group[j] for i in G for j in adj[i]) // 2
    assert cost == [195, 162, 135, 111, 92, 77][k - 16]
    print("feasible", k, cost)
certs = [c for c in read(root / "certificates/conflict.json") if c["limit"] == 10]
names = sorted(certs[0]["compartment_prices"])
assert len(names) == 48 and all(x in adj[y] for x, y in pairs(names))


def propagate(d, changed=None):
    # Start with all fixed records, or only newly fixed ones in an already reduced array.
    pending = collections.deque((x for x in G if d[x].bit_count() == 1) if changed is None else changed)
    while pending:
        x = pending.popleft()
        bit = d[x]
        for y in adj[x]:
            if d[y] & bit:
                d[y] ^= bit
                if not d[y]:
                    return
                if d[y].bit_count() == 1:
                    pending.append(y)
    return d


def close(d):
    d = propagate(d)
    while d:
        reject = {
            x: mask(i for i in bits(m) if not propagate({**d, x: 1 << i}, [x]))
            for x, m in d.items()
            if 1 < m.bit_count() <= 3
        }
        if not any(reject.values()):
            return d
        for x, m in reject.items():
            d[x] ^= m
            if not d[x]:
                return
        d = propagate(d)


def split(d, branch=()):
    if d is None:
        return
    if not branch:
        x = "T0025"
    elif branch == ("T0798",):
        x = "T0089"
    else:
        yield branch, d
        return
    for k in bits(d[x]):
        yield from split(close({**d, x: 1 << k}), branch + (names[k],))


def work(branch, d, c):
    blocks = [[x for x in G if d[x] == 1 << j] for j in range(48)] + [[x] for x in c["record_prices"]]
    labels = names + list(c["record_prices"])
    w = [c["compartment_prices"][x] for x in names] + list(c["record_prices"].values())
    assert len(set(sum(blocks, []))) == sum(map(len, blocks))
    assert all(all(x not in adj[y] for x, y in pairs(q)) for q in blocks)
    assert sum(w) == 286 and all(type(x) is int and x > 0 for x in w)
    core = [i for i, b in enumerate(w) if b == 4]
    special = [i for i, b in enumerate(w) if b != 4]
    aux = [i for i in special if i >= 48]
    assert len(core) == 32 and all(w[i] > 4 for i in special if i < 48) and all(w[i] == 1 for i in aux)
    print("branch", branch, "forced", sum(map(len, blocks[:48])), "aux", len(aux), flush=True)
    edge = [[sum(len(adj[a].intersection(q)) for a in p) for q in blocks] for p in blocks]
    assert all(edge[x][y] == 1 for x, y in pairs(core))
    assert all(edge[x][y] >= 1 for x, y in pairs(range(48)))
    A = mask(range(48))
    C = mask(core)
    must = mask(special)
    # Enumerate any subset containing heavy anchor OR priced singleton.
    # Use priced non-core entries first. At a maximum each included vertex has nonnegative
    # net marginal after all others. Therefore each intermediate included marginal is
    # nonnegative. A strictly larger subset with score >10 would have such a maximum too.
    cand = []
    stats = collections.Counter()

    def enum(chosen, remain, gain):
        assert gain <= 10
        if gain == 10 and A & chosen:
            if all(d[labels[x]] & chosen for x in bits(chosen & ~A)):
                cand.append(chosen)
                stats["big" if chosen & (A ^ C) else "other"] += 1
        if not remain or gain + sum(b for _, b in remain) < 10:
            return
        for a, (v, net) in enumerate(remain):
            if not chosen and v in core:
                break
            if any(sum(edge[i][j] for j in bits(chosen)) + edge[i][v] > w[i] for i in bits(chosen)):
                continue
            enum(
                chosen | 1 << v,
                [(x, y - edge[v][x]) for x, y in remain[a + 1 :] if y >= edge[v][x]],
                gain + net,
            )

    # Place high-price anchors before priced singletons, followed by weight-4 anchors.
    # Every nonempty initial group contains an anchor in a 48-cell refinement.
    order = [i for i in special if i < 48] + aux + core
    enum(0, [(i, w[i]) for i in order], 0)
    assert len(cand) == len(set(cand))
    print(
        "tight special columns",
        stats,
        "without big",
        collections.Counter(((x & C).bit_count(), (x & ~A).bit_count()) for x in cand if not x & (A ^ C)),
        flush=True,
    )
    # Pure-core gain 4r - r(r-1)/2 reaches 10 precisely at r=4,5.
    rest = set(G) - set(sum(blocks, []))
    # Every unpriced record can only share its original group with non-neighbors.
    # For speed, retaining a subset of constraints is permissible in proving emptiness.
    reps = sorted({(tuple(sorted(adj[x])), d[x]): x for x in sorted(rest)}.values())
    ban = [mask(i for i, q in enumerate(blocks) if adj[x].intersection(q)) for x in reps]
    # A non-fixed unpriced record with zero within-group edges could move to ANY final cell in its group.
    safe = [C & d[x] & ~b for x, b in zip(reps, ban)]
    n = len(reps)
    need = mask(i for i, avail in enumerate(safe) if avail.bit_count() < 4)
    neigh = [mask(i for i, y in enumerate(reps) if y in adj[x]) for x in reps]
    cover = {v: [i for i, q in enumerate(cand) if q >> v & 1] for v in special}
    ok = [mask(i for i, x in enumerate(reps) if d[x] & q and not (ban[i] & q)) for q in cand]
    rank = sorted(special, key=lambda x: len(cover[x]))
    rem = [0]
    for t in rank[::-1]:
        y = rem[-1]
        for i in cover[t]:
            y |= ok[i]
        rem.append(y)
    ctr = collections.Counter()

    def can_place(pending, part):
        # Eliminate lists by branching on records in conflict with a forced slot
        slots = {i: mask(j for j, u in enumerate(part) if ok[u] >> i & 1) for i in bits(pending)}

        def rec(p):
            if not p:
                return True
            a = min(bits(p), key=lambda x: slots[x].bit_count())
            p ^= 1 << a
            for s in bits(slots[a]):
                hit = [j for j in bits(neigh[a] & p) if slots[j] & (1 << s)]
                for j in hit:
                    slots[j] ^= 1 << s
                if rec(p):
                    return True
                for j in hit:
                    slots[j] |= 1 << s
            return False

        return rec(pending)

    def solve(used, part, uncovered, pos):
        ctr["nodes"] += 1
        if not must & ~used:
            free = C & ~used
            nm = free.bit_count()
            r = 21 - len(part)
            if not 4 * r <= nm <= 5 * r:
                return
            if uncovered:
                return
            ctr["capacity"] += 1
            req = 5 if nm == 5 * r else 4
            limited = mask(i for i, avail in enumerate(safe) if (avail & free).bit_count() < req)
            if any(all(not ok[y] >> x & 1 for y in part) for x in bits(limited)):
                ctr["emptylist"] += 1
                return
            if not can_place(limited, part):
                ctr["color"] += 1
                return
            ctr["survive"] += 1
            if ctr["survive"] == 1:
                print("survivor", part, flush=True)
            return
        while used >> rank[pos] & 1:
            pos += 1
        if uncovered & ~rem[len(rank) - pos]:
            return
        for col in cover[rank[pos]]:
            if not used & cand[col]:
                solve(used | cand[col], part + [col], uncovered & ~ok[col], pos + 1)

    solve(0, [], need, 0)
    print("result", branch, "reps", n, "must place", need.bit_count(), ctr, flush=True)
    assert not ctr["survive"]
    assert ctr["capacity"] == ctr["emptylist"] + ctr["color"]


d0 = close({x: 1 << names.index(x) if x in names else (1 << 48) - 1 for x in G})
s = dict(split(d0))
assert len(s) == len(certs) == 3 and set(s) == {tuple(c["branch"]) for c in certs}
for c in certs:
    work(tuple(c["branch"]), s[tuple(c["branch"])], c)
print("PASS equality at 76 excluded. Witness 77 validated. Phi21=77.")
