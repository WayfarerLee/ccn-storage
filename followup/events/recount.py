"""CSV-only recount. No ccn import, SciPy, NumPy, precomputed graph or results/.

Run: python -B recount.py /path/to/ccn-storage
Proves the submitted layouts attain the stated counts, not their optimality.
Use prove.py for the universal bounds.
"""
import csv, hashlib, itertools, sys
from collections import Counter
from pathlib import Path

repo = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent


def check(ok, why):
    if not ok:
        raise ValueError(why)


def columns(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


for line in (here / "input_sha256.txt").read_text(encoding="utf-8").splitlines():
    digest, name = line.split("  ", 1)
    if name.endswith(".csv"):
        check(
            hashlib.sha256((repo / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest, name
        )
data = columns(repo / "data/materials.csv")
rule = columns(repo / "data/group_pairs.csv")
base = columns(repo / "certificates/allocations/minimum.csv")
old = columns(repo / "certificates/rg48_events.csv")
stored = columns(repo / "certificates/rg48_witnesses.csv")
new = columns(here / "witnesses.csv")
expected = columns(here / "events.csv")
ids = [r["id"] for r in data]
check(len(set(ids)) == len(ids) == 767 and len(rule) == 2346, "size")
check(all([r["id"] for r in file] == ids for file in (base, new)), "ID ordering")
groups = [tuple(map(int, r["groups"].split(";"))) for r in data]
bad = {
    tuple(sorted((int(r["group_a"]), int(r["group_b"]))))
    for r in rule
    if r["compatibility"] == "Incompatible"
}
check(len(bad) == 724, "group pairs")
edges = []
for i, j in itertools.combinations(range(767), 2):
    active = {tuple(sorted((a, b))) for a in groups[i] for b in groups[j]} & bad
    if active:
        edges.append((i, j, active))
check(len(edges) == 100662, "edge count")


def score(x, k):
    check(len(x) == 767 and len(set(x)) == k, "group count")
    count = 0
    events = Counter()
    for i, j, active in edges:
        if x[i] == x[j]:
            count += 1
            events.update(active)
    return count, events


cost, rgs = {}, {}
for k in range(1, 50):
    cost[k], rgs[k] = score([int(r["K" + str(k)]) for r in base], k)
events = {
    (k, a, b): (n, rgs[k - 1][a, b])
    for k in range(2, 50)
    for (a, b), n in rgs[k].items()
    if n > rgs[k - 1][a, b]
}
key = lambda r: tuple(int(r[z]) for z in ("k", "a", "b"))
check(len(old) == len(events) == 1300, "event count")
check(events == {key(r): (int(r["base_before"]), int(r["base_after"])) for r in old}, "event ledger")
v5 = {key(r): r["v5"] for r in old}
follow = v5.copy()
for prefix, count in [("W", 836), ("X", 14)]:
    side = [{}, {}]
    for row in stored:
        if row["id"][0] != prefix:
            continue
        k = int(row["k"])
        c, e = score(list(map(int, row["groups"].split(";"))), k)
        check(c == cost[k], "stored witness cost")
        for j, where in enumerate(("before", "after")):
            for pair in filter(None, row[where].split(";")):
                a, b = map(int, pair.split(":"))
                u = k + j, a, b
                check(u not in side[j], "duplicate witness")
                side[j][u] = e[a, b]
    check(len(side[0]) == count and side[0].keys() == side[1].keys(), "stored witnesses paired")
    for u, value in side[0].items():
        check(value <= side[1][u] and v5[u] == ("W" if prefix == "W" else "U"), "stored witness invalid")
        follow[u] = "W"
print(
    "PASS 767 records, 293761 record pairs, 100662 incompatible pairs, 49 baseline layouts, 1300 declines, 850 stored witness pairs"
)
updated = follow.copy()
check(
    len(expected) == 4 and {key(r) for r in expected} == {u for u, v in follow.items() if v == "U"},
    "open set",
)
for row in expected:
    u = key(row)
    k, a, b = u
    values = []
    for h, field, number in [(k, "before_key", "before_min"), (k - 1, "after_key", "after_max")]:
        sig = [int(r[row[field]]) for r in new]
        tot, tg = score(sig, h)
        check(tot == cost[h] and tg[a, b] == int(row[number]), "new witness " + row[field])
        print(f"{row[field]}  K={h}  I={tot}  RG={a},{b}  count={tg[a,b]}")
        values.append(tg[a, b])
    check(events[u] == (int(row["base_before"]), int(row["base_after"])), "basic event")
    # The F label requires the universal bounds certified separately by prove.py.
    updated[u] = "W" if values[0] <= values[1] else "F"
    check(updated[u] == row["status"], "bound classification")
for name, d in [("v5", v5), ("public", follow), ("local_with_proof", updated)]:
    s = Counter(d.values())
    print(name, "F", s["F"], "W", s["W"], "U", s["U"])
print("PASS direct counts; universal inequalities require prove.py, historical F labels taken from ledger")
