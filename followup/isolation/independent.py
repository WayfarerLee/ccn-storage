"""Independent Python 3.10+ audit of the 16 to 20 group conditional lower bounds.

Uses public data, conflict.json's 48 clique identities, prices.json and stored witnesses.
Run from the repository root: python -B followup/isolation/independent.py .
Does not import the solver or other proof checkers.
"""
import csv
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def load(root):
    mat = rows(root / "data/materials.csv")
    groups = {r["id"]: tuple(map(int, r["groups"].split(";"))) for r in mat}
    rules = rows(root / "data/group_pairs.csv")
    avoid = set()
    for row in rules:
        if row["compatibility"] == "Incompatible":
            a, b = int(row["group_a"]), int(row["group_b"])
            avoid.update([(a, b), (b, a)])
    require(len(mat) == 767 and len({tuple(sorted((int(x["group_a"]), int(x["group_b"]))))
                                    for x in rules}) == 2346, "duplicate input")
    require(all(r["compatibility"] in ("Incompatible", "Compatible", "Caution")
                for r in rules), "unknown status")
    graph = {v: set() for v in groups}
    for v, w in itertools.combinations(groups, 2):
        if not avoid.isdisjoint(itertools.product(groups[v], groups[w])):
            graph[v].add(w)
            graph[w].add(v)
    require(len(groups) == 767 and len(rules) == 2346, "inputs")
    require(sum(map(len, graph.values())) == 201324, "edges")
    source = json.loads((root / "certificates/conflict.json").read_text(encoding="utf-8"))
    names = set(source[0]["compartment_prices"])
    require(len(names) == 48 and all(names - {v} <= graph[v] for v in names), "anchors")
    return graph, names


def branch_domains(graph, names):
    def propagate(d):
        d = d.copy()
        todo = [v for v in d if len(d[v]) == 1]
        while todo:
            v = todo.pop()
            for w in graph[v]:
                if d[w].isdisjoint(d[v]):
                    continue
                d[w] = d[w] - d[v]
                if not d[w]:
                    return None
                if len(d[w]) == 1:
                    todo.append(w)
        return d

    def shrink(d):
        while d:
            d = propagate(d)
            if not d:
                break
            changed = {}
            for v, allowed in d.items():
                if 2 <= len(allowed) <= 3:
                    keep = {a for a in allowed if propagate({**d, v: {a}})}
                    if not keep:
                        return None
                    if keep != allowed:
                        changed[v] = keep
            if not changed:
                return d
            d.update(changed)
        return None

    d = shrink({v: ({v} if v in names else names - graph[v]) for v in graph})
    out = {}
    for a in sorted(d["T0025"]):
        q = shrink({**d, "T0025": {a}})
        if q and a == "T0798":
            for b in sorted(q["T0089"]):
                r = shrink({**q, "T0089": {b}})
                if r:
                    out[a, b] = r
        elif q:
            out[a,] = q
    require(set(out) == {("T0752",), ("T0798", "T0681"), ("T0798", "T0738")}, "branches")
    return out


def can_fit(allowed, graph):
    # Distinct colors for adjacent representatives. Ordered by restricted choices.
    pending = sorted(allowed, key=lambda v: (len(allowed[v]), -len(graph[v]), v))
    if any(not x for x in allowed.values()):
        return False
    used = defaultdict(set)

    def search(i):
        if i == len(pending):
            return True
        v = pending[i]
        for a in sorted(allowed[v]):
            if graph[v].isdisjoint(used[a]):
                used[a].add(v)
                if search(i + 1):
                    return True
                used[a].remove(v)
        return False
    return search(0)


def bit_indices(value):
    while value:
        position = value.bit_length() - 1
        yield position
        value ^= 1 << position


def assignment_bound(cost):
    """A lower bound on assigning each row to a distinct column; exact dual check."""
    n = len(cost)
    if not n:
        return 0
    m = len(cost[0])
    require(n <= m, "assignment size")
    a, b = [0] * (n + 1), [0] * (m + 1)
    owner, prev = [0] * (m + 1), [0] * (m + 1)
    for init in range(1, n + 1):
        owner[0] = init
        used, best = set(), [float("inf")] * (m + 1)
        j = 0
        while owner[j]:
            used.add(j)
            i = owner[j]
            for h in range(1, m + 1):
                if h not in used:
                    offer = cost[i - 1][h - 1] - a[i] - b[h]
                    if offer < best[h]:
                        best[h], prev[h] = offer, j
            delta, dest = min((best[h], h) for h in range(1, m + 1) if h not in used)
            for h in range(m + 1):
                if h in used:
                    a[owner[h]] += delta
                    b[h] -= delta
                else:
                    best[h] -= delta
            j = dest
        while j:
            owner[j] = owner[prev[j]]
            j = prev[j]
    # Only these inequalities are needed for a valid lower bound.
    require(all(type(x) is int for x in a + b) and max(b[1:]) <= 0, "dual signs")
    require(all(a[i + 1] + b[j + 1] <= v for i, row in enumerate(cost)
                for j, v in enumerate(row)), "assignment certificate")
    return sum(a[1:]) + sum(b[1:])


def check(c, names, graph, domains, target):
    k = c["k"]
    unit, cap, r = (c[m] for m in ("scale", "limit", "core"))
    require(type(unit) is int and unit > 0 and type(cap) is int and cap > 0 and
            type(r) is int and r >= 0, "scaling")
    big = set(c["heavy"])
    little = names - big
    fixed = {a: {v for v in domains if domains[v] == {a}} for a in names}
    require(len(big) == 16 and len(little) == 32, "sizes")
    require(all(fixed[a] == {a} for a in little), "singleton")
    require(all(little <= graph[v] for h in big for v in fixed[h]), "core costs")
    twins = defaultdict(list)
    for v in graph:
        if len(domains[v]) > 1:
            twins[frozenset(graph[v])].append(v)
    groups = {ids[0]: set(ids) for ids in twins.values()}
    require(all(len({frozenset(domains[x]) for x in group}) == 1 for group in groups.values()),
            "equal domains")
    prices = {**c["heavy"], **c["classes"]}
    require(set(c["classes"]) <= set(groups) and all(type(v) is int and v >= 0
            for v in prices.values()), "prices")
    paid = set(c["classes"])
    free = set(groups) - paid
    batches = {**fixed, **groups}
    penalty = {v: {w: unit * sum(len(graph[x] & batches[w]) for x in batches[v])
                   for w in batches} for v in batches}
    require(not any(penalty[x][x] for x in batches), "internal cost")
    base_total = sum(prices.values()) + 32 * r - k * cap
    budget = unit * target - base_total
    minimum = cap - max(0, budget)
    pure = [cap - t * r + unit * t * (t - 1) // 2 for t in range(33)]
    require(min(pure) >= 0, "pure core cap")
    counts = Counter()
    patterns = {}
    # Enumerate all 65,536 subsets explicitly. Test distinct counts of core vertices.
    heavy = sorted(big)
    core = sorted(little)
    total_aux = sum(c["classes"].values())
    best_t = {v: [sum(sorted(penalty[v][a] for a in core)[:t]) for t in range(33)]
              for v in paid}
    for m in range(17):
        for S in itertools.combinations(heavy, m):
            counts["sets"] += 1
            head = sum(prices[x] for x in S) - sum(penalty[x][y] for x, y in itertools.combinations(S, 2))
            # Pure-core contributions cannot exceed cap. Auxiliary costs are nonnegative.
            if head + total_aux + cap < minimum:
                continue
            size = sum(len(fixed[x]) for x in S)
            pool = set(S) | little
            available = [u for u in paid if domains[u] & pool]
            base = {v: prices[v] - sum(penalty[v][a] for a in S) for v in available}
            max_available = sum(max(0, b) for b in base.values())
            for t in range(0 if S else 1, 33):
                initial = head + cap - pure[t] - t * unit * size
                if initial + max_available < minimum:
                    continue
                # Bound each auxiliary separately, allowing it to use its cheapest t core vertices.
                gains = [(v, base[v] - best_t[v][t]) for v in available]
                gains.sort(key=lambda q: (-q[1], q[0]))

                def subsets(taken, gain, left):
                    if gain + sum(max(0, w) for _, w in left) < minimum:
                        return
                    if gain >= minimum and (S or taken):
                        counts["tested"] += 1
                        raw = initial + sum(base[v] for v in taken) - sum(
                            penalty[v][w] for v, w in itertools.combinations(taken, 2))
                        charges = {a: sum(penalty[v][a] for v in taken) for a in core}
                        least = sum(sorted(charges.values())[:t])
                        score = raw - least
                        require(score <= cap, ("cap", k, S, taken, t, score))
                        if score >= minimum and budget >= 0:
                            # Include a core vertex only if the cheapest t-set containing it
                            # can leave enough of the total budget for this group.
                            core_options = set()
                            if t:
                                for a in core:
                                    others = sorted(charges[b] for b in core if b != a)
                                    if charges[a] + sum(others[:t - 1]) <= raw - minimum:
                                        core_options.add(a)
                            permitted = set(S) | core_options
                            if can_fit({u: domains[u] & permitted for u in taken}, graph):
                                row = frozenset(S + taken)
                                patterns[row, t] = (cap - score, least, list(charges.values()))
                    for j, (v, w) in enumerate(left):
                        later = [(u, val - penalty[v][u]) for u, val in left[j + 1:]]
                        subsets(taken + (v,), gain + w, later)

                subsets((), initial, gains)
    require(counts["sets"] == 65536, "anchor enumeration")
    label = ",".join(c["branch"])
    price_bound = -(-base_total // unit)
    if budget < 0:
        print(label, "K", k, "price", price_bound, "already sufficient", flush=True)
        return price_bound
    patterns = sorted(patterns.items(), key=lambda p: (sorted(p[0][0]), p[0][1]))
    counts["columns"] = len(patterns)
    print(label, "K", k, "price", price_bound, "budget", budget, dict(counts), flush=True)
    incidence = {x: sum(1 << i for i, ((row, _), _) in enumerate(patterns) if x in row)
                 for x in prices}
    remaining = []
    for (row, _), _ in patterns:
        ban = 0
        for x in row:
            ban |= incidence[x]
        remaining.append(~ban)
    affordable = [sum(1 << i for i, (_, (deficit, _, _)) in enumerate(patterns)
                      if deficit <= bal) for bal in range(budget + 1)]
    # Independent dynamic program for the minimum total deficit of pure-core groups.
    infinity = budget + 1
    expense = [[0] + [infinity] * 32]
    for _ in range(k):
        expense.append([min([infinity] + [pure[q] + expense[-1][s - q] for q in range(1, s + 1)])
                        for s in range(33)])

    def check_tail(group_count, seats_left, chosen, balance):
        extra = balance - expense[group_count][seats_left]
        if extra < 0:
            return
        counts["capacity"] += 1
        # A core vertex can serve only one special-group slot. Certify a joint cost lower bound.
        seats, baseline = [], 0
        for idx in chosen:
            (_, t), (_, least, costs) = patterns[idx]
            seats.extend([costs] * t)
            baseline += least
        if assignment_bound(seats) > baseline + extra:
            counts["distinct"] += 1
            return
        if not extra:
            # With no spare deficit, every free vertex must have zero within-group edges.
            minsize = min((q for q in range(1, seats_left + 1) if group_count and
                           pure[q] + expense[group_count - 1][seats_left - q] <= balance), default=33)
            candidates = {v: set() for v in free if len(little - graph[v]) < minsize}
            for idx in chosen:
                (row, t), (_, least, costs) = patterns[idx]
                for v in candidates:
                    if any(penalty[v][j] for j in row):
                        continue
                    safe = sorted(cost for a, cost in zip(core, costs) if a not in graph[v])
                    if len(safe) >= t and sum(safe[:t]) == least:
                        candidates[v].add(idx)
            if not can_fit(candidates, graph):
                counts["unpaid"] += 1
                return
        counts["survive"] += 1
        raise ValueError(("possible survivor", label, k, chosen))

    def enumerate_covers(left, count, seats, chosen, balance, choices):
        counts["covers"] += 1
        if not left:
            check_tail(count, seats, chosen, balance)
            return
        if not count:
            return
        choices &= affordable[balance]
        x = min(left, key=lambda z: ((choices & incidence[z]).bit_count(), z))
        for idx in bit_indices(choices & incidence[x]):
            (row, t), (deficit, _, _) = patterns[idx]
            if t <= seats:
                enumerate_covers(left - row, count - 1, seats - t, chosen + [idx],
                                 balance - deficit, choices & remaining[idx])

    enumerate_covers(set(prices), k, 32, [], budget, affordable[budget])
    print(label, "K", k, "excludes", target, dict(counts), flush=True)
    require(not counts["survive"] and counts["capacity"] == counts["unpaid"] + counts["distinct"],
            "unresolved")
    return target + 1


def witness_costs(folder, graph):
    data = rows(folder / "witnesses_16_21.csv")
    require(len(data) == len(graph) and {r["target_id"] for r in data} == set(graph),
            "witness IDs")
    intervals = rows(folder / "intervals.csv")
    require([int(r["k"]) for r in intervals] == list(range(16, 22)), "group counts")
    values = {}
    for result in intervals:
        k = int(result["k"])
        g = {r["target_id"]: int(r[f"group{k}"]) for r in data}
        c = {r["target_id"]: int(r[f"color{k}"]) for r in data}
        require(len(set(g.values())) == k and len(set(c.values())) == 48 and
                len({(g[x], c[x]) for x in graph}) == 48, "witness partition")
        require(all(c[x] != c[y] for x in graph for y in graph[x]), "within-cell edge")
        doubled = sum(g[x] == g[y] for x in graph for y in graph[x])
        require(doubled == 2 * int(result["upper"]), "initial witness cost")
        if k < 21:
            values[k] = doubled // 2
            require(int(result["lower"]) == values[k], "claimed target")
        print("feasible", k, doubled // 2, "final compartments 48 with zero edges")
    require(values == {16: 195, 17: 162, 18: 135, 19: 111, 20: 92}, "targets changed")
    return values


def audit(root):
    graph, names = load(root)
    ds = branch_domains(graph, names)
    prices = json.loads((root / "followup/isolation/prices.json").read_text(encoding="utf8"))
    expected = witness_costs(root / "followup/isolation", graph)
    values = {}
    for c in prices:
        k, branch = c["k"], tuple(c["branch"])
        require((branch, k) not in values, "duplicate")
        values[branch, k] = check(c, names, graph, ds[branch], expected[k] - 1)
    require(set(values) == set(itertools.product(ds, expected)), "incomplete")
    lower = {k: min(values[b, k] for b in ds) for k in expected}
    require(lower == expected, lower)
    print("PASS lower bounds equal witnessed costs, K=16..20, 48-compartment refinement", lower)
    return lower


if __name__ == "__main__":
    audit(Path(sys.argv[1]))

