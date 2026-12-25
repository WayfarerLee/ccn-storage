"""Shared integer upper-score check for K=12..15 and K=15 lower bound. Uses the standalone graph, domain and assignment routines in independent.py."""
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from independent import assignment_bound, bit_indices, branch_domains, can_fit, load, require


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
    minimum = cap + 1 if budget < 0 else cap - budget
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
                    # In a cap-only check, every violation must also fit in this
                    # superset of the available cells. Adding classes cannot fix it.
                    if budget < 0 and taken and not can_fit(
                            {u: domains[u] & (pool if t else set(S)) for u in taken}, graph):
                        return
                    if gain >= minimum and (S or taken):
                        counts["tested"] += 1
                        raw = initial + sum(base[v] for v in taken) - sum(
                            penalty[v][w] for v, w in itertools.combinations(taken, 2))
                        charges = {a: sum(penalty[v][a] for v in taken) for a in core}
                        least = sum(sorted(charges.values())[:t])
                        score = raw - least
                        
                        # This certificate needs the actual domains of the priced classes.
                        # A violation by at least one unit requires every occupied
                        # core anchor to belong to some t-subset costing <= raw-cap-1.
                        if score > cap:
                            offered = set(S)
                            if t:
                                for a in core:
                                    rest = sorted(charges[b] for b in core if b != a)
                                    if charges[a] + sum(rest[:t - 1]) < raw - cap:
                                        offered.add(a)
                            require(not can_fit({u: domains[u] & offered for u in taken}, graph),
                                    ("unverified price cap", k, S, taken, t))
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
                                patterns[row, t] = (max(0,cap - score), max(raw-cap,least), list(charges.values()))
                    for j, (v, w) in enumerate(left):
                        # If even its best marginal gain is nonpositive, deletion
                        # preserves a violation. Keep all classes for cover proofs.
                        if budget < 0 and w <= 0:
                            continue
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
        # Where a paid class has no seat among the heavy anchors its group
        # must contain at least one compatible core anchor. All t slots
        # are interchangeable, so impose this condition on the first.
        restricted = baseline + extra + 1
        first = 0
        for idx in chosen:
            (row, t), (_, _, costs) = patterns[idx]
            if t:
                for v in row & paid:
                    if domains[v] & (row & big):
                        continue
                    fixed = seats.copy()
                    fixed[first] = [z if a in domains[v] else restricted for z, a in zip(costs, core)]
                    if assignment_bound(fixed) > baseline + extra:
                        counts["distinct"] += 1
                        return
            first += t
        if assignment_bound(seats) == baseline + extra:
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
                    if len(safe) >= t and sum(safe[:t]) <= least + extra:
                        candidates[v].add(idx)
            for v in sorted(candidates, key=lambda v: len(candidates[v])):
                first = 0
                for idx in chosen:
                    (row, t), (_, _, costs) = patterns[idx]
                    if t and idx in candidates[v]:
                        fixed = seats.copy()
                        blocked = [z if a not in graph[v] else restricted for z, a in zip(costs, core)]
                        fixed[first:first + t] = [blocked] * t
                        if assignment_bound(fixed) > baseline + extra:
                            candidates[v].remove(idx)
                    first += t
                if not candidates[v]:
                    counts["unpaid"] += 1
                    return
            if not can_fit(candidates, graph):
                counts["unpaid"] += 1
                return
        counts["survive"] += 1
        raise ValueError(("possible survivor", label, k, chosen))

    from functools import lru_cache

    @lru_cache(maxsize=300000)
    def joint_bound(subset):
        seats, baseline = [], 0
        for costs,t,least in subset:
            seats.extend([costs] * t)
            baseline += least
        return assignment_bound(seats) - baseline
    def enumerate_covers(left, count, seats, chosen, balance, choices):
        counts["covers"] += 1
        if not left:
            check_tail(count, seats, chosen, balance)
            return
        if not count:
            return
        if len(chosen)>=3:
            subset=[]
            for idx in chosen:
                (_,t),(_,least,costs)=patterns[idx]
                if t and min(costs)!=max(costs):
                    subset.append((tuple(costs),t,least))
            if len(subset)>=2 and joint_bound(tuple(sorted(subset)))>balance:
                counts["early"]+=1;return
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


def audit15(root):
    graph, names = load(root)
    ds = branch_domains(graph, names)
    path = Path(__file__).with_name("prices15.json")
    prices = json.loads(path.read_text(encoding="utf8"))
    require(len(prices) == 3 and {tuple(c["branch"]) for c in prices} == set(ds), "branches")
    require(all(c["k"] == 15 for c in prices), "K=15")
    values = [check(c, names, graph, ds[tuple(c["branch"])], 241) for c in prices]
    require(min(values) == 242, values)
    print("PASS K=15 under 48-compartment refinement, lower bound", min(values))
    return min(values)


if __name__ == "__main__":
    audit15(Path(sys.argv[1]))

