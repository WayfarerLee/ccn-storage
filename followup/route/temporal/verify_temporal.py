"""Minimum suffix movement at fixed conditional optima, for freely chosen starts.

From the repository root:
python -B followup/route/temporal/verify_temporal.py . --workers 6
Input family projections are rebuilt, not inferred from the saved witnesses.
"""
import argparse
import csv
import os
from itertools import combinations
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
BEST = {5: 824, 6: 895, 7: 960, 8: 1017, 9: 1078, 10: 1113, 11: 1147,
        12: 1174, 13: 1188, 14: 1211}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def optimal_edges(cost):
    """Which row to column assignments occur in some minimum matching?

    Each column gets one row. Empty rows share one dummy column. Reassigning
    a row from i to j gives a directed edge i->j of weight delta. Complete
    that edge to a cycle by the cheapest return path. A zero-cost cycle is
    necessary for an edge to occur in another optimum.
    """
    n, m = cost.shape
    check(n >= m, "assignment dimensions")
    rows, cols = linear_sum_assignment(cost)
    labels = np.full(n, m, dtype=int)
    labels[rows] = cols
    full = np.column_stack([cost, np.zeros(n, dtype=int)])
    delta = full - full[np.arange(n), labels, None]
    dist = np.full((m+1, m+1), 10**8, dtype=int)
    np.minimum.at(dist, labels, delta)
    np.fill_diagonal(dist, 0)
    for v in range(m+1):
        dist = np.minimum(dist, dist[:, v, None] + dist[v, None, :])
    check(np.all(dist.diagonal() == 0), "negative reallocation cycle")
    reduced = delta + dist[:, labels].T
    check(reduced.min() >= 0, "negative assignment difference")
    return int(cost[rows, cols].sum()), reduced == 0


def expand(k, mask, anchors, edges, goal):
    """Refine a family by possible occupancies of the 27 anchor records."""
    n = len(anchors)
    if k <= 10:
        check(all(mask[i].bit_count() == 1 for i in anchors), "early clique")
        yield mask, [sum(mask[i] == 1 << g for i in anchors) for g in range(k)]
        return
    # Ignore non-anchor blocks with several possible parents. The retained
    # pair costs alone already attain the conditional minimum here.
    fixed = [[i for i, a in enumerate(mask) if a == 1 << g and i not in anchors]
             for g in range(k)]
    base = sum(int(edges[np.ix_(r, r)].sum())//2 for r in fixed)
    linear = np.asarray([edges[np.ix_(r, anchors)].sum(axis=0) for r in fixed])
    allowed = np.array([[(mask[i] >> g) & 1 for i in anchors] for g in range(k)])
    linear += (1-allowed) * (goal+1)
    # Each new clique anchor in a parent has one edge to each earlier one.
    slots = (linear[:, None, :] + np.arange(n)[None, :, None]).reshape(-1, n)
    value, possible = optimal_edges(slots)
    if base + value > goal:
        return
    check(base + value == goal, ("occupancies not certified", k))
    least = (~possible[:, n]).reshape(k, n).sum(1)
    most = possible[:, :n].any(axis=1).reshape(k, n).sum(1)
    check(np.all(least <= most) and max(most-least) <= 1, "seat ranges")
    for extra in combinations(np.where(most > least)[0], int(n-least.sum())):
        counts = least.copy()
        counts[list(extra)] += 1
        owner = np.repeat(np.arange(k), counts)
        value, allowed = optimal_edges(linear[owner])
        if value + base + int(sum(counts*(counts-1)//2)) != goal:
            continue
        refined = list(mask)
        for j, i in enumerate(anchors):
            refined[i] = sum(1 << int(g) for g in set(owner[allowed[:, j]]))
            check(refined[i] and refined[i] & mask[i] == refined[i], "lost anchor")
        yield refined, counts.tolist()


def verify_witness(kmax, ids, edge_ix, target, data):
    check([r["id"] for r in data] == ids, "witness IDs")
    i, j = edge_ix
    previous = None
    cost = {}
    for k in range(1, kmax+1):
        p = np.array([int(r[f"group{k}"]) for r in data]) - 1
        c = np.array([int(r[f"color{k}"]) for r in data]) - 1
        check(set(p) == set(range(k)) and set(c) == set(range(48)) and
              len(set(zip(p, c))) == 48, ("bad labels or nesting", k))
        check(np.count_nonzero(p[i] == p[j]) == target[k] and
              not np.any(c[i] == c[j]), ("conditional cost or cell error", k))
        if previous is not None:
            scores = np.bincount(previous*k+p, minlength=(k-1)*k).reshape(k-1, k)
            keep = int(scores[linear_sum_assignment(scores, maximize=True)].sum())
            cost[k] = cost.get(k-1, 0) + 767 - keep
        previous = p
    return cost


def prepare(root, families, sizes, reps, prior):
    """prior is suffix.solve(root, workers)[4]."""
    root = Path(root).resolve()
    iso = root / "followup/isolation"
    sys.path.insert(0, str(iso))
    from independent import load
    graph, clique = load(root)
    ids = list(graph)
    target = {int(r["k"]): int(r["upper"]) for r in records(iso/"results48.csv")}
    blocks = {}
    for j, v in enumerate(ids):
        blocks.setdefault(frozenset(graph[v]), []).append(j)
    check(len(sizes) == len(reps) == len(blocks) == 172 and
          list(reps) == [x[0] for x in blocks.values()] and
          list(sizes) == [len(x) for x in blocks.values()], "class order")
    family = {k: families[k] for k in BEST}
    prior_items = sorted(prior.items())
    check(len(prior_items) == 3456 and min(prior.values()) == 641, "K4 input")
    family[4] = []
    for layout, value in prior_items:
        check(len(layout) == 767 and set(layout) == {1,2,3,4} and
              all(len({layout[j] for j in group}) == 1 for group in blocks.values()),
              "K4 twin class")
        family[4].append(tuple(1 << (layout[j]-1) for j in reps))

    pos = {v: j for j, v in enumerate(ids)}
    pair_ix = np.array([(j, pos[u]) for j, v in enumerate(ids)
                        for u in graph[v] if j < pos[u]]).T
    check(pair_ix.shape == (2, 100662), "edge count")
    feasible = {k: verify_witness(k, ids, pair_ix, target,
                                 records(HERE/f"witness_{k}.csv")) for k in (8, 14)}
    for k, bound in BEST.items():
        check(feasible[8 if k <= 8 else 14][k] == bound, ("path cost", k))
    print("PASS K=8 and K=14 nested paths and suffix costs", flush=True)

    adj = np.array([[int(ids[j] in graph[ids[i]]) for j in reps] for i in reps])
    weights = np.asarray(sizes)
    edges = weights[:, None] * adj * weights
    check(edges.sum() == 201324 and not np.any(edges.diagonal()), "twin graph")
    anchor = [j for j, group in enumerate(blocks.values())
              if any(ids[i] in clique for i in group)]
    check(len(anchor) == 48, "clique")
    flex = [i for i in anchor if any(m[i].bit_count() > 1
            for group in family.values() for m in group)]
    check(len(flex) == 27 and all(sizes[i] == 1 for i in flex) and
          all(edges[i, j] == 1 for i,j in combinations(flex, 2)), "anchor selection")
    lines = [[len(sizes), sum(sizes)], sizes, [len(flex), *flex]]
    for k in range(4, 15):
        entries = []
        for j, mask in enumerate(family[k]):
            check(len(mask) == 172 and all(0 < x < (1 << k) for x in mask),
                  ("bad projected domain", k))
            for row, counts in expand(k, mask, flex, edges, target[k]):
                entries.append([prior_items[j][1] if k == 4 else 0, *row, *counts])
        check(entries, "empty family")
        lines.append([k, len(entries)])
        lines.extend(entries)
        print("K", k, "input families", len(family[k]), "with counts", len(entries),
              flush=True)
    return "".join(" ".join(map(str, line)) + "\n" for line in lines)


def compile_cpp(folder):
    compiler = next((shutil.which(c) for c in (os.getenv("CXX"), "g++", "clang++", "cl")
                     if c and shutil.which(c)), None)
    if not compiler:
        raise RuntimeError("C++17 compiler required")
    app = Path(folder) / ("transfer.exe" if os.name == "nt" else "transfer")
    src = HERE / "transfer.cpp"
    flags = (["/nologo", "/O2", "/EHsc", "/std:c++17", "/utf-8", str(src), "/Fe:"+str(app)]
             if Path(compiler).stem.lower() == "cl" else
             ["-O3", "-std=c++17", str(src), "-o", str(app)])
    subprocess.run([compiler, *flags], cwd=folder, check=True, stdout=subprocess.DEVNULL)
    return app


def verify(root, families, sizes, reps, prior):
    data = prepare(root, families, sizes, reps, prior)
    with TemporaryDirectory(prefix="temporal_") as tmp:
        app = compile_cpp(tmp)
        for k, cost in BEST.items():
            result = subprocess.run([str(app), str(k), str(cost-1)], input=data,
                                    text=True, stdout=subprocess.PIPE, check=True)
            check(result.stdout.splitlines()[-1] == f"excluded {k} {cost-1}",
                  ("missing exclusion", k))
            print("PASS freely chosen start", k, "to 1, minimum moves", cost, flush=True)
    return dict(BEST)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=HERE.parents[2])
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if not __debug__ or args.workers < 1:
        parser.error("Keep assertions and use positive workers")
    sys.path.insert(0, str(HERE.parent))
    import projection
    from suffix import suffix
    prefix = suffix.solve(args.root, args.workers)
    family, size, rep = projection.families(args.root, args.workers)
    verify(args.root, family, size, rep, prefix[4])
