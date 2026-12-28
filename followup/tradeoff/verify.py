"""Score the two routes, change the comparator, and replay a small counterexample.

Run from the repository root with python -B followup/tradeoff/verify.py.
No search or proof of the movement or conditional lower bounds is performed.
"""
import argparse
import csv
import importlib.util
import io
from itertools import combinations
from pathlib import Path
from statistics import median

import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
GRADES = ("Compatible", "Caution", "Incompatible")
STOPS = (34, 33, 28, 27, 23)


def check(ok, label):
    if not ok:
        raise ValueError(label)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def column(path, ids, key="id"):
    rows = read(path)
    by_id = {row[key]: row for row in rows}
    check(len(rows) == len(ids) and set(by_id) == set(ids), path)
    return lambda name: np.array([int(by_id[i][name]) for i in ids], dtype=np.int64)


def grades(root):
    # Cross all assigned groups. Count only the highest grade per record pair.
    data = root / "data"
    codes = {int(row["group"]) for row in read(data / "groups.csv")}
    ratings = np.full((max(codes) + 1,) * 2, -1, dtype=np.int8)
    for row in read(data / "group_pairs.csv"):
        a, b = int(row["group_a"]), int(row["group_b"])
        check(a in codes and b in codes and ratings[a, b] < 0, "group key")
        ratings[a, b] = ratings[b, a] = GRADES.index(row["compatibility"])
    check((ratings[np.ix_(sorted(codes), sorted(codes))] >= 0).all(), "missing rule")
    records = read(data / "materials.csv")
    ids = [row["id"] for row in records]
    groups = [list(map(int, row["groups"].split(";"))) for row in records]
    check(len(ids) == len(set(ids)) == 767 and all(set(g) <= codes for g in groups), "records")
    per_group = np.stack([ratings[g].max(axis=0) for g in groups])
    matrix = np.stack([per_group[:, g].max(axis=1) for g in groups])
    i, j = np.triu_indices(len(ids), k=1)
    values = matrix[i, j]
    check(np.bincount(values).tolist() == [123930, 69169, 100662], "pair grades")
    return ids, [(i[values == v], j[values == v]) for v in (2, 1)]


def moves(before, after):
    """Maximum overlap assignment. Labels are local to each stage."""
    _, u = np.unique(before, return_inverse=True)
    _, v = np.unique(after, return_inverse=True)
    overlap = np.zeros((u.max() + 1, v.max() + 1), dtype=np.int64)
    np.add.at(overlap, (u, v), 1)
    return len(u) - int(overlap[linear_sum_assignment(overlap, maximize=True)].sum())


def score(k, parent, cell, edges, target):
    n = 49 if k == 49 else 48
    check(len(set(parent)) == k and len(set(cell)) == len(set(zip(cell, parent))) == n,
          ("nesting", k))
    result = [int(np.count_nonzero(labels[i] == labels[j]))
              for labels in (parent, cell) for i, j in edges]
    check(result[0] == target[k] and result[2] == 0, ("incompatibility", k))
    return result


def layouts(root, ids):
    """Use the same named source columns as route/route_data.py."""
    base = root / "certificates/allocations"
    iso = root / "followup/isolation"
    m = column(base / "minimum.csv", ids)
    alt = column(base / "other.csv", ids)
    sub = column(root / "followup/sequence/00_source/refinements.csv", ids)
    yield 49, m("K49"), m("K49")
    for k in range(48, 26, -1):
        yield k, m(f"K{k}"), sub(f"K{k}")
    for k in range(26, 21, -1):
        yield k, alt(f"final48_K{k}"), alt(f"final48_K{k}_cell")
    for a, b in ((16, 21), (12, 15), (5, 11), (2, 4)):
        directory = iso / "search" if a == 12 else iso
        get = column(directory / f"witnesses_{a}_{b}.csv", ids, "target_id")
        for k in range(b, a - 1, -1):
            yield k, get(f"group{k}"), get(f"color{k}")
    yield 1, m("K1"), sub("K1")


def routes(root):
    ids, edges = grades(root)
    folder = root / "followup/route"
    table = read(root / "followup/isolation/results48.csv")
    check(len(table) == 48 and all(r["lower"] == r["upper"] for r in table), "cost input")
    target = {int(r["k"]): int(r["upper"]) for r in table}
    target[49] = 0
    saved = {int(r["k"]): r for r in read(folder / "results.csv")}
    get = column(folder / "route.csv", ids)
    ref = {}
    stages = [["k", "published_pre_I", "published_pre_C", "published_post_I",
               "published_post_C", "route_pre_I", "route_pre_C", "route_post_I",
               "route_post_C", "published_moves", "route_moves"]]
    pub = path = 0
    for k, x, y in layouts(root, ids):
        p, c = get(f"group{k}"), get(f"color{k}")
        if k == 49:
            check(np.array_equal(x, p) and np.array_equal(y, c), "origin")
        else:
            pub += moves(ref[k + 1], x)
            path += moves(prev, p)
            check((pub, path) == (int(saved[k]["published_total"]), int(saved[k]["route_total"])),
                  ("movement", k))
        stages.append([k, *score(k, x, y, edges, target), *score(k, p, c, edges, target), pub, path])
        prev, ref[k] = p, x

    # Replace the first part of the comparator by each named prefix, not the study route.
    comparisons = [["last_prefix_k", "prefix_moves", "join_moves", "remaining_moves",
                    "reference_moves", "route_moves", "reduction_pct"]]
    for end in (49, *STOPS):
        prev = ref[49]
        cost = 0
        if end < 49:
            a, b = [column(folder / "prefix" / f"{name}{end}.csv", ids)
                    for name in ("parents", "colors")]
            check(np.array_equal(a("K49"), prev), "prefix origin")
            for k in range(48, end - 1, -1):
                par, cell = a(f"K{k}"), b(f"K{k}")
                score(k, par, cell, edges, target)
                cost += moves(prev, par)
                prev = par
        join = moves(prev, ref[end - 1])
        rest = sum(moves(ref[k + 1], ref[k]) for k in range(end - 2, 0, -1))
        total = cost + join + rest
        comparisons.append([end, cost, join, rest, total, path, f"{100 * (total - path) / total:.3f}"])
    # The shared starting state is excluded from comparisons.
    for label, index in (("pre", 2), ("post", 4)):
        delta = np.array([r[index + 4] - r[index] for r in stages[2:]])
        print(label, "C, route higher/equal/lower:", int(sum(delta > 0)),
              int(sum(delta == 0)), int(sum(delta < 0)))
    return {"stages.csv": stages, "comparators.csv": comparisons}


def experiment(root):
    """Recount committed trial aggregates, then run one additional, selected case."""
    folder = root / "followup/random"
    metrics = read(folder / "metrics.csv")
    primary = [r for r in metrics if r["scope"] == "all" and r["n"] == "300"]
    gains = [100 * (1 - int(r["plan_I"]) / int(r["light_I"])) for r in primary]
    check(len(gains) == 2500 and min(gains) > 0 and round(median(gains), 1) == 55.3, "primary I")
    check(all(int(r["plan_C"]) > int(r["light_C"]) for r in primary), "primary C")
    key = lambda r: (r["scope"], r["n"], r["rep"])
    matched = {key(r): int(r["fixed_I"]) for r in read(folder / "matched.csv")}
    values = [int(r["plan_I"]) - matched[key(r)] for r in metrics if key(r)[:2] == ("all", "100")]
    check(len(values) == 500 and sum(v > 0 for v in values) == 5, "size-matched comparison")
    print("PASS recorded 300-card primary arm and 100-card size-matched exception counts")

    # This is an out-of-design existence example, not an extra trial in the study.
    spec = importlib.util.spec_from_file_location("ccn_sim", folder / "simulate.py")
    sim = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sim)
    sim.init()
    d = sim.run(("all", 7, 776))
    check(d["U"] == d["L"] == 4 and d["K"] == 2 and d["M"] == 3, "small example")
    check(d["colors"] == [0, 0, 3, 1, 2, 2, 1] and d["light"] == [2, 1, 2, 1]
          and d["plan"] == [1, 1, 2, 2], "example assignments")
    population = read(folder / "population.csv")
    cards = [population[i] for i in sim.POP["all"][d["sample"]]]
    check([int(c["profile_id"]) for c in cards] == [864, 1038, 659, 1057, 898, 724, 373], "profiles")
    groups = [c["rg_ids"].split(";") for c in cards]
    rules = {frozenset([r["rg_a"], r["rg_b"]]): GRADES.index(r["grade"])
             for r in read(folder / "rules.csv")}
    pairs = {(i, j): max(rules[frozenset([a, b])] for a in groups[i] for b in groups[j])
             for i, j in combinations(range(7), 2)}
    for name, target in (("plan", (4, 1)), ("light", (3, 3)), ("cells", (0, 1))):
        labels = d["colors"] if name == "cells" else [d[name][j] for j in d["colors"]]
        if name != "cells":
            check(sorted([labels.count(1), labels.count(2)]) == [3, 4], "size multiset")
        inside = [v for (i, j), v in pairs.items() if labels[i] == labels[j]]
        check((inside.count(2), inside.count(1)) == target, ("small example", name))
    print("PASS selected 7-card example, pre I/C plan 4/1 vs light 3/3, post both 0/1")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parents[1])
    parser.add_argument("--output", type=Path, help="Write to a new directory instead of comparing")
    args = parser.parse_args()
    tables = routes(args.root)
    experiment(args.root)
    if args.output:
        args.output.mkdir(exist_ok=False)
    for name, rows in tables.items():
        stream = io.StringIO()
        csv.writer(stream, lineterminator="\n").writerows(rows)
        data = stream.getvalue()
        if args.output:
            (args.output / name).write_bytes(data.encode("utf-8"))
        else:
            check(data == (HERE / name).read_text(encoding="utf-8"), name)
    print("WROTE new tables" if args.output else "PASS both comparison tables")


if __name__ == "__main__":
    main()
