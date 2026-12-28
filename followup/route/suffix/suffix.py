"""Exact 4 -> 3 -> 2 -> 1 suffix, with no prescribed K=4 state.

Run from repository root: python -B followup/route/suffix/suffix.py .
Only the standard library and a C++17 compiler are needed.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import permutations
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
KS = (2, 3, 4)
EXPECT = {2: 208, 3: 328, 4: 105}


def check(test, reason):
    if not test:
        raise ValueError(reason)


def compile_cpp(tmp):
    cxx = next((shutil.which(x) for x in (os.getenv("CXX"), "g++", "clang++", "cl")
                if x and shutil.which(x)), None)
    check(cxx, "C++17 compiler required")
    src = HERE / "suffix.cpp"
    app = Path(tmp) / ("suffix.exe" if os.name == "nt" else "suffix")
    if Path(cxx).stem.lower() == "cl":
        args = ["/nologo", "/O2", "/EHsc", "/std:c++17", "/utf-8", str(src), "/Fe:" + str(app)]
    else:
        args = ["-O3", "-std=c++17", str(src), "-o", str(app)]
    subprocess.run([cxx, *args], cwd=tmp, check=True, stdout=subprocess.PIPE)
    return app


def enumerate_branch(exe, pool, k, optimum, case, extra):
    index, anchor, matrix = case
    n = len(anchor)
    suffix = " ".join(map(str, [*anchor, *(w for row in matrix for w in row), *extra]))
    parts, depth = (127, 9) if k == 4 else (1, 0)

    def task(i):
        data = f"{n} {k} {optimum+1} {i} {parts} {depth} " + suffix
        run = subprocess.run([exe], input=data, text=True, capture_output=True)
        check(run.returncode == 0, (k, i, run.returncode, run.stderr[:200]))
        lines = run.stdout.splitlines()
        tail = lines.pop().split()
        check(len(tail) == 5 and tail[:3] == ["complete", str(i), str(parts)] and
              int(tail[3]) > 0 and int(tail[4]) >= parts, ("incomplete", k, i))
        check(all(len(s) == n and set(s) <= set("0123"[:k]) for s in lines), "label format")
        return lines, int(tail[3]), int(tail[4])

    jobs = list(pool.map(task, range(parts)))
    check(len(jobs) == parts and len({f for _, _, f in jobs}) == 1, "frontier mismatch")
    return [s for lines, _, _ in jobs for s in lines], sum(v for _, v, _ in jobs)


def masks(p):
    groups = [0] * max(p)
    for i, x in enumerate(p):
        groups[x - 1] |= 1 << i
    return tuple(groups)


def changes(a, b):
    # k<=4. Enumerate all injections from the new groups into the old ones.
    return 767 - max(sum((x & y).bit_count() for x, y in zip(choice, b))
                     for choice in permutations(a, len(b)))


def solve(root, workers=5):
    """Return suffix DP lower bounds on contracted relaxation vectors.

    result[k] maps a tuple of parent labels in data/materials.csv order to a
    lower bound for continuing that vector down to 1. All labels start at 1.
    Ignoring some coloring constraints enlarges the set. Only the winning
    trajectory needs a complete coloring for equality of the overall bound.
    """
    iso = Path(root).resolve() / "followup/isolation"
    sys.path.insert(0, str(iso))
    from independent import load, rows, can_fit, branch_domains
    from verify2_4 import contract, build_rules
    check(workers > 0, "workers")
    graph, anchors = load(Path(root).resolve())
    ids = list(graph)
    check(len(ids) == 767, "record count")
    costs = {int(row["k"]): int(row["lower"]) for row in rows(iso / "results48.csv")}
    check([costs[k] for k in (1, *KS)] == [100662, 28871, 13146, 7560], "costs")
    domains = branch_domains(graph, anchors)
    cases = {key: contract(graph, anchors, d, key) for key, d in domains.items()}
    # A single global partition of records into independent twin classes works
    # in every branch. A class containing a clique anchor is already forced.
    twins = {}
    for x in ids:
        twins.setdefault(frozenset(graph[x]), []).append(x)
    check(len(twins) == 172, "open-neighborhood count")
    for member in twins.values():
        for idx, _, _ in cases.values():
            check(len({idx[x] for x in member}) == 1, "split twin block")
    rules = json.loads((iso / "cuts2_4.json").read_text(encoding="utf-8"))
    rules["4"] = json.loads((iso / "exact4.json").read_text(encoding="utf-8"))
    vectors = {1: {(1,) * 767}}
    with TemporaryDirectory(prefix="suffix_") as tmp, ThreadPoolExecutor(workers) as pool:
        exe = compile_cpp(tmp)
        for k in KS:
            vectors[k] = set()
            for key, case in cases.items():
                idx = case[0]
                extra = build_rules(rules[str(k)]["/".join(key)], idx, domains[key],
                                    anchors, graph, can_fit)
                hits, nodes = enumerate_branch(exe, pool, k, costs[k], case, extra)
                print("PASS", k, "/".join(key), "leaves", len(hits), "nodes", nodes, flush=True)
                order = [idx[x] for x in ids]
                for line in hits:
                    p = tuple(int(line[i]) + 1 for i in order)
                    if len(set(p)) == k:
                        vectors[k].add(p)
    check([len(vectors[k]) for k in KS] == [4, 48, 3456], "vector counts")
    seed, = vectors[1]
    dp = {1: {seed: 0}}
    for k in KS:
        best = 767
        dp[k] = {}
        before = [(masks(q), val) for q, val in dp[k-1].items()]
        for p in vectors[k]:
            a = masks(p)
            continuation = [(changes(a, b), val) for b, val in before]
            best = min(best, min(x for x, _ in continuation))
            dp[k][p] = min(x + val for x, val in continuation)
        minimum = min(dp[k].values())
        check(best == EXPECT[k] and minimum == sum(EXPECT[i] for i in range(2, k+1)),
              ("minimum", k, best, minimum))
        print("PASS", k, "vectors", len(dp[k]), "step lower", best, "suffix lower", minimum)
    raw = rows(HERE / "witness.csv")
    check([r["id"] for r in raw] == ids, "witness IDs")
    pos = {x: i for i, x in enumerate(ids)}
    edges = [(i, pos[y]) for i, x in enumerate(ids) for y in graph[x] if i < pos[y]]
    previous = None
    for k in (1, *KS):
        p = tuple(int(r[f"group{k}"]) for r in raw)
        c = tuple(int(r[f"color{k}"]) for r in raw)
        check(set(p) == set(range(1, k+1)) and set(c) == set(range(1, 49)) and
              len(set(zip(p, c))) == 48, ("nesting", k))
        check(sum(p[x] == p[y] for x, y in edges) == costs[k] and
              not any(c[x] == c[y] for x, y in edges), ("pair counts", k))
        if previous:
            check(changes(masks(p), previous) == EXPECT[k], ("transition", k))
        previous = masks(p)
    print("PASS 4 -> 3 -> 2 -> 1. All step minima jointly attainable, 105+328+208=641.")
    return dp


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=HERE.parents[2])
    parser.add_argument("--workers", type=int, default=min(os.cpu_count() or 1, 5))
    args = parser.parse_args()
    solve(args.root, args.workers)
