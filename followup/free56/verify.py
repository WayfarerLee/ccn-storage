"""Free K=5 and K=6. Verify the published weights directly on the base graph.
Python >= 3.10 standard library, C++17. No project modules imported.
Run at repository root: python -B followup/free56/verify.py --workers 4
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import combinations
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
from tempfile import TemporaryDirectory


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(root, path):
    with (root / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def graph(root):
    groups = [int(r["group"]) for r in read(root, "data/groups.csv")]
    require(len(groups) == len(set(groups)) == 68, "group IDs")
    rules = {}
    for r in read(root, "data/group_pairs.csv"):
        key = tuple(sorted((int(r["group_a"]), int(r["group_b"]))))
        require(key not in rules and r["compatibility"] in
                {"Compatible", "Caution", "Incompatible"}, ("rule", key))
        rules[key] = r["compatibility"] == "Incompatible"
    bad = {(a, b) for a in groups for b in groups if rules[tuple(sorted((a, b)))]}
    require(len(rules) == 2346, "incomplete rule set")
    items = read(root, "data/materials.csv")
    profiles = {r["id"]: set(map(int, r["groups"].split(";"))) for r in items}
    require(len(items) == len(profiles) == 767 and
            all(s and s <= set(groups) for s in profiles.values()), "records")
    nbr = {i: set() for i in profiles}
    for i, j in combinations(profiles, 2):
        if any((a, b) in bad for a in profiles[i] for b in profiles[j]):
            nbr[i].add(j)
            nbr[j].add(i)
    require(sum(map(len, nbr.values())) == 201324, "edge count")
    return nbr


def instance(root, k, nbr):
    with (root / "certificates/bounds.json").open(encoding="utf-8") as f:
        cert, = [r for r in json.load(f) if r["name"] == str(k)]
    d, limit = cert["scale"], cert["limit"]
    triples, price = cert["triples"], cert["prices"]
    require(cert["groups"] == [k], "K mismatch")
    require(type(limit) == type(d) == int and 0 <= limit <= 10**11 and
            0 < d <= 10**6, "scale or cap")
    require(all(type(q) == int and 0 < q <= 10**10 for q in price.values()), "price")
    for row in triples:
        require(len(row) == 4 and type(row[0]) == int and 0 < row[0] <= 10**10 and
                len(set(row[1:])) == 3 and set(row[1:]) <= price.keys(), "invalid triple")

    # Define the classes on the original graph. A priced ID identifies the
    # entire class containing it, not necessarily just one record.
    classes = defaultdict(list)
    for i in nbr:
        classes[frozenset(nbr[i])].append(i)
    require(len({frozenset(nbr[i]) for i in price}) == len(price), "repeated price")
    sizes = {i: len(classes[frozenset(nbr[i])]) for i in price}
    touched = {i for q, *row in triples for i in row}
    allowed = {i for i in price if sizes[i] == 1 and i not in touched}
    clique = []
    while allowed:
        new = max(allowed, key=lambda i: (len(nbr[i] & allowed), price[i], i))
        clique.append(new)
        allowed &= nbr[new]
    require(clique and all(a in nbr[b] for a, b in combinations(clique, 2)), "clique")
    outside = sorted(price.keys() - set(clique), key=lambda i: (-price[i], i))
    order = clique + outside
    pos = {i: j for j, i in enumerate(order)}
    inputs = [[len(order), len(clique), len(triples), d, limit],
              [sizes[i] for i in order], [price[i] for i in order]]
    inputs += [[int(j in nbr[i]) for j in order] for i in order]
    inputs += [[q, *[pos[i] for i in row]] for q, *row in triples]

    num = sum(price.values()) - sum(q for q, *_ in triples) - k * limit
    rows = read(root, "certificates/allocations/minimum.csv")
    alloc = {r["id"]: int(r[f"K{k}"]) for r in rows}
    require(len(alloc) == len(rows) and nbr.keys() == alloc.keys() and
            set(alloc.values()) == set(range(1, k + 1)), "allocation")
    feasible = sum(alloc[a] == alloc[b] for a in nbr for b in nbr[a] if a < b)
    print(f"K={k} classes={len(classes)} priced={len(price)} "
          f"clique={len(clique)} triples={len(triples)}", flush=True)
    return inputs, num, feasible


def compile_checker(folder):
    name = os.environ.get("CXX")
    command = shutil.which(name) if name else next(
        (shutil.which(x) for x in ("g++", "clang++", "cl") if shutil.which(x)), None)
    require(command, "C++17 compiler not found. On Windows use the x64 Native Tools prompt.")
    source = Path(__file__).resolve().with_name("check.cpp")
    out = Path(folder).resolve() / ("check.exe" if os.name == "nt" else "check")
    if Path(command).stem.lower() == "cl":
        args = ["/nologo", "/std:c++17", "/EHsc", "/utf-8", "/O2", str(source), f"/Fe:{out}"]
    else:
        args = ["-std=c++17", "-O2", str(source), "-o", str(out)]
    subprocess.run([command, *args], cwd=folder, check=True)
    return out


def check(exe, rows, h, reject=False):
    payload = "\n".join(" ".join(map(str, r)) for r in rows) + "\n"
    p = subprocess.run([str(exe), str(h)], input=payload, capture_output=True, text=True)
    if reject:
        require(p.returncode == 3 and p.stdout.startswith("violated "), ("missed", h, p.stdout))
        return 0
    require(p.returncode == 0, (h, p.returncode, p.stdout, p.stderr))
    got, nodes = map(int, p.stdout.split())
    require(got == h and nodes > 0, "incomplete traversal")
    return nodes


def toy_tests(exe):
    # Enumerate all 2^n subsets without using any branch bounds or graph reductions.
    rng = random.Random(134155)
    cases = rejected = 0
    for _ in range(24):
        n = rng.randint(6, 11)
        m = rng.randint(1, min(5, n - 3))
        d = rng.randint(1, 4)
        size = [1] * m + [rng.randint(1, 5) for _ in range(n - m)]
        price = [rng.randint(1, 45) for _ in range(n)]
        adj = [[0] * n for _ in range(n)]
        for i, j in combinations(range(n), 2):
            adj[i][j] = adj[j][i] = 1 if j < m else rng.randrange(2)
        triples = [[rng.randint(1, 24), *rng.sample(range(m, n), 3)]
                   for _ in range(rng.randint(0, 7))]
        best = [-10**8] * (m + 1)
        for mask in range(1 << n):
            selected = {i for i in range(n) if (mask >> i) & 1}
            h = sum(i < m for i in selected)
            score = sum(price[i] for i in selected)
            score -= d * sum(adj[i][j] * size[i] * size[j] for i, j in combinations(selected, 2))
            score -= sum(q for q, *row in triples if len(selected.intersection(row)) >= 2)
            best[h] = max(best[h], score)
        for h, opt in enumerate(best):
            rows = [[n, m, len(triples), d, max(0, opt)], size, price, *adj, *triples]
            check(exe, rows, h)
            cases += 1
            if opt >= 1:
                rows[0][-1] = opt - 1
                check(exe, rows, h, reject=True)
                rejected += 1
    print(f"PASS 24 small graphs, {cases} cardinalities, {rejected} false caps rejected.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path.cwd())
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--test", action="store_true", help="Also run small exhaustive tests")
    args = parser.parse_args()
    require(args.workers > 0, "worker count")
    g = graph(args.root)
    with TemporaryDirectory() as folder, ThreadPoolExecutor(args.workers) as pool:
        exe = compile_checker(folder)
        for k in (5, 6):
            inputs, num, feasible = instance(args.root, k, g)
            _, m, _, d, _ = inputs[0]
            counts = list(pool.map(lambda h: check(exe, inputs, h), range(m + 1)))
            require(len(counts) == m + 1, "missing cardinality")
            lower = -(-num // d)
            require(lower == feasible, ("gap", lower, feasible))
            print(f"PASS K={k} h=0..{m} nodes={sum(counts)} "
                  f"ceil({num}/{d})={lower} witness={feasible}", flush=True)
        if args.test:
            toy_tests(exe)


if __name__ == "__main__":
    main()
