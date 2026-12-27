"""K=4 with 48 cells: replay integer lower bounds in all three branches.

Usage: python -B followup/isolation/verify4.py . --workers 6
Use --witness-only to check just the two layouts without a C++ compiler.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
COST = 7560
FREE = 7328
BRANCHES = [("T0752",), ("T0798", "T0681"), ("T0798", "T0738")]
PARTS, DEPTH = 127, 9


def check(test, what):
    if not test:
        raise ValueError(what)


def make_program(folder):
    src = HERE / "exact4.cpp"
    exe = Path(folder) / ("exact4.exe" if os.name == "nt" else "exact4")
    cxx = next((shutil.which(n) for n in (os.getenv("CXX"), "g++", "clang++", "cl")
                if n and shutil.which(n)), None)
    if not cxx:
        raise RuntimeError("C++17 required. Use a compiler on PATH or set CXX.")
    if Path(cxx).name.lower() in ("cl", "cl.exe"):
        flags = ["/nologo", "/utf-8", "/EHsc", "/O2", "/std:c++17", str(src), "/Fe:" + str(exe)]
    else:
        flags = ["-std=c++17", "-O3", str(src), "-o", str(exe)]
    subprocess.run([cxx, *flags], cwd=folder, check=True, stdout=subprocess.DEVNULL)
    return str(exe)


def read(path, key):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    data = {r[key]: r for r in rows}
    check(len(data) == len(rows) == 767, "duplicate or missing record")
    return data


def check_layouts(root, graph):
    raw = read(root / "certificates/allocations/minimum.csv", "id")
    rows = read(root / "followup/isolation/witnesses_2_4.csv", "target_id")
    check(set(graph) == set(raw) == set(rows), "record IDs")
    free = {v: int(raw[v]["K4"]) for v in graph}
    group = {v: int(rows[v]["group4"]) for v in graph}
    cell = {v: int(rows[v]["color4"]) for v in graph}
    check(set(free.values()) == set(group.values()) == set(range(1, 5)), "four parents")
    check(set(cell.values()) == set(range(1, 49)), "48 cells")
    check(len({(cell[v], group[v]) for v in graph}) == 48, "a cell spans multiple parents")
    edges = [(i, j) for i in graph for j in graph[i] if i < j]
    check(len(edges) == 100662, "edge total")
    costs = [sum(x[i] == x[j] for i, j in edges) for x in (free, group, cell)]
    check(costs == [FREE, COST, 0], costs)
    print(f"PASS 767 records, 100662 edges, free={FREE}, conditional={COST}, 48 cells, final=0",
          flush=True)


def exclude(exe, case, extra, workers):
    _, anchor, matrix = case
    suffix = " ".join(map(str, [*anchor, *(w for row in matrix for w in row), *extra]))

    def task(p):
        data = f"{len(anchor)} 4 {COST} {p} {PARTS} {DEPTH} " + suffix
        result = subprocess.run([exe], input=data, text=True, capture_output=True)
        tokens = result.stdout.split()
        check(result.returncode == 0 and len(tokens) == 5 and
              tokens[:3] == ["complete", str(p), str(PARTS)],
              (p, result.returncode, result.stdout[:800], result.stderr[:200]))
        return int(tokens[3]), int(tokens[4])

    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(task, range(PARTS)))
    check(len(results) == PARTS and len({m for _, m in results}) == 1 and
          all(a > 0 and b >= PARTS for a, b in results), "inconsistent piece coverage")
    return sum(a for a, _ in results), results[0][1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, nargs="?", default=HERE.parents[1])
    p.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    p.add_argument("--witness-only", action="store_true")
    args = p.parse_args()
    check(args.workers > 0, "workers")
    root = args.root.resolve()
    sys.path.insert(0, str(root / "followup/isolation"))
    from independent import load, branch_domains, can_fit
    from verify2_4 import contract, build_rules
    graph, names = load(root)
    check_layouts(root, graph)
    if args.witness_only:
        print("Witnesses only. No lower bound replayed.")
        return
    domains = branch_domains(graph, names)
    check(set(domains) == set(BRANCHES), "domain coverage")
    rules = json.loads((HERE / "exact4.json").read_text(encoding="utf-8"))
    check(set(rules) == {"/".join(b) for b in BRANCHES}, "rule coverage")
    cases = []
    for branch in BRANCHES:
        key = "/".join(branch)
        instance = contract(graph, names, domains[branch], branch)
        extra = build_rules(rules[key], instance[0], domains[branch], names, graph, can_fit)
        print(f"PASS {key} blocks={len(instance[1])} valid implications={extra[0]}", flush=True)
        cases.append((key, instance, extra))
    with TemporaryDirectory(prefix="iso4_") as folder:
        exe = make_program(folder)
        for key, case, extra in cases:
            nodes, frontier = exclude(exe, case, extra, args.workers)
            print(f"PASS {key} pieces={PARTS} frontier={frontier} nodes={nodes} lower={COST}",
                  flush=True)
    print(f"PASS K=4 conditional optimum={COST}. Difference from free witness={COST-FREE}.")
    print("Run ccn prove separately for the unrestricted lower bound.")


if __name__ == "__main__":
    main()
