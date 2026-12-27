"""Check the K=2..4 isolation certificates. Standard library and a C++17 compiler."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
LOW = {2: 28871, 3: 13146, 4: 7396}
HIGH = {2: 28871, 3: 13146, 4: 7560}
FREE = {2: 28805, 3: 12997, 4: 7328}
EXPECTED = {("T0752",): 153, ("T0798", "T0681"): 153, ("T0798", "T0738"): 147}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def compile_cpp(folder):
    src = HERE / "partition24.cpp"
    app = Path(folder) / ("partition24.exe" if os.name == "nt" else "partition24")
    compiler = next((shutil.which(name) for name in (os.getenv("CXX"), "g++", "clang++", "cl")
                     if name and shutil.which(name)), None)
    if not compiler:
        raise RuntimeError("Use a C++17 compiler on PATH or set CXX")
    if Path(compiler).name.lower() in ("cl", "cl.exe"):
        args = ["/nologo", "/utf-8", "/EHsc", "/std:c++17", "/O2", str(src), "/Fe:" + str(app)]
    else:
        args = ["-std=c++17", "-O3", str(src), "-o", str(app)]
    subprocess.run([compiler, *args], cwd=folder, check=True, stdout=subprocess.DEVNULL)
    return str(app)


def read_map(path, key):
    with path.open(encoding="utf-8-sig", newline="") as f:
        data = list(csv.DictReader(f))
    result = {v[key]: v for v in data}
    require(len(result) == len(data) == 767, "ID coverage")
    return result


def witnesses(root, graph, selected):
    actual = read_map(HERE / "witnesses_2_4.csv", "target_id")
    free = read_map(root / "certificates/allocations/minimum.csv", "id")
    require(set(graph) == set(actual) == set(free), "IDs")
    edges = [(x, y) for x in graph for y in graph[x] if x < y]
    require(len(edges) == 100662, "graph")
    for k in selected:
        parent = {x: int(actual[x]["group" + str(k)]) for x in graph}
        final = {x: int(actual[x]["color" + str(k)]) for x in graph}
        plain = {x: int(free[x]["K" + str(k)]) for x in graph}
        require(set(parent.values()) == set(plain.values()) == set(range(1, k+1)), "group labels")
        require(set(final.values()) == set(range(1, 49)), "cell labels")
        require(len({(parent[x], final[x]) for x in graph}) == 48, "crossed boundaries")
        require(all(final[x] != final[y] for x, y in edges), "incompatible pair within a cell")
        a = sum(plain[x] == plain[y] for x, y in edges)
        b = sum(parent[x] == parent[y] for x, y in edges)
        require((a, b) == (FREE[k], HIGH[k]), (k, a, b))
        print(f"PASS witness K={k} free={a} conditional={b} cells=48 final=0", flush=True)


def contract(graph, names, domains, branch):
    classes = {}
    for v in sorted(graph):
        allowed = domains[v]
        require(allowed and allowed <= names, "domain")
        # A forced cell is one block. Each free class has identical open neighborhoods.
        key = next(iter(allowed)) if len(allowed) == 1 else frozenset(graph[v])
        classes.setdefault(key, []).append(v)
    groups = list(classes.values())
    require(len(groups) == EXPECTED[branch], "block count")
    idx = {v: i for i, block in enumerate(groups) for v in block}
    require(len({idx[a] for a in names}) == 48, "distinct anchors")
    for block in groups:
        require(all(domains[v] == domains[block[0]] for v in block), "unequal domains")
        require(all(graph[v].isdisjoint(block) for v in block), "internal edge")
    anchor = [int(len(block) == 1 and block[0] in names) for block in groups]
    require(sum(anchor) == 32, "singletons")
    for i, block in enumerate(groups):
        if len(block) == 1 and all(groups[j][0] in graph[block[0]]
                                   for j, a in enumerate(anchor) if a):
            anchor[i] = 1
    matrix = [[0]*len(groups) for _ in groups]
    for x in graph:
        for y in graph[x]:
            matrix[idx[x]][idx[y]] += 1
    require(sum(map(sum, matrix)) == 201324, "cost mass")
    return idx, anchor, matrix


def build_rules(cuts, idx, domains, names, graph, can_fit):
    # If each positive record is in one parent, a valid coloring needs at
    # least one of the listed anchor records in the very same parent.
    extra = [len(cuts)]
    for positive, needed in cuts:
        require(len(positive) >= 1 and len(needed) >= 1, "empty rule")
        require(set(positive) <= set(graph) and set(needed) <= names, "unknown member")
        blocks = [idx[x] for x in positive + needed]
        require(len(blocks) == len(set(blocks)), "duplicate block")
        left = {x: domains[x] - set(needed) for x in positive}
        require(not can_fit(left, graph), ("invalid rule", positive, needed))
        extra.extend([len(positive), len(blocks), *blocks])
    return extra


def exclude(program, k, instance, extra, pool):
    _, anchor, matrix = instance
    parts, depth = (127, 9) if k == 4 else (1, 0)
    body = " ".join(map(str, [*anchor, *(v for row in matrix for v in row), *extra]))

    def one(piece):
        line = f"{len(anchor)} {k} {LOW[k]} {piece} {parts} {depth} " + body
        proc = subprocess.run([program], text=True, input=line, capture_output=True)
        words = proc.stdout.split()
        require(proc.returncode == 0 and len(words) == 5 and
                words[:3] == ["complete", str(piece), str(parts)],
                (k, piece, proc.returncode, proc.stdout[:400], proc.stderr[:400]))
        return int(words[3]), int(words[4])

    records = list(pool.map(one, range(parts)))
    require(len(records) == parts and len({f for _, f in records}) == 1 and
            all(n > 0 and f > 0 for n, f in records), "frontier consistency")
    return sum(n for n, _ in records), records[0][1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=HERE.parents[1])
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    parser.add_argument("--only", type=int, choices=LOW)
    parser.add_argument("--witness-only", action="store_true")
    args = parser.parse_args()
    require(args.workers > 0, "workers")
    root = args.root.resolve()
    sys.path.insert(0, str(root / "followup/isolation"))
    from independent import branch_domains, can_fit, load
    graph, names = load(root)
    selected = [args.only] if args.only else sorted(LOW)
    witnesses(root, graph, selected)
    if args.witness_only:
        print("Witnesses only. No lower bound replayed.")
        return
    domains = branch_domains(graph, names)
    require(set(domains) == set(EXPECTED), "branch coverage")
    cases = {case: contract(graph, names, domains[case], case) for case in EXPECTED}
    rules = json.loads((HERE / "cuts2_4.json").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="iso24_") as scratch, \
            ThreadPoolExecutor(max_workers=args.workers) as pool:
        program = compile_cpp(scratch)
        for k in selected:
            for branch, instance in cases.items():
                key = "/".join(branch)
                extra = build_rules(rules[str(k)][key], instance[0], domains[branch], names,
                                    graph, can_fit)
                nodes, frontier = exclude(program, k, instance, extra, pool)
                print(f"PASS K={k} branch={key} blocks={len(instance[1])} rules={extra[0]} "
                      f"lower={LOW[k]} nodes={nodes} frontier={frontier}", flush=True)
            require(FREE[k] < LOW[k] <= HIGH[k], "unexpected interval")
            print(f"PASS K={k} conditional=[{LOW[k]},{HIGH[k]}] "
                  f"extra=[{LOW[k]-FREE[k]},{HIGH[k]-FREE[k]}]", flush=True)
    print("PASS original graph only. Unconstrained optimality is checked separately by ccn prove.")


if __name__ == "__main__":
    main()
