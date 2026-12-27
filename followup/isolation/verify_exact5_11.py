"""Verify K=5..11 lower/upper certificates on the original 767-record graph.

python -B followup/isolation/verify_exact5_11.py . --workers 5
Each leaf is proved separately by exact integer tests, independent of the search LP.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
KEYS = (("T0752",), ("T0798", "T0681"), ("T0798", "T0738"))
KS = range(5, 12)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def natural(x):
    require(type(x) is int and 0 <= x <= 10**11, "integer or range")
    return x


def unique(seq):
    obj = dict(seq)
    require(len(seq) == len(obj), "duplicate key")
    return obj


def compile_program(tmp):
    src = HERE / "price_exact5_11.cpp"
    exe = Path(tmp) / ("price_exact.exe" if os.name == "nt" else "price_exact")
    cxx = next((shutil.which(name) for name in (os.environ.get("CXX"), "g++", "clang++", "cl")
                if name and shutil.which(name)), None)
    require(cxx, "C++17 compiler required")
    if Path(cxx).name.lower() in ("cl", "cl.exe"):
        cmd = [cxx, "/nologo", "/O2", "/EHsc", "/std:c++17", "/utf-8", str(src), "/Fe:" + str(exe)]
    else:
        cmd = [cxx, "-O3", "-std=c++17", str(src), "-o", str(exe)]
    subprocess.run(cmd, cwd=tmp, check=True, stdout=subprocess.PIPE)
    return exe


def contract(graph, names, domains):
    fixed = {v: {i for i in graph if domains[i] == {v}} for v in names}
    require(all(v in s for v, s in fixed.items()), "anchor identity")
    heavy = sorted(v for v in names if len(fixed[v]) > 1)
    singles = sorted(names - set(heavy))
    require((len(heavy), len(singles)) == (16, 32), "cell counts")
    twins = defaultdict(list)
    for v in graph:
        require(domains[v] and domains[v] <= names, "domains")
        if len(domains[v]) > 1:
            twins[frozenset(graph[v])].append(v)
    free = {}
    for group in twins.values():
        require(all(domains[v] == domains[group[0]] for v in group), "different host sets")
        free[group[0]] = set(group)
    ids = heavy + singles + list(free)
    blocks = {**fixed, **free}
    require(len(ids) == len(blocks) < 175 and sum(map(len, blocks.values())) == 767
            and set.union(*blocks.values()) == set(graph), "not a partition")
    M = [[sum(len(graph[x] & blocks[b]) for x in blocks[a]) for b in ids] for a in ids]
    require(not any(M[j][j] for j in range(len(ids))) and sum(map(sum, M)) == 201324,
            "contraction changed edge count")
    require(all(M[i][j] == 1 for i in range(16, 48) for j in range(16, i)), "core clique")
    hosts = [sum(1 << ids.index(h) for h in domains[v]) for v in ids]
    return ids, M, hosts, [len(blocks[v]) for v in ids]


def parts(tree, k, n, path=()):
    require(type(tree) is dict, "malformed tree")
    if "split" in tree:
        require(set(tree) == {"split", "yes", "no"}, "missing or extra branch")
        m = natural(tree["split"])
        if m < 65536:
            require(m.bit_count() == 2, "two distinct forced blocks required")
        else:
            h, u = divmod(m - 65536, 256)
            require(0 <= h < 16 and 48 <= u < n, "invalid forced and unforced pair")
        require(m not in path and -m not in path, "duplicate split")
        yield from parts(tree["yes"], k, n, path + (m,))
        yield from parts(tree["no"], k, n, path + (-m,))
        return
    require(set(tree) == {"k", "y", "triples", "d", "branch"}, "malformed leaf")
    require(natural(tree["k"]) == k and tuple(tree["branch"]) == path and
            all(type(i) is int for i in tree["branch"]), "incorrect leaf path")
    yield path, tree


def certify(program, model, job):
    key, k, path, leaf = job
    ids, M, hosts, size = model[key]
    n = len(ids)
    y = [natural(x) for x in leaf["y"]]
    trip = leaf["triples"]
    d = natural(leaf["d"])
    require(0 < d <= 10**8 and len(y) == n + 1 + len(trip) and len(trip) <= 1000, "score data")
    for t in trip:
        require(len(t) == len(set(t)) == 3 and all(natural(v) < n and not 16 <= v < 48
                for v in t), "invalid penalty")
    data = [f"{n} {d} {y[n]} {len(trip)} 1"]
    data.extend(f"{y[j]} {hosts[j]} {size[j]}" for j in range(n))
    data.extend(" ".join(map(str, row)) for row in M)
    data.extend(f"{a} {b} {c} {p}" for (a, b, c), p in zip(trip, y[n+1:]))
    data.extend(map(str, path))
    run = subprocess.run([str(program)], input="\n".join(data) + "\n",
                         text=True, capture_output=True)
    words = run.stdout.split()
    require(run.returncode == 0 and len(words) == 4 and words[0] == "ok"
            and int(words[1]) > 0, ("unverified", k, key, path, run.returncode,
                                     run.stdout[:300], run.stderr[:300]))
    raw = sum(y[:n]) - k * y[n] - sum(y[n+1:])
    return k, key, path, raw, d, -(-raw // d), int(words[1])


def witnesses(root, graph, read):
    source = root / "followup/isolation"
    data = read(source / "witnesses_5_11.csv")
    basic = read(root / "certificates/allocations/minimum.csv")
    require([r["target_id"] for r in data] == [r["id"] for r in basic] == list(graph),
            "record coverage")
    edges = [(x, y) for x in graph for y in graph[x] if x < y]
    require(len(edges) == 100662, "edge count")
    result = {}
    for k in KS:
        def labels(rows, prefix, count):
            v = {x: int(r[prefix + str(k)]) for x, r in zip(graph, rows)}
            require(set(v.values()) == set(range(1, count+1)), "label coverage")
            return v
        g = labels(data, "group", k)
        c = labels(data, "color", 48)
        f = labels(basic, "K", k)
        require(len({(g[x], c[x]) for x in graph}) == 48 and
                all(c[x] != c[y] for x, y in edges), ("invalid 48-cell refinement", k))
        result[k] = tuple(sum(v[x] == v[y] for x, y in edges) for v in (f, g))
    return result


def verify(root, exe, workers):
    sys.path.insert(0, str(root / "followup/isolation"))
    from independent import load, branch_domains, rows
    graph, names = load(root)
    domains = branch_domains(graph, names)
    require(set(domains) == set(KEYS), "branch coverage")
    models = {b: contract(graph, names, domains[b]) for b in KEYS}
    costs = witnesses(root, graph, rows)
    cert = json.loads((HERE / "exact5_11.json").read_text(encoding="utf-8-sig"),
                      object_pairs_hook=unique)
    required = set(product(KEYS, KS))
    todo = []
    for item in cert:
        k, key = natural(item["k"]), tuple(item["branch"])
        require((key, k) in required and set(item) == {"branch", "k", "tree"}, "entry")
        required.remove((key, k))
        for path, leaf in parts(item["tree"], k, len(models[key][0])):
            todo.append((key, k, path, leaf))
    require(not required, "incomplete coverage")
    limits = defaultdict(list)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for k, key, path, p, d, lower, visits in pool.map(lambda j: certify(exe, models, j), todo):
            print("PASS leaf", k, ",".join(key), list(path), "score", f"{p}/{d}",
                  "ceiling", lower, "nodes", visits, flush=True)
            limits[k, key].append(lower)
    summary = rows(HERE / "bounds_exact5_11.csv")
    require([int(x["k"]) for x in summary] == list(KS), "bounds coverage")
    result = {}
    for row in summary:
        k = int(row["k"])
        free, upper = costs[k]
        per_branch = [min(limits[k, key]) for key in KEYS]
        lower = min(per_branch)
        require(free < lower <= upper and
                (free, lower, upper) == tuple(int(row[t]) for t in ("free", "lower", "upper")),
                ("bounds mismatch", k, free, lower, upper))
        print("PASS K", k, "branches", *per_branch, "lower", lower, "upper", upper,
              "exact" if lower == upper else "interval", flush=True)
        result[k] = lower, upper
    print("PASS 21 branch trees,", len(todo), "leaves, seven 48-cell refinements")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path("."))
    parser.add_argument("--workers", type=int, default=min(5, os.cpu_count() or 1))
    args = parser.parse_args()
    require(args.workers > 0, "workers")
    with tempfile.TemporaryDirectory(prefix="ccn_price_") as tmp:
        verify(args.root.resolve(), compile_program(tmp), args.workers)


if __name__ == "__main__":
    main()
