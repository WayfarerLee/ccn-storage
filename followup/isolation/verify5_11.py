"""Check both 48-cell bounds for K=5..11 from the repository's public inputs.

python -B followup/isolation/verify5_11.py .
Optional --price PATH uses an existing executable compiled from proofs/price.cpp.
The ordinary unrestricted lower bounds are a separate check (python -m ccn prove).
"""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
KS = range(5, 12)
BRANCHES = (("T0752",), ("T0798", "T0681"), ("T0798", "T0738"))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def unique(items):
    obj = dict(items)
    require(len(obj) == len(items), "duplicate JSON field")
    return obj


def integer(x):
    require(type(x) is int and 0 <= x < 2**36, "nonnegative integer required")
    return x


def contract(graph, names, domain):
    """Keep each forced compartment intact. Consolidate equal open neighbourhoods."""
    block = {v: {x for x in graph if domain[x] == {v}} for v in names}
    require(all(v in s for v, s in block.items()), "fixed anchor")
    twins = defaultdict(list)
    for v in graph:
        require(domain[v] and domain[v] <= names, "empty or invalid domain")
        if len(domain[v]) > 1:
            twins[frozenset(graph[v])].append(v)
    for parts in twins.values():
        require(all(domain[x] == domain[parts[0]] for x in parts), "different domains")
        block[parts[0]] = set(parts)
    ids = sorted(block)
    require(sum(map(len, block.values())) == 767 and set.union(*block.values()) == set(graph),
            "vertex partition")
    costs = [[sum(len(graph[x] & block[b]) for x in block[a]) for b in ids] for a in ids]
    n = len(ids)
    require(n < 199 and all(costs[i][i] == 0 for i in range(n)), "internal edge")
    require(sum(map(sum, costs)) == 201324, "lost edges")
    anchors = [int(x in names and len(block[x]) == 1) for x in ids]
    require(sum(anchors) == 32 and all(costs[i][j] == 1 for i, j in
            itertools.combinations([x for x in range(n) if anchors[x]], 2)), "core")
    return ids, costs, anchors


def certify(obj, reduced, program):
    ids, costs, anchors = reduced
    at = {x: i for i, x in enumerate(ids)}
    require(set(obj["prices"]) == set(ids), "wrong class names")
    w = [integer(obj["prices"][x]) for x in ids]
    d, limit = integer(obj["scale"]), integer(obj["limit"])
    require(d == 1000000 and len(obj["triples"]) <= 1000, "scale or penalty count")
    triples = []
    for penalty, *names in obj["triples"]:
        require(len(names) == len(set(names)) == 3, "three distinct classes required")
        nodes = [at[t] for t in names]
        require(not any(anchors[j] for j in nodes), "anchor in penalty")
        triples.append((integer(penalty), *nodes))
    deduction = sum(row[0] for row in triples)
    require(sum(w) + deduction + d * 100662 < 2**40, "outside safe price range")

    words = [len(ids), d, limit, -1, len(triples), *w, *anchors,
             *itertools.chain.from_iterable(costs), *itertools.chain.from_iterable(triples)]
    task = subprocess.run([str(program)], input=" ".join(map(str, words)),
                          text=True, capture_output=True)
    out = task.stdout.split()
    require(task.returncode == 0 and len(out) == 3 and out[0] == "ok",
            ("price check failed", obj["k"], obj["branch"], task.stdout[:240]))
    visits, reached = map(int, out[1:])
    require(visits > 0 and 0 <= reached <= limit, "invalid price output")
    numerator = sum(w) - deduction - obj["k"] * limit
    lower = -(-numerator // d)
    print("CERT", obj["k"], ",".join(obj["branch"]), "blocks", len(ids), "visits", visits,
          "numerator", numerator, "denominator", d, "ceiling", lower, flush=True)
    return lower


def check(root, program, witness_file):
    sys.path.insert(0, str(root / "followup/isolation"))
    from independent import load, branch_domains, rows
    graph, names = load(root)
    domains = branch_domains(graph, names)
    require(set(domains) == set(BRANCHES), "branch completeness")
    graphs = {b: contract(graph, names, domains[b]) for b in BRANCHES}
    certs = json.loads((HERE / "prices5_11.json").read_text(encoding="utf-8-sig"),
                       object_pairs_hook=unique)
    grid = {}
    for obj in certs:
        k, b = integer(obj["k"]), tuple(obj["branch"])
        require(k in KS and b in BRANCHES and (k, b) not in grid, "certificate key")
        grid[k, b] = certify(obj, graphs[b], program)
    require(set(grid) == set(itertools.product(KS, BRANCHES)), "certificate coverage")
    summary = rows(HERE / "bounds_5_11.csv")
    require([int(r["k"]) for r in summary] == list(KS), "summary coverage")

    current = rows(witness_file)
    baseline = rows(root / "certificates/allocations/minimum.csv")
    require([r["target_id"] for r in current] == [r["id"] for r in baseline] == list(graph),
            "record IDs or order")
    edges = [(x, y) for x in graph for y in graph[x] if x < y]
    require(len(edges) == 100662, "edge list")
    for row in summary:
        k = int(row["k"])
        def column(data, name):
            return {x: int(r[name + str(k)]) for x, r in zip(graph, data)}
        free = column(baseline, "K")
        parent = column(current, "group")
        cell = column(current, "color")
        require(set(free.values()) == set(parent.values()) == set(range(1, k + 1)), "group count")
        require(set(cell.values()) == set(range(1, 49)) and
                len({(cell[x], parent[x]) for x in graph}) == 48,
                "cell count or crossing a group boundary")
        require(all(cell[x] != cell[y] for x, y in edges), "edge inside a cell")
        lower = min(grid[k, b] for b in BRANCHES)
        free_cost, upper = [sum(z[x] == z[y] for x, y in edges) for z in (free, parent)]
        require((free_cost, lower, upper) == tuple(int(row[t]) for t in ("free", "lower", "upper")),
                ("summary does not match", k, free_cost, lower, upper))
        require(free_cost < lower <= upper, ("bounds inconsistent", k))
        print("PASS K", k, "unrestricted witness", free_cost, "conditional", lower, upper,
              "gap", lower - free_cost, upper - free_cost, "final I 0", flush=True)
    print("PASS 21 branch certificates, 7 unrestricted witnesses and 7 refinements into 48 cells")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--price", type=Path, help="compiled proofs/price.cpp")
    parser.add_argument("--witnesses", type=Path, default=HERE / "witnesses_5_11.csv")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.price:
        check(root, args.price.resolve(), args.witnesses)
    else:
        sys.path.insert(0, str(root))
        from ccn.bounds import compiler
        with tempfile.TemporaryDirectory(prefix="iso511-") as work:
            programs = compiler(work, names=("price",))
            require(programs, "C++17 compiler required, or supply --price")
            check(root, programs["price"], args.witnesses)


if __name__ == "__main__":
    main()
