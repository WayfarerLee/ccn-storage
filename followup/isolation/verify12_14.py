"""Exact 48-cell bounds for K=12,13,14. No optimizer or floating-point test."""
import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from independent import load, branch_domains, require, rows

HERE = Path(__file__).resolve().parent
OPT = {12: 465, 13: 370, 14: 302}


def unique(pairs):
    require(len(dict(pairs)) == len(pairs), "duplicate key")
    return dict(pairs)


def build(graph, anchors, domain):
    fixed = {a: {x for x in graph if domain[x] == {a}} for a in anchors}
    twins = defaultdict(list)
    for x in graph:
        require(domain[x] and domain[x] <= anchors, "invalid domain")
        if len(domain[x]) > 1:
            twins[frozenset(graph[x])].append(x)
    groups = {**fixed, **{v[0]: set(v) for v in twins.values()}}
    h = sorted(a for a in anchors if len(fixed[a]) > 1)
    c = sorted(anchors - set(h))
    ids = h + c + [v[0] for v in twins.values()]
    require(len(h) == 16 and len(c) == 32 and 48 < len(ids) <= 180, "dimensions")
    require(len(set(ids)) == len(groups) == len(ids), "representatives")
    require(sum(map(len, groups.values())) == len(graph) == 767, "contraction")
    for v in ids:
        require(v in groups[v] and all(domain[w] == domain[v] for w in groups[v]), v)
    m = [[sum(len(graph[x] & groups[w]) for x in groups[v]) for w in ids] for v in ids]
    require(sum(map(sum, m)) == 201324 and all(m[i][i] == 0 for i in range(len(m))), "edges")
    require(all(m[i][j] == len(groups[ids[i]]) for i in range(48)
                for j in range(16, 48) if i != j), "singleton identity")
    masks = [sum(1 << ids.index(a) for a in domain[v]) for v in ids]
    return ids, masks, [len(groups[v]) for v in ids], m


def money(v):
    require(type(v) is int and 0 <= v <= 10**12, "invalid coefficient")
    return v


def bound(exe, model, k, tree, trace=()):
    ids, masks, sizes, matrix = model
    if "pair" in tree:
        require(set(tree) == {"pair", "same", "apart"}, "both children required")
        a, b = tree["pair"]
        require(a != b and a in ids[:16] and b in ids[:16], "bad split")
        mask = (1 << ids.index(a)) | (1 << ids.index(b))
        require(mask not in map(abs, trace), "repeated split")
        return (bound(exe, model, k, tree["same"], trace+(mask,)) +
                bound(exe, model, k, tree["apart"], trace+(-mask,)))
    require(set(tree) == {"scale", "limit", "weights", "triples"}, "leaf keys")
    scale, cap = money(tree["scale"]), money(tree["limit"])
    require(1 <= scale <= 10**9 and cap > 0, "scale or cap")
    require(set(tree["weights"]) <= set(ids), "unknown weight")
    w = [money(tree["weights"].get(x, 0)) for x in ids]
    triples = []
    for fee, a, b, c in tree["triples"]:
        ix = [ids.index(x) for x in (a, b, c)]
        require(len(set(ix)) == 3 and not set(ix).intersection(range(16, 48)), "triple")
        triples.append([*ix, money(fee)])
    require(len(triples) <= 1000, "too many triples")
    lines = [[len(ids), scale, cap, len(triples), len(trace)], *zip(w, masks, sizes),
             *matrix, *triples, trace]
    payload = "".join(" ".join(map(str, r)) + "\n" for r in lines)
    out = subprocess.run([str(exe)], input=payload, text=True, capture_output=True)
    require(out.returncode == 0 and re.fullmatch(r"verified [0-9]+", out.stdout.strip()),
            (k, trace, out.returncode, out.stdout[:200], out.stderr[:200]))
    numerator = sum(w) - sum(r[-1] for r in triples) - k * cap
    return [-(-numerator // scale)]


def verify(root, exe):
    g, anchors = load(root)
    branches = branch_domains(g, anchors)
    models = {key: build(g, anchors, d) for key, d in branches.items()}
    proofs = json.loads((HERE / "exact12_14.json").read_text(encoding="utf8"),
                        object_pairs_hook=unique)
    expected = set(product(OPT, branches))
    results = {}
    for rec in proofs:
        k, key = rec["k"], tuple(rec["branch"])
        require(type(k) is int and (k, key) in expected, "bad or duplicate case")
        expected.remove((k, key))
        vals = bound(exe, models[key], k, rec["tree"])
        results[k, key] = vals
        print("PASS K", k, ",".join(key), "leaf bounds", *vals)
    require(not expected and sum(map(len, results.values())) == 21, "incomplete tree")
    witness = rows(HERE / "search/witnesses_12_15.csv")
    require(len(witness) == len(g) and {r["target_id"] for r in witness} == set(g), "IDs")
    for k in OPT:
        low = min(min(results[k, key]) for key in branches)
        parent = {r["target_id"]: int(r[f"group{k}"]) for r in witness}
        cell = {r["target_id"]: int(r[f"color{k}"]) for r in witness}
        require(len(set(parent.values())) == k and len(set(cell.values())) == 48 and
                len({(parent[v], cell[v]) for v in g}) == 48, "nesting")
        require(all(cell[v] != cell[w] for v in g for w in g[v]), "cell conflict")
        cost = sum(parent[v] == parent[w] for v in g for w in g[v] if v < w)
        require(low == cost == OPT[k], (k, low, cost))
        print("PASS K", k, "lower", low, "upper", cost, "cells 48 residual 0")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?", default=Path("."))
    root = parser.parse_args().root.resolve()
    src = HERE / "exact12_14.cpp"
    with tempfile.TemporaryDirectory(prefix="ccn4812-") as tmp:
        exe = Path(tmp).resolve() / "check.exe"
        cxx = shutil.which("g++") or shutil.which("clang++")
        if cxx:
            cmd = [cxx, "-O3", "-std=c++17", str(src), "-o", str(exe)]
        else:
            require(shutil.which("cl"), "C++17 compiler required")
            cmd = ["cl", "/nologo", "/O2", "/EHsc", "/std:c++17", "/utf-8", str(src), "/Fe:"+str(exe)]
        subprocess.run(cmd, cwd=tmp, check=True, stdout=subprocess.PIPE)
        verify(root, exe)


if __name__ == "__main__":
    main()
