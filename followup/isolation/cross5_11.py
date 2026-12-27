"""Replay all leaf inequalities with a second search order. Check a rejected candidate.
Uses shared tree parsing and data. No optimizer needed. Run from the repository root.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from independent import load, branch_domains, require, can_fit
from verify12_14 import build
from verify_exact5_11 import parts, certify, unique

HERE = Path(__file__).resolve().parent


def compile_cpp(tmp):
    name = Path(tmp).resolve() / "second.exe"
    src = HERE / "cross5_11.cpp"
    compiler = shutil.which("g++") or shutil.which("clang++") or shutil.which("cl")
    require(compiler, "C++17 compiler required")
    if Path(compiler).stem.lower() == "cl":
        args = ["/nologo", "/O2", "/EHsc", "/utf-8", "/std:c++17", str(src), "/Fe:" + str(name)]
    else:
        args = ["-O3", "-std=c++17", str(src), "-o", str(name)]
    subprocess.run([compiler, *args], check=True, cwd=tmp, stdout=subprocess.PIPE)
    return name


def regression(models, graph, branches, exe):
    # The rejected scores are preserved only for a negative control.
    case = json.loads((HERE / "rejected5.json").read_text(encoding="utf-8"), object_pairs_hook=unique)
    key = ("T0798", "T0681")
    ids, matrix, masks, size = models[key]
    n = len(ids)
    selected = set(case["members"])
    anchors = {ids[j] for j in selected if j < 48}
    candidates = {ids[j]: branches[key][ids[j]] & anchors for j in selected if j >= 48}
    require(can_fit(candidates, graph), "negative control is not a feasible parent")
    _, leaf = next(parts(case["candidate"], 5, n))
    y, d = leaf["y"], leaf["d"]
    pairs = sum(matrix[i][j] for i in selected for j in selected if i < j)
    charge = sum(fee for t, fee in zip(leaf["triples"], y[n+1:]) if len(selected & set(t)) >= 2)
    value = sum(y[j] for j in selected) - d * pairs - charge
    require((value, y[n]) == (2117082687, 2114932728), "changed negative control")
    # Refuse to accept mere noncompletion as evidence of a violation.
    try:
        certify(exe, models, (key, 5, (), leaf))
    except ValueError as error:
        info = error.args[0]
        require(info[0] == "unverified" and info[4] == 3 and int(info[5].split()[0]) > y[n],
                "expected a concrete violating parent")
    else:
        raise ValueError("invalid old candidate passed")
    print("PASS rejected K=5 candidate. Feasible parent score", value, "above cap", y[n])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", nargs="?", type=Path, default=Path("."))
    ap.add_argument("--workers", type=int, default=min(os.cpu_count() or 1, 6))
    args = ap.parse_args()
    graph, anchors = load(args.root.resolve())
    branches = branch_domains(graph, anchors)
    models = {}
    for key, domains in branches.items():
        ids, masks, size, matrix = build(graph, anchors, domains)
        models[key] = ids, matrix, masks, size
    data = (HERE / "exact5_11.json").read_bytes()
    print("SHA256", hashlib.sha256(data).hexdigest(), flush=True)
    todo = []
    cases = set()
    for r in json.loads(data, object_pairs_hook=unique):
        key, k = tuple(r["branch"]), r["k"]
        require((key, k) not in cases and type(k) is int, "duplicate case")
        cases.add((key, k))
        todo.extend((key, k, path, leaf)
                    for path, leaf in parts(r["tree"], k, len(models[key][0])))
    require(cases == {(key, k) for k in range(5, 12) for key in models}, "missing branch")
    require(len(todo) == 44, "leaf count")
    with tempfile.TemporaryDirectory(prefix="ccn5to11-") as tmp:
        exe = compile_cpp(tmp)
        regression(models, graph, branches, exe)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(lambda job: certify(exe, models, job), todo))
    for k, expected in enumerate((4623, 2992, 2042, 1474, 1103, 804, 599), 5):
        lows = [min(r[5] for r in results if r[0] == k and r[1] == b) for b in models]
        require(min(lows) == expected, ("lower", k, lows))
        print("PASS K", k, "branch bounds", *lows, "lower", expected)
    print("PASS 44 leaf inequalities, 21 cases, 7 lower bounds")


if __name__ == "__main__":
    main()
