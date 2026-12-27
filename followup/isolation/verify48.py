"""Check the K=1..48 comparison from the repository root.

    python -B followup/isolation/verify48.py . --workers 7
    python -B followup/isolation/verify48.py . --workers 7 --full

Both commands recount all 48 unrestricted and 48 conditional witnesses.
Default replays conditional bounds 2..14 and 22..26 and equality at 1 and
27..48. It reads the published 15..21 bounds without replaying those proofs.
--full also replays 15..21 and runs the complete unrestricted ccn prove,
which writes results/bounds.csv. No random sampling or network access.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
FIELDS = ["k", "free", "lower", "upper", "extra_min", "extra_max"]
KS = range(1, 49)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        data = csv.DictReader(f)
        require(data.fieldnames and len(set(data.fieldnames)) == len(data.fieldnames),
                ("CSV header", path.name))
        out = list(data)
    require(all(None not in r and None not in r.values() for r in out), ("CSV row", path.name))
    return out


def results():
    raw = read(HERE / "results48.csv")
    require(len(raw) == 48 and list(raw[0]) == FIELDS, "results48.csv schema")
    rows = [tuple(int(r[x]) for x in FIELDS) for r in raw]
    require([r[0] for r in rows] == list(KS), "K coverage")
    return {r[0]: r[1:] for r in rows}


def assignments(path, ids, field="target_id"):
    raw = read(path)
    by_id = {r[field]: r for r in raw}
    require(len(raw) == len(by_id) == 767 and set(by_id) == set(ids), ("ID coverage", path.name))
    return [by_id[x] for x in ids]


def column(data, field, size):
    v = [int(r[field]) for r in data]
    require(set(v) == set(range(1, size + 1)), ("nonempty labels", field))
    return v


def recount(root, table):
    from independent import load
    g, clique = load(root)
    ids = list(g)
    pos = {v: j for j, v in enumerate(ids)}
    edges = [(i, pos[y]) for i, x in enumerate(ids) for y in g[x] if i < pos[y]]
    require(len(edges) == 100662 and len(clique) == 48, "baseline or clique")
    alloc = root / "certificates/allocations"
    free = assignments(alloc / "minimum.csv", ids, "id")
    other = assignments(alloc / "other.csv", ids, "id")
    split = assignments(root / "followup/sequence/00_source/refinements.csv", ids, "id")
    by_k = {}
    for a, b in ((2, 4), (5, 11), (12, 15), (16, 21)):
        source = HERE / "search" if a == 12 else HERE
        data = assignments(source / f"witnesses_{a}_{b}.csv", ids)
        for k in range(a, b + 1):
            by_k[k] = data

    def count(v):
        return sum(v[i] == v[j] for i, j in edges)

    for k in KS:
        first = column(free, f"K{k}", k)
        if k in by_k:
            parent = column(by_k[k], f"group{k}", k)
            cell = column(by_k[k], f"color{k}", 48)
        elif 22 <= k <= 26:
            parent = column(other, f"final48_K{k}", k)
            cell = column(other, f"final48_K{k}_cell", 48)
        else:
            parent = first
            cell = column(split, f"K{k}", 48)
        require(len(set(zip(parent, cell))) == 48 and count(cell) == 0, ("refinement", k))
        f, lower, upper, a, b = table[k]
        require((count(first), count(parent)) == (f, upper), ("witness costs", k))
        require(f <= lower <= upper and (a, b) == (lower - f, upper - f), ("interval", k))
        require((a > 0) == (2 <= k <= 26), ("conflict", k))
        require(lower == upper, ("conditional optimum not closed", k))
        if k == 1 or k >= 27:
            require(lower == upper == f, ("equal optima", k))
    print("PASS 48 unrestricted costs and 48 upper witnesses, 767 records, 48 nested cells, "
          "zero internal conflicts, both differences", flush=True)


def compare_published(table):
    from verify2_4 import FREE, LOW, HIGH
    from verify4 import COST, FREE as FREE4
    require(table[4][:3] == (FREE4, COST, COST), "K=4 exact bound")
    for k in (2, 3):
        require(table[k][:3] == (FREE[k], LOW[k], HIGH[k]), ("2..4 certificate", k))
    for filename, keys in (("bounds_exact5_11.csv", range(5, 12)), ("intervals.csv", range(16, 22))):
        rows = read(HERE / filename)
        require([int(r["k"]) for r in rows] == list(keys), filename)
        for k, row in zip(keys, rows):
            require(table[k][:3] == tuple(int(row[x]) for x in ("free", "lower", "upper")),
                    ("published bounds", k))
    for k, exact in enumerate((465, 370, 302, 242, 195, 162, 135, 111, 92, 77), 12):
        require(table[k][1] == table[k][2] == exact, ("exact bound", k))


def fast_bounds(root, table):
    from ccn import bounds, conflict
    # The 48-clique checked by independent.load bounds K=32..48.
    require(table[1][1] == 100662, "only possible one-group cost")
    for k in range(32, 49):
        require(bounds.balanced(48, k) == table[k][1], ("clique", k))
    # This particular certificate has only a small search tree.
    cert = json.loads((root / "certificates/bounds.json").read_text(encoding="utf-8-sig"))
    item, = [c for c in cert if c["groups"] == list(range(27, 32)) and c["graph"] == "reduced"]
    lower, _, _ = bounds.certificate(item, {"reduced": bounds.Reduced("reduced")})
    for k in range(27, 32):
        require(lower[k] == table[k][1], ("free price bound", k))
    for k in range(22, 27):
        require(conflict.lower(k) == table[k][1], ("conditional lower bound", k))
    print("PASS K=1 and K=22..48 lower bounds", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", default=HERE.parents[1], type=Path)
    parser.add_argument("--workers", type=int, default=min(6, os.cpu_count() or 1))
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    require(args.workers > 0 and __debug__, "Use positive workers and disable Python -O")
    root = args.root.resolve()
    sys.path.insert(0, str(root))
    sys.path.insert(0, str(HERE))
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["PYTHONUTF8"] = "1"
    workers = str(args.workers)

    def run(*cmd):
        print(">>> python -B", *cmd, flush=True)
        subprocess.run([sys.executable, "-B", *cmd], cwd=root, check=True)

    def script(name, *args):
        run((HERE / name).relative_to(root).as_posix(), ".", *args)

    table = results()
    recount(root, table)
    compare_published(table)
    fast_bounds(root, table)
    for k in (2, 3):
        script("verify2_4.py", "--only", str(k), "--workers", workers)
    script("verify4.py", "--workers", workers)
    script("verify_exact5_11.py", "--workers", workers)
    script("cross5_11.py", "--workers", workers)
    script("verify12_14.py")
    if args.full:
        script("verify15.py")
        script("independent.py")
        script("verify21.py")
        run("-m", "ccn", "prove", "--workers", workers)
        proof = read(root / "results/bounds.csv")
        base = [r for r in proof if r["judgment"] == "기준 판정"]
        require(len(proof) == 98 and [int(r["groups"]) for r in base] == list(range(1, 50)),
                "unrestricted proof coverage")
        for k, row in zip(KS, base):
            require(int(row["incompatible_pairs_of_allocation"]) ==
                    int(row["proved_lower_bound"]) == table[k][0], ("free optimum", k))
        print("PASS full baseline and all conditional lower bounds")
    else:
        print("Partial proof replay. K=15..21 conditional and K=2..26 unrestricted lower "
              "bounds require --full. Witness costs were recounted for every K.")
    require(table == results(), "results48.csv changed during audit")
    print("PASS results48.csv: 48 rows, 25 conflicts, 48 exact conditional costs, 0 intervals")


if __name__ == "__main__":
    main()
