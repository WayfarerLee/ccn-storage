"""Project every conditionally optimal allocation onto possible parent labels.

Input is the same graph and integer price trees as verify48.py --full.
Run that verification first. This additional calculation tests movement.
Python 3.10+, SciPy, NumPy, C++17. No writes in the repository.
"""
import csv, json, sys, os, subprocess, tempfile, shutil, functools
import concurrent.futures as cf
from collections import defaultdict, Counter
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent


# Normalize the two existing tree formats. A leaf whose lower bound
# exceeds target[k] is impossible. All other leaves have slack < one edge.
def conv(t, k, p, l=()):
    if "pair" in t:
        m = sum(1 << p.index(a) for a in t["pair"])
        yield from conv(t["same"], k, p, l + (m,))
        yield from conv(t["apart"], k, p, l + (-m,))
    else:
        yield l, dict(
            y=[t["weights"].get(v, 0) for v in p] + [t["limit"]] + [z[0] for z in t["triples"]],
            triples=[[p.index(a) for a in z[1:]] for z in t["triples"]],
            d=t["scale"],
        )


def cases():
    for f in ["exact5_11", "exact12_14"]:
        for e in json.loads((ISO / (f + ".json")).read_text()):
            k = e["k"]
            b = tuple(e["branch"])
            p, M, h, s = models[b]
            n = len(p)
            tree = cert.parts(e["tree"], k, n) if k < 12 else conv(e["tree"], k, p)
            for l, (path, t) in enumerate(tree):
                y = t["y"]
                d = t["d"]
                tri = t["triples"]
                cap = y[n]
                slack = target[k] * d + k * cap + sum(y[n + 1 :]) - sum(y[:n])
                if slack < 0:
                    continue
                assert 0 <= slack < d
                name = "%02d%s%d" % (k, "ABC"[list(D).index(b)], l)
                yield name, (k, b, path, p, M, h, s, y, d, tri, cap, slack)


def run(job):
    name, (k, b, path, p, M, h, s, y, d, tri, cap, slack) = job
    n = len(p)
    lines = [
        [n, d, cap - slack - 1, len(tri), 1],
        *zip(y, h, s),
        *M,
        *[(*v, f) for v, f in zip(tri, y[n + 1 :])],
        path,
    ]
    payload = "".join(" ".join(map(str, r)) + "\n" for r in lines)
    (BASE / (name + ".in")).write_text(payload, encoding="ascii")
    with (BASE / (name + ".out")).open("wb") as z:
        r = subprocess.run([PROGRAM], input=payload.encode(), stdout=z, stderr=subprocess.PIPE)
    assert r.returncode == 0, (name, r.returncode, r.stderr[:100])


# Exact cover of mandatory blocks by groups whose combined score deficit fits.
def bits(m):
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m -= b


def cover(job):
    name, (k, b, path, p, M, h, s, y, d, tri, cap, slack) = job
    n = len(p)
    src = [(k, tuple(b), tuple(path))]
    hs = sorted(set(range(16)) | set(i for i in range(48, n) if y[i]))
    full = sum(1 << i for i in hs)
    lines = (BASE / (name + ".out")).read_text().splitlines()
    assert lines[-1].startswith("ok ")
    data = {}
    for l in lines[:-1]:
        val, allc, *U = map(int, l.split())
        col = (allc & 65535) + sum(1 << i for i in U)
        assert col not in data
        data[col] = cap - val
    costs = sorted(data.items(), key=lambda x: x[1])
    cov = {j: 0 for j in hs}
    lt = []
    cst = []
    zero = data.get(0, 10**30)
    for idx, (col, t) in enumerate(costs):
        lt.append(col)
        cst.append(t)
        for j in bits(col):
            cov[j] |= 1 << idx
    accept = [(1 << len(lt)) - 1 for i in lt]
    for i, col in enumerate(lt):
        for j in bits(col):
            accept[i] &= ~cov[j]
    from bisect import bisect_right

    count = Counter()
    out = []
    M = np.array(M)

    def check(pool):
        count["covers"] += 1
        if count["covers"] > 200000:
            raise OverflowError
        a = [list(bits(lt[x])) for x in pool]
        cost = sum(M[np.ix_(v, v)].sum() // 2 for v in a)
        add = np.array([M[v, 16:48].sum(axis=0) for v in a])
        slots = (add[:, None, :] + np.arange(32)[None, :, None]).reshape(-1, 32)
        if seats(M, a, target[k], True) is None:
            return
        tot = target[k]
        count["survive"] += 1
        count[int(tot - target[k])] += 1
        out.append(a)

    def rec(left, avail, j, budget, pool):
        count["states"] += 1
        if count["states"] > 1500000:
            raise OverflowError
        if not left:
            if budget >= j * zero:
                check(pool + [lt.index(0)] * j if j else pool)
            return
        if not j:
            return
        avail &= (1 << bisect_right(cst, budget)) - 1
        mn = 10**9
        opt = 0
        for v in bits(left):
            ca = avail & cov[v]
            z = ca.bit_count()
            if z < mn:
                if not z:
                    return
                opt = ca
                mn = z
        for u in bits(opt):
            rec(left ^ lt[u], avail & accept[u], j - 1, budget - cst[u], pool + [u])

    rec(full, (1 << len(lt)) - 1, k, slack, [])
    return out


# Enumerate singleton subsets meeting each group score, including tied optima.
def possibilities(case, lists):
    k, b, path, p, M, h, s, y, d, tri, cap, slack = case

    if not lists:
        return []
    n = len(p)

    @functools.lru_cache(None)
    def col(row):
        fees = sum(f for t, f in zip(tri, y[n + 1 :]) if len(set(t) & set(row)) >= 2)
        base = sum(y[i] for i in row) - d * sum(M[i][j] for i, j in combinations(row, 2)) - fees
        hc = sum(1 << i for i in row if i < 16)
        us = tuple(i for i in row if i >= 48)

        def valid(c):
            def fit(rest):
                if not rest:
                    return True
                i = min(rest, key=lambda i: rest[i].bit_count())
                for j in bits(rest[i]):
                    if fit({x: (dom & ~(1 << j) if M[i][x] else dom) for x, dom in rest.items() if x != i}):
                        return True
                return False

            return fit({x: h[x] & (hc | c) for x in us})

        score = sorted([(y[j] - d * sum(M[j][i] for i in row), j) for j in range(16, 48)], reverse=True)
        result = {}

        def visit(start, c, val, w):
            if val >= cap - slack and valid(c):
                assert cap >= val
                result[c] = cap - val
            for i in range(start, 32):
                cum = val
                for z in range(i, 32):
                    g = score[z][0] - (w + z - i) * d
                    if g <= 0:
                        break
                    cum += g
                if cum < cap - slack:
                    break
                visit(i + 1, c | (1 << score[i][1]), val + score[i][0] - w * d, w + 1)

        visit(0, 0, base, 0)
        return result

    out = []
    total = 0
    peak = 0
    for row in lists:
        options = [col(tuple(v)) for v in row]
        peak = max(peak, max(map(len, options)))
        full = (1 << 48) - (1 << 16)

        def rec(rem, rest, bal, choice):
            nonlocal total
            if not rem:
                if rest:
                    return
                total += 1
                if total > 10000:
                    raise OverflowError
                out.append([sorted(row[i] + list(bits(choice[i]))) for i in range(k)])
                return
            j = min(rem, key=lambda i: len(options[i]))
            for m, v in options[j].items():
                if m & rest == m and v <= bal:
                    rec(rem - {j}, rest ^ m, bal - v, {**choice, j: m})

        rec(set(range(k)), full, slack, {})
    return out


# Enlarge each fixed core by the domains of unpaid zero-edge classes.
def getblocks(b, p):
    groups = {x: [] for x in p}
    for i, v in enumerate(ID):
        if len(D[b][v]) == 1:
            groups[next(iter(D[b][v]))].append(i)
        else:
            groups[ID[twins[frozenset(G[v])][0]]].append(i)
    j = np.full(767, -1, int)
    for x, w in enumerate(p):
        j[groups[w]] = x
    assert min(j) >= 0 and all(len(set(j[t])) == 1 for t in members)
    return j[reps]


def expand(case, rows):
    k, b, path, p, M, h, s, y, d, tri, cap, slack = case
    n = len(p)
    ix = getblocks(b, p)
    mm = np.array(M)
    for book in rows:
        masks = [0] * n
        for j, v in enumerate(book):
            for i in v:
                masks[i] = 1 << j
        free = [i for i in range(n) if not masks[i]]
        # zero-price blocks have no positive-cost edges in their parent
        assert all(not y[i] for i in free) and sum(mm[np.ix_(r, r)].sum() for r in book) == 2 * target[k]
        for i in free:
            masks[i] = sum(
                1 << j
                for j, v in enumerate(book)
                if all(not M[i][x] for x in v) and any(x < 48 and h[i] >> x & 1 for x in v)
            )
        while True:
            changed = False
            for i in free:
                if masks[i].bit_count() == 1:
                    for j in free:
                        if M[i][j] and masks[j] & masks[i]:
                            masks[j] ^= masks[i]
                            changed = True
            if not changed:
                break
        if min(masks) == 0:
            continue
        flex = [i for i in free if masks[i].bit_count() > 1]
        edges = [(i, j) for i, j in combinations(flex, 2) if M[i][j] and masks[i] & masks[j]]
        yield [masks[i] for i in ix], edges


# At K=11..14 use a relaxation. The shortest exchange cycles certify
# the minimum and include every tied seat. Vertex 32 denotes a vacant seat.
def seats(M, book, goal, check_only=False):
    core = np.asarray([M[r, 16:48].sum(axis=0) for r in book])
    slot = (core[:, None, :] + np.arange(32)[None, :, None]).reshape(-1, 32)
    baseline = sum(int(M[np.ix_(r, r)].sum()) // 2 for r in book)
    I, J = linear_sum_assignment(slot)
    tot = baseline + slot[I, J].sum()
    alloc = np.full(len(slot), 32)
    alloc[I] = J
    score = np.column_stack([slot, np.zeros(len(slot), dtype=int)])
    delta = score - score[np.arange(len(slot)), alloc, None]
    dist = np.full((33, 33), 10**7)
    np.minimum.at(dist, alloc, delta)
    for v in range(33):
        dist = np.minimum(dist, dist[:, v, None] + dist[v, None, :])
    assert min(dist.diagonal()) == 0
    reduced = delta + dist[:, alloc].T
    assert reduced.min() == 0
    if tot > goal:
        return None
    if check_only:
        return True
    assert tot == goal
    return (reduced[:, :32] == 0).reshape(len(book), 32, 32).any(axis=1)


def project(case, lists):
    k, b, path, p, M, h, s, y, d, tri, cap, slack = case
    ix = getblocks(b, p)
    n = len(p)
    for book in lists:
        options = seats(np.array(M), book, target[k])
        if options is None:
            continue
        masks = [0] * n
        for j, v in enumerate(book):
            for i in v:
                masks[i] = 1 << j
            for a in np.where(options[j])[0]:
                masks[16 + a] |= 1 << j
        free = [i for i in range(48, n) if not masks[i]]
        assert all(not y[i] for i in free)
        for i in free:
            masks[i] = sum(
                1 << j
                for j, v in enumerate(book)
                if all(not M[i][x] for x in v)
                and any(masks[x] >> j & 1 and h[i] >> x & 1 for x in range(48))
            )
        changed = True
        while changed:
            changed = False
            for i in range(16, n):
                if masks[i].bit_count() != 1:
                    continue
                scan = range(16, n) if i in free else free
                for j in scan:
                    if masks[j] & masks[i] and M[i][j]:
                        masks[j] ^= masks[i]
                        changed = True
        if min(masks) == 0:
            continue
        yield tuple(masks[i] for i in ix)


def families(root, workers=6):
    global BASE, PROGRAM, ROOT, ISO, cert, G, A, ID, D, models, target, twins, members, reps, size
    if not __debug__ or workers < 1:
        raise ValueError("Use positive workers and assertions")
    ROOT = Path(root).resolve()
    ISO = ROOT / "followup/isolation"
    sys.path.insert(0, str(ISO))
    import verify_exact5_11 as cert
    from independent import load, branch_domains, rows

    G, A = load(ROOT)
    ID = list(G)
    D = branch_domains(G, A)
    models = {b: cert.contract(G, A, v) for b, v in D.items()}
    target = {int(r["k"]): int(r["upper"]) for r in rows(ISO / "results48.csv")}
    twins = defaultdict(list)
    for j, v in enumerate(ID):
        twins[frozenset(G[v])].append(j)
    members = list(twins.values())
    reps = [x[0] for x in members]
    size = [len(t) for t in members]
    assert len(size) == 172 and sum(size) == 767
    jobs = list(cases())
    assert len(jobs) == len(set(j[0] for j in jobs)) == 48
    result = {k: [] for k in range(5, 15)}
    with tempfile.TemporaryDirectory(prefix="projection_") as tmp:
        BASE = Path(tmp)
        compiler = next(
            (
                shutil.which(c)
                for c in [os.environ.get("CXX"), "g++", "clang++", "cl"]
                if c and shutil.which(c)
            ),
            None,
        )
        if not compiler:
            raise ValueError("C++17 compiler required")
        PROGRAM = BASE / ("columns.exe" if os.name == "nt" else "columns")
        src = HERE / "columns.cpp"
        flags = (
            [compiler, "/nologo", "/O2", "/std:c++17", "/EHsc", "/utf-8", str(src), "/Fe:" + str(PROGRAM)]
            if Path(compiler).stem.lower() == "cl"
            else [compiler, "-O3", "-std=c++17", str(src), "-o", str(PROGRAM)]
        )
        subprocess.run(flags, cwd=tmp, check=True, stdout=subprocess.PIPE)
        with cf.ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(run, jobs))
        for name, case in jobs:
            groups = cover((name, case))
            k = case[0]
            if k <= 10:
                result[k].extend(tuple(ms) for ms, _ in expand(case, possibilities(case, groups)))
            else:
                result[k].extend(project(case, groups))
            print("leaf", name, "covers", len(groups), "cumulative candidates", len(result[k]), flush=True)
    assert [len(result[k]) for k in range(5, 15)] == [1, 2, 2, 840, 24, 2380, 6, 3, 24, 64]
    print(
        "PASS K=5..14 necessary parent domains. The number of candidates is not a count of actual layouts."
    )
    return result, size, reps


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=HERE.parents[1])
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    families(args.root, args.workers)
