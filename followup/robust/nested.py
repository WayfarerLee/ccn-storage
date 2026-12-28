"""Exact compartment counts for fixed route parents. Each K is a separate problem.

Signed values are global compartment labels. Negative values mark the members
of one local clique per parent. If odd_cycle lists an odd cycle joined to
that clique, the cycle requires three additional colours in that parent.
Compartments cannot cross parent boundaries.
No path optimality or minimum relocation claim follows from these certificates.
"""
import argparse
import csv
import io
from functools import lru_cache

import numpy as np
from model import Model, envelopes, HERE, ROOT

K_VALUES = tuple(range(49, 0, -1))
FIELDS = [
    "scope",
    "k",
    "original_compartments",
    "original_I",
    "original_C",
    "lower",
    "upper",
    "extra_over_free",
    "odd_cycle",
]
COLUMNS = ["scope", "id"] + ["K" + str(k) for k in K_VALUES]


def need(ok, message):
    if not ok:
        raise ValueError(message)


@lru_cache(None)
def small(n, key):
    # Fast deterministic search first. This function runs only with --search.
    graph = np.unpackbits(np.frombuffer(key, dtype=np.uint8), count=n * n).reshape(n, n).astype(bool)
    adj = [set(map(int, np.flatnonzero(row))) for row in graph]

    def greedy(first):
        color = [0] * n
        left = set(range(n))
        forbidden = [set() for i in left]
        for j in range(n):
            v = (
                first[j]
                if j < len(first)
                else max(left, key=lambda x: (len(forbidden[x]), len(adj[x] & left), -x))
            )
            c = 1
            while c in forbidden[v]:
                c += 1
            color[v] = c
            left.remove(v)
            for x in adj[v] & left:
                forbidden[x].add(c)
        return color

    color = greedy([])
    best = []
    for seed in [None, *range(n)]:
        clique = [] if seed is None else [seed]
        left = set(range(n)) if seed is None else set(adj[seed])
        while left and len(left) + len(clique) > len(best):
            v = max(left, key=lambda x: (len(adj[x] & left), -x))
            clique.append(v)
            left.intersection_update(adj[v])
        if len(clique) > len(best):
            best = clique
            if len(best) == max(color):
                return best, color
    color = greedy(best)
    if len(best) == max(color):
        return best, color
    # Fall back to a seeded search. Neither module is needed for checking.
    import contextlib, random
    from witness import solve

    with contextlib.redirect_stdout(io.StringIO()):
        clique, color = solve(graph, random.Random(258), "fixed parent")
    return sorted(clique), color


def search(e):
    if not e.any():
        return [0], np.ones(len(e), int), []
    _, reps, inv = np.unique(np.packbits(e, axis=1), axis=0, return_index=True, return_inverse=True)
    sub = e[np.ix_(reps, reps)]
    clique, color = small(len(reps), np.packbits(sub).tobytes())
    ring = []
    if len(clique) < max(color):
        import networkx as nx

        net = nx.from_numpy_array(sub)
        target = max(color) - 3
        for candidate in nx.enumerate_all_cliques(net):
            if len(candidate) > target:
                break
            if len(candidate) < target:
                continue
            common = set.intersection(*(set(net[v]) for v in candidate))
            ring = next((z for z in nx.cycle_basis(net.subgraph(common)) if len(z) % 2), [])
            if ring:
                clique = candidate
                break
        need(ring, "no odd cycle joined to the required clique")
    return reps[clique], np.array(color)[inv.reshape(-1)], reps[ring]


def inputs(m):
    with (ROOT / "followup/route/route.csv").open(encoding="utf-8-sig", newline="") as f:
        data = list(csv.DictReader(f))
    byid = {r["id"]: r for r in data}
    need(len(data) == len(m.ids) and set(byid) == set(m.ids), "route ids")
    route = {}
    for k in K_VALUES:
        pars, old = (np.array([int(byid[i][p + str(k)]) for i in m.ids]) for p in ("group", "color"))
        need(len(set(pars)) == k and len(set(old)) == max(48, k), "route cardinality")
        need(len(set(zip(pars, old))) == len(set(old)), "route crossing")
        route[k] = (old, [np.flatnonzero(pars == j) for j in sorted(set(pars))])
    return route


def content(head, rows):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(head)
    writer.writerows(rows)
    return buf.getvalue()


def evaluate(generate=False):
    m = Model()
    route = inputs(m)
    proof_path = HERE / "nested_proof.csv"
    csv_path = HERE / "nested.csv"
    n = len(m.ids)
    if not generate:
        with csv_path.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f)
            need(reader.fieldnames == FIELDS, "summary header")
            rings = {(r["scope"], int(r["k"])): r["odd_cycle"] for r in reader}
        with proof_path.open(encoding="utf-8-sig", newline="") as f:
            rd = csv.reader(f)
            need(next(rd) == COLUMNS, "header")
            saved = list(rd)
    proof = []
    summary = []
    for scope, d in envelopes(m):
        edge = d == 2
        x, y = np.triu_indices(n, 1)
        severity = d[x, y]
        signs = np.zeros((n, len(K_VALUES)), dtype=int)
        if not generate:
            rows = saved[len(proof) : len(proof) + n]
            need([r[:2] for r in rows] == [[scope, i] for i in m.ids], "proof ids " + scope)
            signs[:, :] = np.array([r[2:] for r in rows], dtype=int)
        result = []
        for j, k in enumerate(K_VALUES):
            old, parents = route[k]
            internal = severity[old[x] == old[y]]
            lo = hi = 0
            ring = [] if generate else [m.index[t] for t in rings[scope, k].split(";") if t]
            charged = False
            z = signs[:, j]
            for group, idx in enumerate(parents):
                e = edge[np.ix_(idx, idx)]
                if generate:
                    chosen, labels, cycle = search(e)
                    if len(cycle):
                        need(not ring, "multiple cycle certificates in one stage")
                        ring = idx[cycle].tolist()
                    z[idx] = labels + hi
                    z[idx[chosen]] *= -1
                members = z[idx] < 0
                cells = np.abs(z[idx])
                size = int(members.sum())
                detail = f"{scope} K={k} parent #{group+1}"
                need(
                    size > 0 and int(e[np.ix_(members, members)].sum()) == size * (size - 1),
                    "clique " + detail,
                )
                need(not np.any(e & (cells[:, None] == cells[None, :])), "colors " + detail)
                upper = len(set(cells))
                if ring and ring[0] in idx:
                    need(not charged and len(ring) >= 3 and len(ring) % 2 == 1, "odd cycle " + detail)
                    need(
                        len(set(ring)) == len(ring) and set(ring).issubset(idx),
                        "cycle parent " + detail,
                    )
                    need(
                        all(edge[a, b] for a, b in zip(ring, ring[1:] + ring[:1])),
                        "cycle edges " + detail,
                    )
                    need(not set(ring).intersection(idx[members]), "disjoint cycle " + detail)
                    need(edge[np.ix_(ring, idx[members])].all(), "cycle join " + detail)
                    charged = True
                    size += 3
                need(size == upper, "gap " + detail)
                lo += size
                hi += upper
            need(bool(ring) == charged, "cycle coverage")
            need(set(abs(z)) == set(range(1, hi + 1)), f"non-disjoint or invalid labels {scope} K={k}")
            result.append(
                [
                    scope,
                    k,
                    len(set(old)),
                    int((internal == 2).sum()),
                    int((internal == 1).sum()),
                    lo,
                    hi,
                    ";".join(m.ids[v] for v in ring),
                ]
            )
        proof.extend([[scope, i, *map(int, row)] for i, row in zip(m.ids, signs)])
        free = result[-1][5]
        summary.extend([*row[:7], row[5] - free, row[-1]] for row in result)
        print(
            scope,
            "free",
            free,
            "peak",
            max(r[5] for r in result),
            "equal",
            sum(lo == free for _, k, _, _, _, lo, hi, _ in result),
            "original peak",
            max(r[3] for r in result),
            flush=True,
        )
    need(len(summary) == 294 and all(r[5] == r[6] for r in summary), "open bounds")
    report = content(FIELDS, summary)
    if generate:
        proof_path.write_text(content(COLUMNS, proof), encoding="utf8", newline="\n")
        csv_path.write_text(report, encoding="utf8", newline="\n")
    else:
        need(len(saved) == len(proof), "extra rows")
        need(csv_path.read_text(encoding="utf-8") == report, "summary")
    print("PASS", len(summary), "fixed-parent optima")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--search", action="store_true", help="regenerate both CSV files")
    evaluate(p.parse_args().search)
