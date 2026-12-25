"""Prove the four open RG transitions on the d13a043 baseline.

Usage: python -B prove.py /path/to/ccn-storage [--slow]
The input checkout stays read-only. No path inside results/ is required.
"""
import argparse
import csv
import hashlib
import itertools
import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment


def need(condition, message):
    if not condition:
        raise ValueError(message)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("snapshot", type=Path)
parser.add_argument(
    "--slow", action="store_true", help="skip dual-domain pruning and test every pivot assignment"
)
args = parser.parse_args()
repo = args.snapshot.resolve()
here = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
for line in (here / "input_sha256.txt").read_text(encoding="utf8").splitlines():
    digest, name = line.split("  ", 1)
    need(
        hashlib.sha256((repo / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest,
        "input changed " + name,
    )
sys.path.insert(0, str(repo))
from ccn.bounds import Reduced, certificate
from ccn.data import IDS, GROUPS, PAIR_LEVEL, minimum
from ccn.rg48_covers import covers
from ccn.graph import inside

D = 1000
tags = {
    18: [(11, 38)],
    17: [(11, 38)],
    11: [(1, 44), (30, 44), (40, 44)],
    10: [(1, 44), (30, 44), (40, 44)],
}
g, b = Reduced("reduced"), Reduced("base")
n = len(g.classes)
A = g.A
need(n == 172 and np.array_equal(b.link, g.link), "class links")
need(all(set(x) & set(y) for x, y in zip(g.classes, b.classes, strict=True)), "no joint representative")
need(not (g.edges & ~b.edges).any(), "not a subgraph")
need(int(b.edges.sum()) == 2 * 100662 and int(g.edges.sum()) == 2 * 100589, "edge count")
# For each index there is a representative common to base and reduced.
# These witnesses, not equality of class sizes, preserve the vector of colors.
representatives = [min(set(x) & set(y)) for x, y in zip(b.classes, g.classes, strict=True)]
for graph in (g, b):
    need(sorted(itertools.chain.from_iterable(graph.classes)) == list(range(len(IDS))), "class partition")
    need(
        all(
            (graph.edges[row] == graph.edges[r]).all()
            for row, r in zip(graph.classes, representatives, strict=True)
        ),
        "false twins",
    )
    need(not np.diag(graph.link).any(), "within-class cost")
# Proof for arbitrary, possibly split optimal colorings:
# Independently select one member per base class and give the whole class its color.
# E[cost] and E[tag] are unchanged. No projected cost is below I*, so every
# projection has cost I*. Dropping edges to H cannot lower it below the same
# certified price bound. Apply the projection argument a second time in H,
# choosing the common representatives. This yields exactly the same class
# color vector for H despite four unequal class sizes. We retain BASE tag
# coefficients on that vector throughout. Thus universal bounds for all H
# optimal class vectors hold for the expectation over base projections too.
anc = sorted(map(int, np.flatnonzero(g.anchor)))
need(
    len(anc) == 41
    and np.array_equal(A[np.ix_(anc, anc)], np.ones((41, 41), dtype=np.int64) - np.eye(41, dtype=np.int64)),
    "anchor clique",
)
coeff = json.loads((repo / "certificates/bounds.json").read_text(encoding="utf8"))
with (here / "witnesses.csv").open(encoding="utf-8-sig", newline="") as f:
    witness = list(csv.DictReader(f))
need([r["id"] for r in witness] == list(IDS), "witness ordering")


def tag_matrix(a, beta):
    need(PAIR_LEVEL[a, beta] == 2, "incompatible group pair")
    left = np.array([a in s for s in GROUPS])
    right = np.array([beta in s for s in GROUPS])
    for part in b.classes:
        need(
            len({bool(left[v]) for v in part}) == 1 and len({bool(right[v]) for v in part}) == 1,
            "split tag requires a finer projection",
        )
    hit = (left[:, None] & right[None, :]) | (right[:, None] & left[None, :])
    np.fill_diagonal(hit, False)
    need(not (hit & ~b.edges).any(), "tag outside base")
    v = np.array([j for row in b.classes for j in row])
    start = np.cumsum([0] + list(map(len, b.classes[:-1])))
    tag = np.add.reduceat(np.add.reduceat(hit[np.ix_(v, v)].astype(np.int64), start, axis=0), start, axis=1)
    need(not (tag[~g.link]).any() and int(tag.sum()) < 2 * D, "tag support and scale")
    return hit, tag


def assignment(C, step):
    """Rows are anchors. Each next occupant of a group pays step more.

    The oracle merely proposes a solution. Integer marginal prices h certify
    global minimality by supporting lines to step*n*(n-1)/2 at each occupancy.
    """
    m, k = C.shape
    need(
        np.issubdtype(C.dtype, np.integer)
        and 0 < m <= 41
        and k <= 18
        and np.abs(C).max() < 200_000_000
        and step <= D,
        "arithmetic bounds",
    )
    seat = np.repeat(C, m, axis=1) + step * np.tile(np.arange(m, dtype=np.int64), k)
    i, j = linear_sum_assignment(seat)
    need(np.array_equal(i, np.arange(m)) and len(set(j)) == m, "assignment")
    used = j // m
    s = np.bincount(used, minlength=k).astype(np.int64)
    cv = C[i, used]
    value = int(cv.sum() + step * (s * (s - 1) // 2).sum())
    need(value == int(seat[i, j].sum()), "seat mismatch")
    h = np.maximum(0, (s - 1) * step)
    for t in range(k + 1):
        z = np.maximum(h, ((cv + h[used])[:, None] - C).max(axis=0))
        if np.array_equal(h, z):
            break
        h = z
    reduced = C + h[None, :] - (cv + h[used])[:, None]
    need((reduced >= 0).all() and (h <= (s * step)).all() and (h >= (s - 1) * step).all(), "dual prices")
    dual = int((C + h[None, :]).min(axis=1).sum() + (step * s * (s - 1) // 2 - h * s).sum())
    need(dual == value, "dual gap")
    return value, reduced


def contributions(mat, groups):
    C = np.zeros((len(groups), n), dtype=np.int64)
    for j, row in enumerate(groups):
        if row:
            C[j] = mat[list(row)].sum(axis=0)
    val = sum(int(C[j, list(row)].sum()) for j, row in enumerate(groups))
    need(val % 2 == 0, "undirected edges")
    return val // 2, C


def cover_scores(k, cost):
    (c,) = [x for x in coeff if x["graph"] == "reduced" and k in x["groups"]]
    need(not c["triples"] and min(c["prices"].values()) >= 0 and c["scale"] > 0, "price hypothesis")
    pos = sorted(set(g.position[t] for t, p in c["prices"].items() if p > 0) - set(anc))
    slack = c["scale"] * cost + k * c["limit"] - sum(c["prices"].values())
    need(0 <= slack < c["scale"], "slack")
    lower, nodes, groups = certificate(c, {"reduced": g}, program=None, near=slack)
    need(lower[k] == cost and min(groups.values()) >= 0, "global cost")
    complete = list(covers(pos, groups, k, slack))
    if args.slow:
        from second import alternative_sets, distinct_covers

        w = [0] * len(A)
        for idnum, v in c["prices"].items():
            w[g.position[idnum]] = v
        nodes2, sets2 = alternative_sets(A, anc, w, c["scale"], c["limit"], slack)
        need(sets2 == groups and set().union(*sets2.keys()) == set(pos), "alternate price enumeration")
        families = distinct_covers(sets2, k, slack)
        need(
            families == {tuple(sorted(row)) for row in complete} and len(families) == len(complete),
            "alternate cover enumeration",
        )
        print("  independent price nodes", nodes2, "identical sets and covers")
    # Dropping a zero-price vertex that has a monochromatic edge increases
    # a group's price-minus-cost by at least scale. Every group is within
    # slack < scale of its certified limit. Thus no omitted class can
    # contribute a cost or a tag. This is used only in the priced graph.
    survivors = []
    for ix, rows in enumerate(complete):
        need(sorted(itertools.chain.from_iterable(rows)) == pos and len(rows) == k, "cover")
        fixed, C = contributions(A, rows)
        val, red = assignment(C[:, anc].T, 1)
        need(fixed + val >= cost, "price contradiction")
        if fixed + val == cost:
            survivors.append((ix, rows, red == 0))
    print(
        f"K={k}  I*={cost}  slack={slack}/{c['scale']}  nodes={nodes}  sets={len(groups)}  covers={len(complete)}  live={len(survivors)}"
    )
    return survivors


def score(k, a, beta, cost, keep):
    sign = 1 if k in [11, 18] else -1
    hit, T = tag_matrix(a, beta)
    early = [i for i in anc if a in GROUPS[b.classes[i][0]]]
    other = [i for i in anc if i not in early]
    need(not T[np.ix_(other, other)].any(), "nonlinear tag remains")
    matrix = D * A + sign * T
    bounds = []
    tested = 0
    for ix, rows, possible in keep:
        choices = [range(k) if args.slow else np.flatnonzero(possible[anc.index(i)]) for i in early]
        local = []
        for picked in itertools.product(*choices):
            tested += 1
            groups = [list(row) for row in rows]
            for i, j in zip(early, picked, strict=True):
                groups[j].append(i)
            fixed, C = contributions(matrix, groups)
            val, _ = assignment(C[:, other].T, D)
            local.append(fixed + val - D * cost)
        need(bool(local), "empty domain")
        bounds.append(min(local))
    bound = sign * min(bounds)
    key = "K18" if k == 18 else f"K{k}_{a}"
    colors = np.array([int(r[key]) for r in witness])
    need(set(colors) == set(range(1, k + 1)) and inside(b.edges, colors) == cost, "witness cost")
    # Sanity checks on actual witnesses. The general argument above also
    # covers optimal labelings not explicitly listed in the CSV.
    need(inside(g.edges, colors) == cost and inside(b.edges & ~g.edges, colors) == 0, "dropped edges")
    common = colors[representatives]
    for graph in (g, b):
        label = colors.copy()
        for h, part in enumerate(graph.classes):
            label[part] = common[h]
        need(inside(graph.edges, label) == cost, "common representative cost")
    actual = inside(hit, colors)
    need(bound == actual, f"non-tight bound {bound} vs {actual}")
    print(
        f"  RG={a},{beta}  pivots={len(early)}  assignments={tested}  {'min' if sign>0 else 'max'}={bound}  witness={key}  attained={actual}"
    )
    return bound


values = {}
for k, pairs in tags.items():
    z = minimum(k)
    need(len(set(z)) == k, "baseline")
    c = inside(b.edges, z)
    keep = cover_scores(k, c)
    for a, beta in pairs:
        values[k, a, beta] = score(k, a, beta, c, keep)
with (here / "events.csv").open(encoding="utf-8-sig", newline="") as f:
    ledger = {(int(r["k"]), int(r["a"]), int(r["b"])): r for r in csv.DictReader(f)}
need(len(ledger) == 4, "event identifiers")
for k in (18, 11):
    for a, beta in tags[k]:
        low, high = values[k, a, beta], values[k - 1, a, beta]
        rec = ledger[k, a, beta]
        need(
            (low, high) == (int(rec["before_min"]), int(rec["after_max"]))
            and rec["status"] == ("F" if low > high else "W"),
            "event result",
        )
        print(f"K{k}-{a}-{beta}  {low} vs {high}  {'F' if low>high else 'W'}")
print("PASS exact local analysis; prior F/W cases not re-proved in this script")
