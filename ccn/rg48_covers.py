"""Re-prove the M/A labels used by Table 4.8 at K=5..14.

Project onto whole classes (see rg48_bounds). Every optimum on the base graph
is optimal on its cheaper subgraph because the price bound equals the same I.
Each pair of corresponding base/reduced classes shares a representative and
their class adjacency matrices coincide. Apply the two projections in order,
using these joint representatives for the second one. Thus any base relation
counterexample would survive in a pure optimum on the cheaper graph.

Each optimal group is at most 'gap' below the verified price limit. Dropping
an unpriced non-anchor incident to any internal edge would improve the group
by at least 'scale', contradicting gap < scale. Such vertices may only join
conflict-free groups. Enumerate covers of the remaining priced classes,
relax anchor assignment, then split unresolved domains exhaustively.
"""
import bisect
import numpy as np
from scipy.optimize import linear_sum_assignment

from .data import read_json, CERTIFICATES
from .bounds import Reduced, certificate
from .tables import cost


def projection(g, c, k, target):
    prices = {g.position[h]: w for h, w in c["prices"].items() if w > 0}
    anchor = set(map(int, np.flatnonzero(g.anchor))) - {
        g.position[x] for w, *tri in c["triples"] for x in tri
    }
    pos = set(prices) - anchor
    gap = c["scale"] * target + k * c["limit"] - sum(prices.values()) + sum(t[0] for t in c["triples"])
    return sorted(pos), sorted(anchor), gap


def covers(pos, sets, k, gap):
    empty = sets.get(frozenset())
    seq = sorted((v, tuple(sorted(row))) for row, v in sets.items() if row and v <= gap)
    gaps = [s[0] for s in seq]
    size = (len(seq) + 7) // 8
    membership = {j: bytearray(size) for j in pos}
    for i, (_, row) in enumerate(seq):
        for j in row:
            membership[j][i // 8] |= 1 << (i % 8)
    bits = {j: int.from_bytes(b, "little") for j, b in membership.items()}
    disjoint = {}

    def visit(unused, allowed, slack, rows):
        if not unused:
            blanks = k - len(rows)
            if not blanks or (empty is not None and blanks * empty <= slack):
                yield rows + [()] * blanks
            return
        if not allowed or len(rows) == k:
            return
        pick, n = 0, 1 + len(seq)
        for j in unused:
            opts = bits[j] & allowed
            m = opts.bit_count()
            if not m:
                return
            if m < n:
                pick, n = opts, m
        while pick:
            low = pick & -pick
            pick ^= low
            i = low.bit_length() - 1
            v, row = seq[i]
            if i not in disjoint:
                mask = 0
                for j in row:
                    mask |= bits[j]
                disjoint[i] = mask
            a = allowed & ~disjoint[i]
            if v:
                a &= (1 << bisect.bisect_right(gaps, slack - v)) - 1
            yield from visit(unused.difference(row), a, slack - v, rows + [row])

    yield from visit(set(pos), (1 << len(seq)) - 1, gap, [])


def seats(C, allowed, available):
    """Return a superset of anchor placements in assignments within the budget.

    Each anchor occupies one seat. Verify the proposed minimum by integer
    residual paths. Reassigning an anchor to h requires paying its cost
    difference and closing a cycle from h back to the original group. A hub
    allows a group to gain its next seat or return the last seat. The shortest
    return path can only underestimate the true cost of a constrained change.
    """
    m, k = C.shape
    # costs C per anchor plus jth seat adds j other anchored vertices
    safe = 1000000
    matrix = np.where(allowed, C, safe)
    i, j = linear_sum_assignment(np.repeat(matrix, m, axis=1) + np.tile(np.arange(m), k))
    used = j // m
    if not allowed.any(1).all():
        return
    if (
        len(i) != m
        or len(set(j)) != m
        or not np.array_equal(i, np.arange(m))
        or not allowed[i, used].all()
    ):
        raise ValueError("invalid assignment")
    count = np.bincount(used, minlength=k)
    v = C[i, used]
    gap = available - int(v.sum() + sum(a * (a - 1) // 2 for a in count))
    d = np.full((k + 1, k + 1), 10**8, dtype=np.int64)
    np.fill_diagonal(d, 0)
    diff = matrix - v[:, None]
    for a, row in zip(used, diff):
        d[a, :k] = np.minimum(d[a, :k], row)
    d[:k, k] = count
    d[k, :k] = np.where(count, 1 - count, 10**8)
    for h in range(k + 1):
        np.minimum(d, d[:, h, None] + d[h, None, :], out=d)
    if d.diagonal().min() < 0:
        raise ValueError("invalid matching")
    if gap < 0:
        return
    return allowed & (diff + d[:k, used].T <= gap)


def certify_domains(A, pos, anchors, groups, target, I, J, M, X):
    k = len(groups)
    n = len(A)
    C = np.array([A[list(s)].sum(0) if s else np.zeros(n, dtype=int) for s in groups])
    budget = target - sum(int(C[h, list(s)].sum()) for h, s in enumerate(groups)) // 2
    if budget < 0:
        return 0
    mat = C[:, anchors].T
    zero = sorted(set(range(n)) - set(pos) - set(anchors))
    D = np.zeros((n, k), dtype=bool)
    for h, s in enumerate(groups):
        D[list(s), h] = True
    D[anchors, :] = True
    D[zero, :] = C[:, zero].T == 0
    z = np.zeros(n, bool)
    z[zero] = True
    cannot = (A > 0) & (z[:, None] | z[None, :])
    ea = ~(z[I] | z[J])

    def visit(D):
        while True:
            old = int(D.sum())
            fixed = D.sum(1) == 1
            for h in range(k):
                f = np.flatnonzero(D[:, h] & fixed)
                if len(f):
                    D[:, h] &= ~cannot[f].any(0)
            if not D.any(1).all():
                return 0
            fit = seats(mat, D[anchors, :], budget)
            if fit is None:
                return 0
            D[anchors, :] = fit
            if int(D.sum()) == old:
                break
        size = D.sum(1)
        share = ea & (D[I] & D[J]).any(1)
        forced = share & (size[I] == 1) & (size[J] == 1)
        invalid = (X & share) | (M & ~forced)
        if not invalid.any():
            return 1
        # Split on a zero-price class that restricts many pivot placements.
        choices = []
        for v in zero:
            if size[v] > 1:
                effort = int((fit[:, D[v]] & cannot[v, anchors, None]).sum())
                if effort:
                    choices.append((float(effort) / (size[v] ** 2), v))
        if choices:
            v = max(choices)[1]
        else:
            bad = set(I[invalid]) | set(J[invalid])
            moving = [v for v in anchors if size[v] > 1 and v in bad]
            if not moving:
                raise ValueError(
                    ("unresolved", k, [(int(I[t]), int(J[t])) for t in np.flatnonzero(invalid)[:4]])
                )
            v = moving[0]
        hits = 0
        for col in np.flatnonzero(D[v]):
            nextD = D.copy()
            nextD[v, :] = False
            nextD[v, col] = True
            hits += visit(nextD)
        return hits

    return visit(D)


def verify_prices(program):
    g, b = Reduced("reduced"), Reduced("base")
    if (
        np.any(g.edges & ~b.edges)
        or not np.array_equal(g.link, b.link)
        or any(not set(s).intersection(t) for s, t in zip(g.classes, b.classes, strict=True))
    ):
        raise ValueError("projection mismatch")
    I, J = np.nonzero(np.triu(g.A))
    pairs = read_json(CERTIFICATES / "rg48_bounds.json")["pairs"]
    counts = {}
    for c in read_json(CERTIFICATES / "bounds.json"):
        k = min(c["groups"])
        if c["graph"] != "reduced" or k not in range(5, 15):
            continue
        target = cost(k)
        pos, anchor, gap = projection(g, c, k, target)
        if (
            not 0 <= gap < c["scale"]
            or min(c["prices"].values()) < 0
            or any(t[0] < 0 for t in c["triples"])
        ):
            raise ValueError(("slack", k))
        lower, _, sets = certificate(c, {"reduced": g}, str(program), gap)
        if lower[k] != target or min(sets.values()) < 0:
            raise ValueError(("price", k))
        status = np.array(list(pairs[str(k)]))
        n = live = 0
        for r in covers(pos, sets, k, gap):
            n += 1
            live += certify_domains(g.A, pos, anchor, r, target, I, J, status == "M", status == "A")
        if not live:
            raise ValueError(("no surviving cover", k))
        counts[k] = n
    if set(counts) != set(range(5, 15)):
        raise ValueError("missing price proofs")
    return counts
