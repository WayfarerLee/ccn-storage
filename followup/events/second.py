# Independent enumeration for affine certificates without any triple adjustments.
# Verify the numerical bound for one group and all priced-part possibilities.
def alternative_sets(A, anchor, w, d, limit, slack):
    Aa = (A * d).tolist()
    U = [i for i, x in enumerate(w) if x > 0 and i not in anchor]
    U.sort(key=lambda v: w[v], reverse=True)
    adj = {i: [Aa[i][a] for a in anchor] for i in U}
    target = limit - slack
    res = {}
    counter = 0

    def visit(group, chosen, price, pot, rest):
        nonlocal counter
        counter += 1
        best = price
        for j, p in enumerate(sorted(pot, reverse=True)):
            if p <= j * d:
                break
            best += p - j * d
        if best > limit:
            raise ValueError("price too high")
        if best >= target:
            res[frozenset(group)] = limit - best
        allowed = []
        for v, t in rest:
            if t < -slack:
                continue
            if all(q >= Aa[u][v] - slack for u, q in zip(group, chosen)):
                allowed.append((v, t))
        tail = sum(max(0, q) for _, q in allowed)
        for j, (v, nu) in enumerate(allowed):
            if best + tail < target:
                break
            tail -= max(0, nu)
            r = [(u, q - Aa[u][v]) for u, q in allowed[j + 1 :]]
            visit(
                group + [v],
                [q - Aa[u][v] for u, q in zip(group, chosen)] + [nu],
                price + nu,
                [q - y for q, y in zip(pot, adj[v])],
                r,
            )

    visit([], [], 0, [w[x] for x in anchor], [(i, w[i]) for i in U])
    return counter, res


def distinct_covers(sets, k, slack):
    union = set().union(*sets.keys())
    ind = {j: [] for j in union}
    for members, deficit in sets.items():
        for v in members:
            ind[v].append((members, deficit))

    def visit(unused, rows, balance):
        if not unused:
            blank = k - len(rows)
            if blank == 0 or (frozenset() in sets and blank * sets[frozenset()] <= balance):
                yield tuple(sorted(rows + [()] * blank))
            return
        if len(rows) == k:
            return
        # MRV. The selected class may be covered exactly once.
        options = None
        for v in unused:
            cur = []
            for members, q in ind[v]:
                if q <= balance and members <= unused:
                    cur.append((members, q))
                    if options is not None and len(cur) >= len(options):
                        break
            if not cur:
                return
            if options is None or len(cur) < len(options):
                options = cur
        for members, q in options:
            yield from visit(unused - members, rows + [tuple(sorted(members))], balance - q)

    return set(visit(union, [], slack))
