"""Independent robust separation audit using only the Python standard library.

Run from the public repository root:
    python -I -S -B -X utf8 followup/robust/independent.py .

No stored graph, clique, colouring or robust counts are read. For the Cards
stress test, only the 'changes' mappings of minimum_groups.json are used.
Grades use row-major unordered ID pairs, one byte per pair (0, 1, 2).
"""
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
from collections import Counter
from functools import lru_cache

BACKGROUNDS = ("M0", "AB", "A", "B", "S1", "S2", "S3", "Wide")
F1 = ((5,), (5, 76), (5, 100), (5, 76, 100))
F2 = ((33,), (33, 61), (33, 100), (33, 61, 100))
SCOPES = {"Duo": ("M0",), "Consensus": ("M0", "AB"), "Review": BACKGROUNDS}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def readfile(f):
    with f.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def nums(text):
    return tuple(sorted(set(map(int, text.split(";"))))) if text else ()


def inputs(root):
    p = root / "followup" / "reclassification"
    mm = readfile(root / "data" / "materials.csv")
    ids = sorted(x["id"] for x in mm)
    require(len(set(ids)) == len(ids) == 767, "materials")
    m0 = {x["id"]: nums(x["groups"]) for x in mm}
    pair = {
        tuple(sorted((int(r["group_a"]), int(r["group_b"])))): (
            "Compatible",
            "Caution",
            "Incompatible",
        ).index(r["compatibility"])
        for r in readfile(root / "data" / "group_pairs.csv")
    }
    require(len(pair) == 2346, "group table")
    st = {r["code"]: r for r in readfile(p / "structures.csv")}
    cr = readfile(p / "cards.csv")
    rates = readfile(p / "ratings.csv")
    require(
        {x["id"] for x in rates} == {x["id"] for x in mm if x["evidence"] == "definition"}
        and len(rates) == 208,
        "ratings",
    )
    models = {b: m0.copy() for b in BACKGROUNDS}
    for r in rates:
        i, code = r["id"], r["a_code"]
        s = st[code]
        a, b, c = nums(r["a_groups"]), nums(r["b_groups"]), nums(s["proposal"])
        agree = a and a == b and r["a_status"] == r["b_status"] == "제안"
        accepted = c and s["status"] == "제안"
        if a:
            models["A"][i] = a
        if b:
            models["B"][i] = b
        if agree:
            models["AB"][i] = a
        if accepted:
            models["S2"][i] = c
        if (
            agree
            and accepted
            and a == c
            and all(nums(v["groups"]) == c for v in cr if v["code"] == code)
        ):
            models["S1"][i] = c
        if c:
            models["S3"][i] = c
            features = s["features"].split(";")
            more = {key for key, token in [(16, "benzene"), (28, "C=C")] if token in features}
            models["Wide"][i] = tuple(sorted(set(c) | more))
    return ids, models, pair


def make_scenarios(ids, models, rules):
    @lru_cache(None)
    def grade(gs, hs):
        return max(rules[tuple(sorted((g, h)))] for g in gs for h in hs)

    targets = {ids.index("T0599"), ids.index("T0749")}
    changes = [
        (n, i, j)
        for n, (i, j) in enumerate(itertools.combinations(range(len(ids)), 2))
        if i in targets or j in targets
    ]
    grids = {}
    for b in BACKGROUNDS:
        base = models[b]
        if b in ("S1", "S2"):
            require(base == models["M0"], "S1/S2 consistency")
        raw = bytearray(grade(base[x], base[y]) for x, y in itertools.combinations(ids, 2))
        for i, g in enumerate(F1):
            for j, h in enumerate(F2):
                revised = dict(base, T0599=g, T0749=h)
                labels = tuple(revised[x] for x in ids)
                grades = bytearray(raw)
                for q, k, other in changes:
                    grades[q] = grade(labels[k], labels[other])
                grids[b, i, j] = (labels, bytes(grades))
    return grids


def aggregate(grids, bgs):
    unique = {grades for (b, i, j), (labels, grades) in grids.items() if b in bgs}
    # Every form is a subset of the last form, so also verify the monotonicity shortcut.
    result = bytes(map(max, zip(*unique)))
    last = {grids[b, 3, 3][1] for b in bgs}
    require(result == bytes(map(max, zip(*last))), "max cover")
    return result


def graph(n, grades):
    adj = [0] * n
    for grade, (i, j) in zip(grades, itertools.combinations(range(n), 2), strict=True):
        if grade == 2:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj


def vertices(mask):
    while mask:
        t = mask & -mask
        yield t.bit_length() - 1
        mask -= t


def greedy_clique(adj, target):
    full = (1 << len(adj)) - 1
    best = []
    for start in [None] + list(range(len(adj))):
        clique = [] if start is None else [start]
        available = full if start is None else adj[start]
        while len(clique) + available.bit_count() > len(best) and available:
            j = max(vertices(available), key=lambda v: (adj[v] & available).bit_count())
            clique.append(j)
            available &= adj[j]
        if len(clique) > len(best):
            best = clique
        if len(best) == target:
            return best
    return best


def greedy_color(adj, clique):
    n = len(adj)
    remaining = (1 << n) - 1
    used = [0] * n
    color = [0] * n
    order = iter(clique)
    while remaining:
        i = next(order, None)
        if i is None:
            i = max(
                vertices(remaining),
                key=lambda v: (used[v].bit_count(), (adj[v] & remaining).bit_count()),
            )
        b = (~used[i]) & (used[i] + 1)
        color[i] = b.bit_length()
        remaining ^= 1 << i
        for j in vertices(adj[i] & remaining):
            used[j] |= b
    return color


def options(root, ids, models, alternatives=(), extras=()):
    """Independent row choices. A group assignment is one atomic option."""
    opts = {i: {m[i] for m in models.values()} for i in ids}
    opts["T0599"].update(F1)
    opts["T0749"].update(F2)
    for r in alternatives:
        require(nums(r["groups"]) == models["M0"][r["id"]], r["id"])
        opts[r["id"]].add(nums(r["alternative_groups"]))
    p = root / "followup" / "reclassification"
    if "linked" in extras:
        codes = {r["a_code"]: r["id"] for r in readfile(p / "ratings.csv")}
        for r in readfile(p / "cards.csv"):
            opts[codes[r["code"]]].add(nums(r["groups"]))
    if "same" in extras:
        for r in readfile(root / "data" / "same_cas_cards.csv"):
            opts[r["id"]].add(nums(r["groups"]))
    if "changes" in extras:
        for pack in json.loads(
            (root / "certificates" / "minimum_groups.json").read_text(encoding="utf-8-sig")
        ):
            for i, v in pack["changes"].items():
                opts[i].add(nums(v))
    require(all(c and all(c) for c in opts.values()), "missing row option")
    return tuple(tuple(sorted(opts[i])) for i in ids)


def mixed(opts, rules):
    """Enumerate exactly the realizable joint choices for each separate pair."""

    @lru_cache(None)
    def worst(left, right):
        return max(rules[tuple(sorted((x, y)))] for g in left for h in right for x in g for y in h)

    return bytes(worst(a, b) for a, b in itertools.combinations(opts, 2))


def profile(opts):
    return {
        "combinations": str(math.prod(map(len, opts))),
        "options_histogram": dict(sorted(Counter(map(len, opts)).items())),
    }


def proof(grades, n):
    """Equal open neighbourhoods form independent sets. Colour one representative."""
    net = graph(n, grades)
    classes = {}
    for i, row in enumerate(net):
        classes.setdefault(row, []).append(i)
    reps = [t[0] for t in classes.values()]
    little = [sum(1 << j for j, x in enumerate(reps) if (r >> x) & 1) for r in classes]
    color = greedy_color(little, [])
    c = greedy_clique(little, max(color))
    if len(c) < max(color):
        color = greedy_color(little, c)
    c = [reps[j] for j in c]
    by_row = dict(zip(classes, color))
    color = [by_row[r] for r in net]
    # Verify against the original 767-vertex graph, without contraction.
    require(
        len(c) == len(set(c)) == len(set(color)) == max(color) and min(color) == 1, "nonmatching bounds"
    )
    require(all(net[x] >> y & 1 for x, y in itertools.combinations(c, 2)), "clique")
    used = {}
    for i, k in enumerate(color):
        require(not net[i] & used.get(k, 0), "colour conflict")
        used[k] = used.get(k, 0) | (1 << i)
    return c, color


def evaluate(root, save_witnesses=False):
    ids, models, rules = inputs(root)
    grids = make_scenarios(ids, models, rules)
    n = len(ids)
    frequencies = {}
    cliques = {}
    witnesses = {}

    def stats(g):
        if g not in frequencies:
            clique, colors = proof(g, n)
            h = hashlib.sha256(g).hexdigest()
            cliques[h] = sorted(clique)
            frequencies[g] = {
                "I": g.count(2),
                "C": g.count(1),
                "O": g.count(0),
                "lower": len(clique),
                "upper": max(colors),
                "sha256": h,
            }
            if save_witnesses:
                witnesses[h] = {"clique": [ids[v] for v in sorted(clique)], "colors": colors}
        return frequencies[g]

    # Count distinct assignments, unordered pair grades and hard constraints separately.
    signature = bytes([0, 0, 1] + [0] * 253)

    def coverage(selected):
        return {
            "nominal": len(selected),
            "distinct_assignments": len({a for a, g in selected}),
            "distinct_grades": len({g for a, g in selected}),
            "distinct_incompatibility_graphs": len({g.translate(signature) for a, g in selected}),
            "largest_individual_minimum": max(stats(g)["upper"] for a, g in selected),
        }

    cases = []
    for (b, i, j), (labels, g) in grids.items():
        cases.append(
            {
                "background": b,
                "T0599": ";".join(map(str, F1[i])),
                "T0749": ";".join(map(str, F2[j])),
                **stats(g),
            }
        )
    scopes = {}
    for tag, chosen in SCOPES.items():
        g = aggregate(grids, chosen)
        scopes[tag] = {**coverage([row for (b, i, j), row in grids.items() if b in chosen]), **stats(g)}

    # A clique in the union need not occur in any one listed graph. See whether
    # the largest-form M0 and Wide graphs already cover all edges of our clique.
    clique = cliques[scopes["Review"]["sha256"]]
    nodes = set(clique)
    missing = {}
    for b in ("M0", "Wide"):
        g = grids[b, 3, 3][1]
        missing[b] = [
            (ids[i], ids[j])
            for grade, (i, j) in zip(g, itertools.combinations(range(n), 2))
            if grade < 2 and i in nodes and j in nodes
        ]
    pair_cover = {
        "clique": [ids[i] for i in clique],
        "missing_edges_in_largest_forms": missing,
        "covered_by_union": not set(missing["M0"]) & set(missing["Wide"]),
    }

    # Individual candidate effects starting from independent row mixing without
    # the thirteen alternative records. Each margin uses the same starting point.
    baseline = options(root, ids, models)
    mix = mixed(baseline, rules)
    alternatives = readfile(root / "data" / "alternative_groups.csv")
    require(len(alternatives) == len({r["id"] for r in alternatives}) == 13, "alternatives")
    # Legacy: the two target rows are fully replaced by their four choices.
    legacy_rows = [r for r in alternatives if r["id"] not in ("T0599", "T0749")]
    require(len(legacy_rows) == 12, "legacy coverage")
    legacy = options(root, ids, {"M0": models["M0"]}, legacy_rows)
    scopes["Legacy"] = {**profile(legacy), **stats(mixed(legacy, rules))}

    margins = []
    for r in alternatives:
        opts = options(root, ids, models, [r])
        g = mixed(opts, rules)
        margins.append(
            {
                "id": r["id"],
                "new_candidate": opts != baseline,
                "delta_I": g.count(2) - mix.count(2),
                "delta_C": g.count(1) - mix.count(1),
                **stats(g),
            }
        )

    # Evaluate all eight source subsets, without assuming that similarly named
    # forms are identical. Source effects can overlap.
    sources = ("same", "linked", "changes")
    subsets = {}
    for size in range(4):
        for subset in itertools.combinations(sources, size):
            opts = options(root, ids, models, alternatives, subset)
            g = mixed(opts, rules)
            report = {**profile(opts), **stats(g)}
            subsets["+".join(subset) or "none"] = report
            if not subset:
                scopes["Mix"] = report
            if subset == sources:
                scopes["Cards"] = report

    result = {
        "records": n,
        "pairs": math.comb(n, 2),
        "scopes": scopes,
        "cases": cases,
        "review_clique_test": pair_cover,
        "independent_without_alternatives": {**profile(baseline), **stats(mix)},
        "single_alternative": margins,
        "card_sources": subsets,
    }
    if save_witnesses:
        result.update(vertex_order=ids, witnesses=witnesses)
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo_root", type=Path)
    parser.add_argument(
        "--witnesses",
        action="store_true",
        help="emit vertex order and one certificate per computed grade matrix",
    )
    args = parser.parse_args()
    print(json.dumps(evaluate(args.repo_root, args.witnesses), indent=2))
