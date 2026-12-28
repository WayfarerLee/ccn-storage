"""Prove the value of resolving one record before selecting a partition.

Compare (i) one common partition, (ii) partitions indexed by T0943 alone, and
(iii) the largest minimum among individual assignments. A conditional
colouring serves every assignment in its branch. A clique in ONE admissible
assignment attains its bound. No enumeration of the large Cartesian product
is needed. Both information rules are fixed before the assignment is used.
These are mathematical stress tests, not verified product ratings. No cost
for discovering a label, changing a partition or moving stock is included.

Run python -B followup/robust/adaptive.py to check the saved files. Use
--search only to regenerate the two files from public inputs.
"""
import argparse
import csv
import io
import itertools
import json
from pathlib import Path

from independent import (
    aggregate,
    inputs,
    make_scenarios,
    mixed,
    options,
    profile,
    proof,
    readfile,
    require,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TARGET = "T0943"
TABLE = HERE / "adaptive.csv"
WITNESS = HERE / "adaptive_proof.json"
FIELDS = [
    "scope",
    "information",
    "condition",
    "assignments",
    "common_K",
    "branch_K",
    "attained_K",
    "worst_single_K",
    "adaptive_K",
    "saved",
    "branch_I",
    "branch_C",
    "single_I",
    "single_C",
    "single_rule",
]


def groups(value):
    return ";".join(map(str, value))


def menu(values, rule):
    if rule == "full":
        return [(groups(a), [a]) for a in values]
    return [
        (f"8={flag}", [a for a in values if int(8 in a) == flag])
        for flag in (0, 1)
        if any(int(8 in a) == flag for a in values)
    ]


def condition_sets(root, ids, models, rules):
    data = readfile(root / "data" / "alternative_groups.csv")
    index = ids.index(TARGET)
    grids = make_scenarios(ids, models, rules)
    for scope in ("Legacy", "Review", "Mix", "Cards"):
        if scope == "Review":
            # The eight backgrounds have correlations across records.
            # Never splice independent rows in this scope.
            base = aggregate(grids, models)
            vals = sorted(set(m[TARGET] for m in models.values()))
            branches = []
            for rule in ("full", "binary"):
                for label, subset in menu(vals, rule):
                    selected = [b for b, m in models.items() if m[TARGET] in subset]
                    entries = {(b, i, j): v for (b, i, j), v in grids.items() if b in selected}
                    count = len({x for x, g in entries.values()})
                    branch = aggregate(grids, selected)
                    # Pick a feasible assignment only to witness a lower bound.
                    b = max(selected, key=lambda key: grids[key, 3, 3][1].count(2))
                    single = entries[b, 3, 3][1]
                    branches.append((rule, label, count, branch, single, b + ";G=3;S=3"))
        else:
            bg, rows, extras = models, data, ()
            if scope == "Legacy":
                bg = {"M0": models["M0"]}
                rows = [r for r in data if r["id"] not in ("T0599", "T0749")]
            if scope == "Cards":
                extras = ("same", "linked", "changes")
            opts = options(root, ids, bg, rows, extras)
            base = mixed(opts, rules)
            branches = []
            for rule in ("full", "binary"):
                for label, subset in menu(opts[index], rule):
                    vals = list(opts)
                    vals[index] = tuple(subset)
                    count = int(profile(vals)["combinations"])
                    branch = mixed(vals, rules)
                    # This explicit tie rule chooses exactly one permitted group
                    # set per row. It is not assumed to dominate the alternatives.
                    one = [(max(v, key=lambda choice: (len(choice), choice)),) for v in vals]
                    single = mixed(one, rules)
                    branches.append((rule, label, count, branch, single, "largest_size_then_lex"))
        yield scope, base, branches


def certificate(g, ids):
    clique, colors = proof(g, len(ids))
    return {"clique": [ids[i] for i in clique], "colors": colors}


def check_clique(g, clique, ids, tag):
    n = len(ids)
    require(len(clique) == len(set(clique)) > 0 and set(clique) <= set(ids), tag + " clique ids")
    for i, j in itertools.combinations(sorted(ids.index(v) for v in clique), 2):
        # Lexicographic unordered pairs (0,1)...(0,n-1),(1,2)... .
        require(g[i * (2 * n - i - 1) // 2 + j - i - 1] == 2, tag + " nonedge")
    return len(clique)


def check_colors(g, c, ids, tag):
    require(len(c) == len(ids) and all(type(v) is int for v in c), tag + " colors")
    require(set(c) == set(range(1, len(set(c)) + 1)), tag + " labels")
    require(
        all(a != b or grade < 2 for grade, (a, b) in zip(g, itertools.combinations(c, 2), strict=True)),
        tag + " conflict",
    )
    return len(set(c))


def run(generate=False):
    ids, models, rules = inputs(ROOT)
    data = {"ids": ids, "cases": {}} if generate else json.loads(WITNESS.read_text(encoding="utf-8"))
    require(data["ids"] == ids, "vertex order")
    seen = set()
    rows = []
    for scope, base, branches in condition_sets(ROOT, ids, models, rules):
        if generate:
            data["cases"][scope] = certificate(base, ids)
        seen.add(scope)
        pack = data["cases"][scope]
        common = check_colors(base, pack["colors"], ids, scope)
        require(check_clique(base, pack["clique"], ids, scope) == common, scope + " common bounds")
        for rule in ("full", "binary"):
            tested = []
            parts = []
            for mode, condition, count, branch, single, example in branches:
                if mode != rule:
                    continue
                parts.append(branch)
                tag = "/".join((scope, rule, condition))
                seen.add(tag)
                if generate:
                    data["cases"][tag] = {
                        "colors": certificate(branch, ids)["colors"],
                        "single_clique": certificate(single, ids)["clique"],
                    }
                entry = data["cases"][tag]
                upper = check_colors(branch, entry["colors"], ids, tag)
                lower = check_clique(single, entry["single_clique"], ids, tag)
                require(all(a <= b for a, b in zip(single, branch, strict=True)), tag + " nonmember")
                require(lower == upper <= common, tag + " bounds")
                tested.append((condition, count, upper, lower, branch, single, example))
            require(bytes(map(max, zip(*parts))) == base, scope + " branch cover")
            adaptive = max(z[2] for z in tested)
            worst = max(z[3] for z in tested)
            for condition, count, upper, lower, branch, single, example in tested:
                rows.append(
                    [
                        scope,
                        rule,
                        condition,
                        count,
                        common,
                        upper,
                        lower,
                        worst,
                        adaptive,
                        common - adaptive,
                        branch.count(2),
                        branch.count(1),
                        single.count(2),
                        single.count(1),
                        example,
                    ]
                )
            print(scope, rule, "common", common, "adaptive", adaptive, "worst individual", worst)
    require(seen == set(data["cases"]), "case coverage")
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(rows)
    if generate:
        WITNESS.write_text(
            json.dumps(data, separators=(",", ":")) + "\n", encoding="utf-8", newline="\n"
        )
        TABLE.write_text(buf.getvalue(), encoding="utf-8", newline="\n")
    else:
        require(TABLE.read_text(encoding="utf-8") == buf.getvalue(), "adaptive report")
    print("PASS", len(rows), "conditional bounds and 4 common partitions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true")
    run(parser.parse_args().search)
