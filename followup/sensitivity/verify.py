"""Replay the six-switch experiment from public CCN inputs. Python 3.11+, stdlib."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

HERE = Path(__file__).resolve().parent
SWITCHES = ("T0804", "T0829", "T0830", "T0706", "T0112", "T0563")
HEADER = ("mask ids changed compatible_to_caution compatible_to_incompatible "
          "caution_to_incompatible added incompatible min_groups A_initial "
          "A_cells B_initial B_cells clique_key coloring_key").split()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, strict=True)
        columns = reader.fieldnames or []
        check(columns and len(set(columns)) == len(columns), f"CSV header {path.name}")
        result = list(reader)
        check(all(None not in r and None not in r.values() for r in result),
              f"CSV row {path.name}")
        return result


def unique(pairs):
    result = {}
    for key, val in pairs:
        check(key not in result, f"duplicate key {key}")
        result[key] = val
    return result


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=unique)


def groups(text):
    nums = tuple(sorted(map(int, text.split(";"))))
    check(len(nums) == len(set(nums)), "duplicate group")
    return nums


def read_inputs(root):
    data = root / "data"
    mats = unique((r["id"], r) for r in rows(data / "materials.csv"))
    base = {i: groups(r["groups"]) for i, r in mats.items()}
    definitions = {i for i, r in mats.items() if r["evidence"] == "definition"}
    check(Counter(r["evidence"] for r in mats.values()) ==
          {"definition": 208, "official": 559}, "evidence counts")

    # Public fields permit checking coverage, not the chemical judgment itself.
    evidence = rows(data / "definition_evidence.csv")
    assigned, structures = defaultdict(set), defaultdict(set)
    for r in evidence:
        assigned[r["id"]].add(int(r["group"]))
        structures[r["id"]].add(r["smiles"].strip())
    check(len(evidence) == 320 and sum(map(len, assigned.values())) == 316
          and set(assigned) == definitions, "definition coverage")
    for i in definitions:
        check(assigned[i] == set(base[i]) and len(structures[i]) == 1
              and "" not in structures[i], f"definition fields {i}")

    cards = unique(((r["id"], r["cameo_card"]), groups(r["groups"]))
                   for r in rows(data / "same_cas_cards.csv"))
    by_id = defaultdict(set)
    for (i, card), g in cards.items():
        check(i in base and card, "card reference")
        by_id[i].add(g)
    check(len(cards) == 726 and all(base[i] in by_id[i] for i in base.keys() - definitions),
          "official group links")
    counts = Counter("absent" if i not in by_id else
                     "match" if base[i] in by_id[i] else "different" for i in definitions)
    check(counts == {"absent": 182, "match": 16, "different": 10}, "card coverage")

    alt = unique((r["id"], r) for r in rows(data / "alternative_groups.csv"))
    check(len(alt) == 13 and alt.keys() <= definitions
          and alt.keys() - by_id.keys() == set(SWITCHES), "six-switch scope")
    check(all(groups(r["groups"]) == base[i] for i, r in alt.items()), "baseline groups")
    changed = {i: groups(alt[i]["alternative_groups"]) for i in SWITCHES}
    check(all(set(base[i]) < set(changed[i]) for i in SWITCHES), "group additions")

    codes = sorted(unique((int(r["group"]), r) for r in rows(data / "groups.csv")))
    levels = {"Compatible": 0, "Caution": 1, "Incompatible": 2}
    table = unique((tuple(sorted((int(r["group_a"]), int(r["group_b"])))),
                    levels[r["compatibility"]]) for r in rows(data / "group_pairs.csv"))
    check(len(codes) == 68 and set(table) == set(combinations_with_replacement(codes, 2)),
          "group-pair coverage")
    for (a, b), n in list(table.items()):
        table[b, a] = n

    @cache
    def grade(x, y):
        return max(table[i, j] for i in x for j in y)
    return base, changed, grade, definitions


def read_certificates(root, ids):
    cert = root / "certificates"
    alloc = cert / "allocations"
    minima = unique((r["id"], r) for r in rows(alloc / "minimum_groups.csv"))
    check(minima.keys() == ids, "free allocation coverage")
    lower = unique((r["name"], r["clique"]) for r in load_json(cert / "minimum_groups.json")
                   if "clique" in r)
    upper = {}
    for name in ("any alternative", "any of nine alternatives"):
        upper[name] = {i: int(r[name]) for i, r in minima.items()}

    plans = {}
    for tag, file, col in (("A", "minimum.csv", "K23"), ("B", "other.csv", "final48_K23")):
        labels = unique((r["id"], int(r[col])) for r in rows(alloc / file))
        check(labels.keys() == ids and set(labels.values()) == set(range(1, 24)),
              f"{tag} group coverage")
        plans[tag] = {g: tuple(sorted(i for i in ids if labels[i] == g)) for g in range(1, 24)}
    return lower, upper, plans


def check_clique(clique, vertices, edges, key):
    check(len(set(clique)) == len(clique) > 0 and set(clique).issubset(vertices)
          and all(e in edges for e in combinations(sorted(clique), 2)), f"clique {key}")


def check_parent(proof, vertices, edges, key):
    check(set(proof) == {"cells", "clique"}, f"proof fields {key}")
    cells, clique = proof["cells"], proof["clique"]
    check_clique(clique, vertices, edges, key)
    owner = unique((i, c) for c, cell in enumerate(cells) for i in cell)
    check(len(cells) == len(clique) and all(cells) and owner.keys() == set(vertices),
          f"cell coverage {key}")
    check(all(owner[i] != owner[j] for i, j in edges), f"cell conflict {key}")
    return len(cells)


def verify(root, directory=HERE):
    base, alt, grade, definitions = read_inputs(root)
    lower, upper, plans = read_certificates(root, base.keys())
    expected = rows(directory / "cases.csv")
    check(len(expected) == 64 and list(expected[0]) == HEADER, "case table")
    proofs = load_json(directory / "certificates.json")

    ids = sorted(base)
    baseline = {(i, j): grade(base[i], base[j]) for i, j in combinations(ids, 2)}
    edges0 = {e for e, n in baseline.items() if n == 2}
    check(Counter(baseline.values()) == {0: 123930, 1: 69169, 2: 100662}
          and sum(i in definitions or j in definitions for i, j in edges0) == 40667,
          "baseline pairs")

    # Only pairs incident to a switched record can change. Recompute both ends
    # together, including pairs between two switched records, exactly once.
    possible = [e for e in baseline if e[0] in alt or e[1] in alt]
    pair_lists = {(p, g): list(combinations(v, 2)) for p, plan in plans.items()
                  for g, v in plan.items()}
    seen, index, results = {}, [], []
    for mask in range(64):
        switches = [i for j, i in enumerate(SWITCHES) if mask & (1 << j)]
        current = base | {i: alt[i] for i in switches}
        changed = Counter()
        edges = edges0.copy()
        for i, j in possible:
            old, new = baseline[i, j], grade(current[i], current[j])
            check(old <= new, "non-monotone change")
            if new != old:
                changed[old, new] += 1
                if new == 2:
                    edges.add((i, j))

        # With no fixed initial groups, verify the lower and upper bounds directly.
        trigger = next((i for i in SWITCHES[:3] if i in switches), None)
        lo_key = "alternative " + trigger if trigger else "base"
        hi_key = "any alternative" if trigger else "any of nine alternatives"
        clique, colors = lower[lo_key], upper[hi_key]
        check_clique(clique, base, edges, lo_key)
        chi = len(clique)
        check(set(colors.values()) == set(range(1, chi + 1))
              and all(colors[i] != colors[j] for i, j in edges), f"free coloring {mask}")

        values = [mask, ";".join(switches), sum(changed.values()), changed[0, 1],
                  changed[0, 2], changed[1, 2], len(edges) - len(edges0), len(edges), chi]
        for p, plan in plans.items():
            cost = cells = 0
            for g, vertices in plan.items():
                internal = frozenset(e for e in pair_lists[p, g] if e in edges)
                key = seen.setdefault((p, g, internal), f"{p}{g:02d}_{mask:02d}")
                count = check_parent(proofs[key], vertices, internal, key)
                index.append([mask, p, g, len(internal), count, key])
                cost += len(internal)
                cells += count
            values.extend((cost, cells))
        values.extend((lo_key, hi_key))
        check(expected[mask] == dict(zip(HEADER, map(str, values), strict=True)),
              f"case row {mask}")
        results.append(values)

    check(len(index) == 2944 and len(seen) == 61 and set(seen.values()) == set(proofs),
          "certificate coverage")
    check(Counter(r[8] for r in results) == {48: 8, 49: 56}
          and Counter(r[10] for r in results) == {49: 64}
          and Counter(r[12] for r in results) == {48: 4, 49: 32, 50: 28}, "distribution")
    check(results[0][9:13] == [52, 49, 56, 48]
          and results[-1][2:13] == [837, 426, 14, 397, 411, 101073, 49, 64, 49, 73, 50],
          "endpoint summary")
    return index


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path, help="CCN public repository root")
    parser.add_argument("--index", type=Path, help="write all 2944 checks to a new CSV")
    args = parser.parse_args()
    trace = verify(args.repo)
    if args.index:
        with args.index.open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["mask", "plan", "parent", "initial_pairs", "cells", "certificate"])
            writer.writerows(trace)
    print("PASS 208 definition records (182 absent / 16 matching / 10 differing card links);"
          " public fields only")
    print("PASS 64 cases; all six on: 837 changes, 411 added, 101073 incompatible")
    print("PASS free minimum 48/49: 8/56; A cells 49: 64; B cells 48/49/50: 4/32/28")
    print("PASS 2944 parent checks using 61 clique/color certificates")
