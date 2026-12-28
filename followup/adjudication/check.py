"""Public cross-check of evidence strata and the current Table 4.8.

Run from the repository root. No network, private crosswalk or optional solver.
The earlier event witnesses and lower bounds are checked separately by
python -B -m ccn.edition5 --all --workers 6.
"""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))


def require(test, reason):
    if not test:
        raise ValueError(reason)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def groups(record):
    return frozenset(map(int, record["groups"].split(";")))


def inputs():
    data = ROOT / "data"
    materials = read(data / "materials.csv")
    by = {r["id"]: r for r in materials}
    require(len(by) == len(materials) == 767, "Material ids")
    rules = read(data / "group_pairs.csv")
    bad = {tuple(sorted((int(r["group_a"]), int(r["group_b"]))))
           for r in rules if r["compatibility"] == "Incompatible"}
    profiles = {i: groups(r) for i, r in by.items()}
    layer = {i: (0 if r["evidence"] == "official" else
                 {"definition_1": 1, "definition_2": 2, "definition_3": 3}[r["evidence_level"]])
             for i, r in by.items()}
    require(Counter(layer.values()) == {0:559, 1:99, 2:76, 3:33}, "Evidence strata")
    cards = defaultdict(set)
    for card in read(data / "same_cas_cards.csv"):
        require(card["id"] in by, "Published card link")
        cards[card["id"]].add(groups(card))

    @lru_cache(None)
    def incompatible(x, y):
        return any((min(a, b), max(a, b)) in bad for a in x for b in y)

    inferred = {i for i in by if layer[i]}
    bins = Counter((profiles[i] in cards[i], bool(cards[i] - {profiles[i]})) for i in inferred)
    require(bins == {(False,False):182, (True,False):13, (True,True):3, (False,True):10},
            "CAS agreement and alternatives")
    different = {i for i in inferred if cards[i] - {profiles[i]}}
    selected = {r["id"] for r in read(data / "alternative_groups.csv")}
    require(len(different) == len(selected) == 13 and len(selected & different) == 7,
            "Two 13-record subsets")
    print("PASS matched-only 13, both 3, different-only 10, no link 182. Overlap of subsets 7.")
    edges = {(i, j) for i, j in combinations(sorted(by), 2)
             if incompatible(profiles[i], profiles[j])}
    counts = Counter(tuple(sorted((layer[i], layer[j]))) for i, j in edges)
    require(len(edges) == 100662 and counts[0, 0] == 59995, "I counts")
    for z in range(1, 4):
        ids = [i for i in by if layer[i] == z]
        # Availability and profile agreement, not a human accuracy estimate.
        print("Stratum", z, "records", len(ids), "linked", sum(bool(cards[i]) for i in ids),
              "exact profile in linked cards", sum(profiles[i] in cards[i] for i in ids))
    print("I pairs official-only, mixed, definition-only:", counts[0, 0],
          sum(n for (a,b), n in counts.items() if a == 0 and b > 0),
          sum(n for (a,b), n in counts.items() if a > 0))
    cert = ROOT / "certificates"
    supplied = json.loads((cert / "minimum_groups.json").read_text(encoding="utf-8"))
    witnesses = read(cert / "allocations/minimum_groups.csv")
    require(len(witnesses) == len(by) and {x["id"] for x in witnesses} == set(by), "Color ids")
    for key, n in [("base", 48), ("official", 46), ("definition", 12)]:
        chosen = {i for i in by if key == "base" or by[i]["evidence"] == key}
        labels = {r["id"]: int(r[key]) for r in witnesses}
        require({i for i, x in labels.items() if x > 0} == chosen, key + " subset")
        require(len({labels[i] for i in chosen}) == n, key + " colors")
        clique, = [set(c["clique"]) for c in supplied if c["name"] == key]
        require(len(clique) == n and clique <= chosen and
                all(e in edges for e in combinations(sorted(clique), 2)), key + " clique")
        require(not any(labels[i] == labels[j] for i,j in edges if i in chosen and j in chosen),
                key + " conflict")
        print("PASS", key, "clique and coloring", n)
    return counts


def current_table():
    from ccn.followup import event_rows
    events = event_rows()
    require(len(events) == len({e["event_id"] for e in events}) == 1300, "Event keys")
    states = Counter((e["v5"], e["followup"], e["latest"]) for e in events)
    require(states == {("F","F","F"):446, ("W","W","W"):836, ("U","W","W"):14,
                       ("U","U","F"):3, ("U","U","W"):1}, "Event transitions")
    latest = Counter(e["latest"] for e in events)
    printed = read(HERE / "table4_8.csv")
    require([int(r["횟수"].replace(",", "")) for r in printed] ==
            [latest[k] for k in "FWU"] + [len(events)], "Table 4.8")
    print("PASS Table 4.8 F/W/U", *(latest[k] for k in "FWU"))


if __name__ == "__main__":
    inputs()
    current_table()
