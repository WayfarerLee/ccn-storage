"""Independent CSV recount for Table 4.8. Standard library only, read-only.

    python -B public_recount.py REPOSITORY [--summary]

The default JSON includes the scores and all 1,300 event rows. If a previously
generated results/rg48.csv is present, its scores are compared only after the
independent recount. No repository code is imported or executed.
"""
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


class Mismatch(Exception):
    """A diagnostic containing only controlled, non-identifying text."""


def require(condition, message):
    if not condition:
        raise Mismatch(message)


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file, strict=True)
        columns = reader.fieldnames or []
        require(columns and len(columns) == len(set(columns)), "Missing or duplicate CSV header")
        for row in reader:
            require(None not in row and None not in row.values(), "Irregular CSV row")
            yield row


def rebuild(root):
    data = root / "data"
    rg = sorted(int(row["group"]) for row in records(data / "groups.csv"))
    require(len(rg) == len(set(rg)) == 68, "Reactive group inventory")
    grades = ("Compatible", "Caution", "Incompatible")
    rules = {}
    for row in records(data / "group_pairs.csv"):
        key = tuple(sorted((int(row["group_a"]), int(row["group_b"]))))
        require(key not in rules, "Duplicate group rule")
        rules[key] = grades.index(row["compatibility"])
    require(rules.keys() == set(combinations_with_replacement(rg, 2)), "Incomplete group rules")

    materials = list(records(data / "materials.csv"))
    ids = [row["id"] for row in materials]
    require(len(ids) == len(set(ids)) == 767, "Record inventory")
    memberships = [set(map(int, row["groups"].split(";"))) for row in materials]
    require(all(s and s.issubset(rg) for s in memberships), "Invalid group membership")

    # Work directly on unordered record pairs. If a,b is seen as a,b and b,a,
    # only one occurrence of this particular RG combination is retained.
    counts = Counter()
    edges = [dict() for _ in ids]
    occurring = set()
    for i, j in combinations(range(len(ids)), 2):
        pairs = {tuple(sorted(t)) for t in product(memberships[i], memberships[j])}
        grade = max(rules[t] for t in pairs)
        counts[grades[grade]] += 1
        if grade == 2:
            tags = tuple(t for t in pairs if rules[t] == 2)
            edges[i][j] = tags
            occurring.update(tags)
    require(counts == dict(zip(grades, (123930, 69169, 100662))), "Pair totals")
    require(sum(counts.values()) == 293761 and len(occurring) == 690, "Pair universe")
    return ids, counts, edges, occurring


def score(labels, k, edges):
    blocks = defaultdict(list)
    for i, group in enumerate(labels):
        blocks[group].append(i)
    require(len(labels) == len(edges) and set(blocks) == set(range(1, k + 1)), "Invalid partition")
    total, residual = 0, Counter()
    for members in blocks.values():
        for i, j in combinations(members, 2):
            tags = edges[i].get(j)
            if tags:
                total += 1
                residual.update(tags)
    return total, residual


def baseline(cert, ids, edges, tags):
    plans = list(records(cert / "allocations" / "minimum.csv"))
    require([row["id"] for row in plans] == ids, "Baseline record order")
    totals, events = {}, {}
    for k in range(1, 50):
        labels = [int(row[f"K{k}"]) for row in plans]
        totals[k], current = score(labels, k, edges)
        if k > 1:
            for a, b in tags:
                if current[a, b] > previous[a, b]:
                    events[k, a, b] = (current[a, b], previous[a, b])
        previous = current
    require(len(events) == 1300 and len({t[1:] for t in events}) == 426, "Observed decreases")
    declared = {}
    for row in records(cert / "rg48_events.csv"):
        key = tuple(int(row[t]) for t in ("k", "a", "b"))
        require(key not in declared and events.get(key) == (int(row["base_before"]), int(row["base_after"])),
                "Event membership or baseline count")
        declared[key] = row["old"], row["v5"]
    require(declared.keys() == events.keys(), "Missing baseline events")
    return totals, events, declared


def witnesses(cert, edges, totals, events):
    scores, used = {}, set()
    ends = defaultdict(dict)
    for row in records(cert / "rg48_witnesses.csv"):
        name, k = row["id"], int(row["k"])
        require(re.fullmatch(r"[WX][0-9]{4}", name) and name not in scores and k in totals, "Witness identifier")
        labels = tuple(map(int, row["groups"].split(";")))
        require((name[0], labels) not in used and list(dict.fromkeys(labels)) == list(range(1, k + 1)),
                "Duplicate or noncanonical partition")
        used.add((name[0], labels))
        total, residual = score(labels, k, edges)
        require(total == totals[k], "Witness score differs from the baseline for " + name)
        scores[name] = {"k": k, "I": total}
        require(row["before"] or row["after"], "Unused witness")
        for side, high in (("before", k), ("after", k + 1)):
            if not row[side]:
                continue
            for tag in row[side].split(";"):
                a, b = map(int, tag.split(":"))
                key = high, a, b
                require(key in events and side not in ends[key], "Duplicate or unknown witness event")
                ends[key][side] = name, residual[a, b]
    require(Counter(name[0] for name in scores) == {"W": 268, "X": 14}, "Witness count")
    return scores, ends


def reconcile(events, declared, ends):
    result, transitions = {}, Counter()
    for (k, a, b), (x, y) in sorted(events.items(), reverse=True):
        key = k, a, b
        old, v5 = declared[key]
        followup = v5
        evidence = {}
        if key in ends:
            require(ends[key].keys() == {"before", "after"}, "Missing witness endpoint")
            src, u = ends[key]["before"]
            dst, v = ends[key]["after"]
            require(src[0] == dst[0] and u <= v, "Witness does not avoid the decrease")
            require(v5 == ("W" if src[0] == "W" else "U"), "Witness edition")
            followup = "W"
            evidence = dict(before_id=src, after_id=dst, before=u, after=v)
        else:
            require(v5 in ("F", "U"), "Missing avoidance witness")
        transitions[old, v5, followup] += 1
        result[f"K{k}-{a}-{b}"] = dict(k=k, a=a, b=b, base_before=x, base_after=y,
                                      old=old, v5=v5, followup=followup, **evidence)
    require(transitions == {("F", "F", "F"): 446, ("W", "W", "W"): 776, ("U", "W", "W"): 60,
                            ("U", "U", "W"): 14, ("U", "U", "U"): 4}, "Edition transitions")
    return result


def compare_export(path, events):
    if not path.is_file():
        return "absent"
    seen = set()
    for row in records(path):
        key = row["event_id"]
        require(key in events and key not in seen, "Export event identifiers")
        seen.add(key)
        expected = events[key]
        for field in ("k", "a", "b", "base_before", "base_after", "old", "v5", "followup",
                      "before_id", "after_id", "before", "after"):
            require(row[field] == str(expected.get(field, "")), "Export mismatch at " + key + " " + field)
    require(seen == events.keys(), "Incomplete export")
    return "matched"


def recount(root, summary=False):
    cert = root / "certificates"
    ids, counts, edges, tags = rebuild(root)
    totals, events, declared = baseline(cert, ids, edges, tags)
    scores, ends = witnesses(cert, edges, totals, events)
    details = reconcile(events, declared, ends)
    comparison = compare_export(root / "results" / "rg48.csv", details)
    tally = {}
    for prefix in ("W", "X"):
        cases = [r for r in details.values() if r.get("before_id", "").startswith(prefix)]
        ties = sum(r["before"] == r["after"] for r in cases)
        tally[prefix] = dict(partitions=sum(s.startswith(prefix) for s in scores), events=len(cases),
                             equal=ties, increased=len(cases)-ties)
    result = dict(status="pass", records=len(ids), pairs=sum(counts.values()), grades=counts,
                  rg_combinations=len(tags), event_combinations=len({t[1:] for t in events}),
                  events=len(details), witnesses=tally, scored_witnesses=len(scores),
                  scored_endpoints=2*len(ends), comparison_to_optional_export=comparison,
                  editions={t: Counter(r[t] for r in details.values()) for t in ("old", "v5", "followup")},
                  unresolved=[key for key, row in details.items() if row["followup"] == "U"],
                  scope="CSV recount of pair grades, observed decreases and W/X witness scores. "
                        "Historical labels and the 446 F labels are read from the event ledger. "
                        "Their bounds and global optimality of the baseline scores require separate proofs.")
    if not summary:
        result.update(baseline_I=totals, witness_scores=scores, event_details=details)
    return result


def main():
    try:
        require(len(sys.argv) == 2 or (len(sys.argv) == 3 and sys.argv[2] == "--summary"),
                "Usage: python -B public_recount.py REPOSITORY [--summary]")
        report = recount(Path(sys.argv[1]), len(sys.argv) == 3)
    except Mismatch as exc:
        report = {"status": "failed", "reason": str(exc)}
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        report = {"status": "failed", "reason": "CSV input error", "kind": type(exc).__name__}
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))
    return 0 if report["status"] == "pass" else 1


if __name__ == "__main__":
    sys.exit(main())
