"""Replay the four frozen classification scenarios, using only the standard library.

Run with Python 3.10 or newer: python -B crosscheck.py REPO_ROOT
The JSON report goes to stdout. No repository files are written.
P = Compatible, C = Caution, I = Incompatible. Pair counts are unordered.
If followup/reclassification/impact.csv accompanies the inputs, the summary
is compared after recomputing all four scenarios. Otherwise the number of
reference metrics checked is zero. This checks mathematical certificates and
fixed partitions only. Chemical validity and route optimization are out of scope.
"""

import argparse
import csv
import itertools
import json
from pathlib import Path


SCENARIOS = ("M0", "AB", "A", "B")
RANK = {"Compatible": 0, "Caution": 1, "Incompatible": 2}
GRADES = "PCI"
REVIEW = Path("followup/reclassification")
ALLOCATIONS = Path("certificates/allocations")


def require(test, message):
    if not test:
        raise ValueError(message)


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file)
        header = reader.fieldnames
        require(header and len(header) == len(set(header)), f"{path.name}: header")
        for row in reader:
            require(None not in row and None not in row.values(),
                    f"{path.name}: malformed row {reader.line_num}")
            yield row


def index(rows, key, expected=None):
    result = {}
    for row in rows:
        value = row[key]
        require(value and value not in result, f"missing or repeated {key}: {value}")
        result[value] = row
    if expected is not None:
        require(result.keys() == set(expected), f"wrong {key} coverage")
    return result


def load_group_table(root):
    table = {}
    for row in records(root / "data/group_pairs.csv"):
        a, b = int(row["group_a"]), int(row["group_b"])
        require((a, b) not in table, f"duplicate group pair {a}, {b}")
        table[a, b] = table[b, a] = RANK[row["compatibility"]]
    universe = {a for a, _ in table}
    require(len(universe) == 68 and len(table) == len(universe) ** 2,
            "missing group pairs or diagonal")
    return table, universe


def parse_groups(text, universe):
    terms = [int(x) for x in text.split(";")]
    result = frozenset(terms)
    require(len(terms) == len(result) and result <= universe, "bad reactive group set")
    return result


def load_scenarios(root, universe):
    materials = index(records(root / "data/materials.csv"), "id")
    targets = {i for i, row in materials.items() if row["evidence"] == "definition"}
    require(len(materials) == 767 and len(targets) == 208, "population mismatch")
    ratings = index(records(root / REVIEW / "ratings.csv"), "id", targets)
    for rater in ("a", "b"):
        codes = {f"{rater.upper()}{i:03d}" for i in range(1, 209)}
        index(ratings.values(), rater + "_code", codes)
    structures = index(records(root / REVIEW / "structures.csv"), "code",
                       {row["a_code"] for row in ratings.values()})
    # The structural review is linked only to verify coverage. It cannot
    # overwrite either rating or break ties in the two-rater scenario.
    for row in structures.values():
        require(row["status"] in {"제안", "보류"}, "unknown structure status")
        if row["proposal"]:
            parse_groups(row["proposal"], universe)
        else:
            require(row["status"] == "보류", "empty structure proposal")
    base = {i: parse_groups(row["groups"], universe) for i, row in materials.items()}
    assignments = {s: base.copy() for s in SCENARIOS}
    agreed = 0
    for i, row in ratings.items():
        for rater in ("a", "b"):
            require(row[rater + "_status"] in {"제안", "보류"}, "unknown rating status")
            # Single-rater sensitivity includes all nonempty tentative sets.
            assignments[rater.upper()][i] = parse_groups(row[rater + "_groups"], universe)
        if (row["a_status"] == row["b_status"] == "제안"
                and assignments["A"][i] == assignments["B"][i]):
            assignments["AB"][i] = assignments["A"][i]
            agreed += 1
    return assignments, agreed


def blocks(rows, column, count):
    buckets = [[] for _ in range(count)]
    for i, row in rows.items():
        label = int(row[column])
        require(1 <= label <= count, f"{column}: out of range")
        buckets[label - 1].append(i)
    require(all(buckets), f"{column}: empty class")
    return buckets


def load_partitions(root, ids):
    def allocation(file):
        return index(records(root / ALLOCATIONS / file), "id", ids)

    minimum = allocation("minimum.csv")
    certified = allocation("minimum_groups.csv")
    other = allocation("other.csv")
    fixed = {
        "base48_I": blocks(minimum, "K48", 48),
        "free3_fixed_I": blocks(minimum, "K3", 3),
        "mean3_fixed_I": blocks(other, "mean_K3", 3),
    }
    route = index(records(root / "followup/route/route.csv"), "id", ids)
    cells = {}
    for k in range(49, 0, -1):
        parents = blocks(route, f"group{k}", k)
        cells[k] = blocks(route, f"color{k}", max(k, 48))
        parent = {i: p for p, members in enumerate(parents) for i in members}
        for cell in cells[k]:
            require(len({parent[i] for i in cell}) == 1, f"K={k}: cross-parent cell")

    def partition(parts):
        return {frozenset(members) for members in parts}

    require(partition(blocks(certified, "base", 48)) == partition(fixed["base48_I"]),
            "inconsistent baseline 48-class certificates")
    require(partition(blocks(minimum, "K49", 49)) == partition(cells[49]),
            "inconsistent initial partition")
    return fixed, cells


def load_proofs(root, ids):
    data = {s: [] for s in SCENARIOS}
    for row in records(root / REVIEW / "proof.csv"):
        if row["scenario"] in data:
            data[row["scenario"]].append(row)
    return {s: index(rows, "id", ids) for s, rows in data.items()}


def residual(parts, graph):
    # Each pair inside a cell is counted exactly once, regardless of how many
    # incompatible group pairs caused the edge. Sum across all cells at K.
    return sum(b in graph[a] for part in parts
               for a, b in itertools.combinations(part, 2))


def certify(proof, graph):
    require(all(r["clique"] in {"0", "1"} for r in proof.values()), "invalid clique flag")
    clique = [i for i, r in proof.items() if r["clique"] == "1"]
    require(all(j in graph[i] for i, j in itertools.combinations(clique, 2)),
            "missing edge in proposed clique")
    colors = {int(row["color"]) for row in proof.values()}
    classes = blocks(proof, "color", len(colors))
    require(residual(classes, graph) == 0, "coloring has an incompatible edge")
    require(len(clique) == len(classes), "strict gap between lower and upper bounds")
    return len(clique), len(classes)


def evaluate(root):
    table, universe = load_group_table(root)
    definitions, agreed = load_scenarios(root, universe)
    base = definitions["M0"]
    ids = sorted(base)
    fixed, cells = load_partitions(root, ids)
    proofs = load_proofs(root, ids)
    total = len(ids) * (len(ids) - 1) // 2
    initial_grades = bytearray(total)
    result = {}
    for scenario in SCENARIOS:
        mapping = definitions[scenario]
        graph = {i: set() for i in ids}
        transition = [[0] * 3 for _ in range(3)]
        for pos, (i, j) in enumerate(itertools.combinations(ids, 2)):
            # Include a == b when distinct records contain the same group.
            level = max(table[a, b] for a in mapping[i] for b in mapping[j])
            if scenario == "M0":
                initial_grades[pos] = level
            transition[initial_grades[pos]][level] += 1
            if level == RANK["Incompatible"]:
                graph[i].add(j)
                graph[j].add(i)
        grades = {code: sum(row[t] for row in transition) for t, code in enumerate(GRADES)}
        require(sum(grades.values()) == total, f"{scenario}: pair count")
        lower, upper = certify(proofs[scenario], graph)
        # K=49 describes the initial partition, outside the 48 route steps.
        steps = {k: residual(cells[k], graph) for k in range(48, 0, -1)}
        peak = max(steps.values())
        summary = {
            "changed_ids": sum(base[i] != mapping[i] for i in ids),
            "changed_pairs": total - sum(transition[t][t] for t in range(3)),
            "new_I": transition[0][2] + transition[1][2],
            "lost_I": transition[2][0] + transition[2][1],
            "I": grades["I"], "C": grades["C"],
            "lower": lower, "upper": upper,
            "initial49_I": residual(cells[49], graph),
            "failed_steps": sum(n > 0 for n in steps.values()),
            "worst_cell_I": peak,
            **{name: residual(parts, graph) for name, parts in fixed.items()},
        }
        result[scenario] = {
            "summary": summary,
            "counts": grades,
            "transitions_from_M0": {
                old: dict(zip(GRADES, transition[t])) for t, old in enumerate(GRADES)
            },
            "I_by_K_after_partition": steps,
            "peak_K": [k for k, n in steps.items() if n == peak] if peak else [],
        }
    return {"records": len(ids), "unordered_pairs": total, "AB_eligible": agreed,
            "scenarios": result}


def compare(result, reference):
    expected = index(records(reference), "scenario")
    checks = 0
    for scenario, output in result["scenarios"].items():
        require(scenario in expected, f"missing reference scenario {scenario}")
        for column, value in output["summary"].items():
            reported = int(expected[scenario][column])
            require(reported == value,
                    f"{scenario} {column}: recomputed {value}, reported {reported}")
            checks += 1
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo_root", type=Path)
    root = parser.parse_args().repo_root
    report = evaluate(root)
    reference = root / REVIEW / "impact.csv"
    report["impact_metrics_checked"] = compare(report, reference) if reference.is_file() else 0
    print(json.dumps(report, indent=2))
