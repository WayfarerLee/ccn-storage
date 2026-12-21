"""Numeric log audit, without invoking a search executable or replaying a trajectory.

search_audit.csv carries the three stages (1, 2, 3) of the annealing study.
search_trials.csv uses experiment 1 for the independent starts (SA and TS)
and 2 for the five-method comparison. Method codes 1..5 map to METHODS below.
Budget 0 denotes the independent loop schedule; 1 and 2 map to BUDGETS.
The order is one-based in the comparison. Repeat and order are zero for
independent starts. A missing start_I or C is encoded as -1.

All I and C columns count incompatible and caution pairs. The stored costs
of the first two series are log evidence. Only the five-method final
assignments and the separate reference allocations are rescored here.
"""
import csv
from collections import Counter, defaultdict
from itertools import combinations, product
from math import exp, isclose, sqrt
from pathlib import Path
from statistics import median

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
METHODS = ("SA", "TA", "TS", "ILS", "GLS")
BUDGETS = ("proposals_65536", "time_30ms")
SIZES = (3, 4, 5, 6, 7, 8, 9, 48)
TEMPERATURES = {1: (0.01,) * 10, 2: (0.01, 0.01, 0.1, 0.1, 0.35) * 2,
                3: (0.01, 0.01, 0.1, 0.35, 1.0)}
AUDIT = ("stage k seed T0 Tmin attempts main_proposals valid_proposals accepted "
         "perturb_attempts perturb_valid perturb_accepted uphill_tested uphill_accepted resets I C").split()
TRIAL = "experiment method budget k repeat seed order steps start_I I C".split()


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _read(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _numeric(name, fields):
    rows = _read(name)
    _check(rows and all(list(r) == fields for r in rows), "Unexpected numeric log columns")
    return [{k: (float if k in ("T0", "Tmin") else int)(x) for k, x in row.items()} for row in rows]


def _reference():
    # Rate the reference allocations from the public group rules. Do not use
    # published optima to determine the comparison target.
    materials = _read("data/materials.csv")
    ids = [r["id"] for r in materials]
    _check(len(ids) == len(set(ids)) == 767, "Expected 767 records")
    position = {x: j for j, x in enumerate(ids)}
    profiles = [r["groups"].split(";") for r in materials]
    rules = {}
    for r in _read("data/group_pairs.csv"):
        a, b = r["group_a"], r["group_b"]
        _check((a, b) not in rules, "Duplicate group rule")
        rules[a, b] = rules[b, a] = r["compatibility"] == "Incompatible"
    edges = [(i, j) for i, j in combinations(range(len(ids)), 2)
             if any(rules[x, y] for x, y in product(profiles[i], profiles[j]))]
    left, right = np.array(edges).T
    columns = _read("certificates/allocations/minimum.csv")
    _check([r["id"] for r in columns] == ids, "Reference order mismatch")
    reference = {}
    for k in range(2, 50):
        labels = np.array([int(r[f"K{k}"]) for r in columns])
        _check(len(set(labels)) == k and min(labels) > 0, "Invalid reference labels")
        reference[k] = int((labels[left] == labels[right]).sum())
    # Collapse all edges by the public class membership. Each edge still
    # contributes exactly one, irrespective of the two class sizes.
    classes = _read("data/search_classes.csv")
    index = np.full(len(ids), -1)
    for j, r in enumerate(classes):
        _check(int(r["position"]) == j, "Class order mismatch")
        for x in r["members"].split(";"):
            _check(index[position[x]] == -1, "Repeated class member")
            index[position[x]] = j
    _check(len(classes) == 172 and min(index) >= 0, "Incomplete class assignment")
    w = np.zeros((len(classes), len(classes)), dtype=int)
    np.add.at(w, (index[left], index[right]), 1)
    _check(not w.diagonal().any(), "An incompatibility lies within a class")
    x, y = np.nonzero(w)
    return reference, (len(classes), x, y, w[x, y])


def _counters(rows):
    names = AUDIT[5:-2]
    sums = {name: sum(r[name] for r in rows) for name in names}
    return {"runs": len(rows), **sums,
            "uphill_acceptance_percent": 100 * sums["uphill_accepted"] / sums["uphill_tested"]}


def _annealing(rows, reference):
    """Check replication, seed and endpoint schedules, plus the proposal accounting."""
    expected = {(stage, k, j) for k in range(2, 49) for stage, grid in TEMPERATURES.items()
                for j in range(len(grid))}
    seen = set()
    for r in rows:
        stage, k = r["stage"], r["k"]
        j = r["seed"] - 161000000 - 100000 * stage - 100 * k
        key = (stage, k, j)
        _check(key in expected and key not in seen, "Unexpected or repeated stage, group count or seed")
        seen.add(key)
        _check(r["T0"] == TEMPERATURES[stage][j] and isclose(r["Tmin"] * 70, r["T0"], rel_tol=1e-13),
               "Temperature schedule mismatch")
        _check(r["attempts"] == r["main_proposals"] + r["perturb_attempts"] == 2_000_000,
               "Proposal budget mismatch")
        _check(0 <= r["accepted"] <= r["valid_proposals"] <= r["main_proposals"] and
               0 <= r["uphill_accepted"] <= r["uphill_tested"] <= r["valid_proposals"] and
               r["accepted"] - r["uphill_accepted"] == r["valid_proposals"] - r["uphill_tested"] >= 0,
               "Invalid main proposal counters")
        _check(0 <= r["perturb_accepted"] <= r["perturb_valid"] <= r["perturb_attempts"] <= 160
               and (r["perturb_accepted"] == 4 or (r["perturb_accepted"] < 4 and r["perturb_attempts"] == 160))
               and r["resets"] == 1, "Invalid perturbation counters")
        _check(r["I"] >= reference[k] and r["C"] >= 0, "Invalid final log score")
    _check(seen == expected, "Missing stage records")
    histogram = Counter(r["perturb_accepted"] for r in rows)
    temperatures = []
    for t in sorted({r["T0"] for r in rows}):
        part = [r for r in rows if r["T0"] == t]
        # Conditional probabilities for one specified worsening move at the
        # start. These are not observed frequencies over entire cooling runs.
        probabilities = {"I_plus_1_unit_scale": 100 * exp(-1 / t),
                         "I_plus_1_at_K2_reference": 100 * exp(-1 / (t * max(1, 0.04 * sqrt(reference[2] + 1)))),
                         "mean_plus_0_01": 100 * exp(-0.01 / (0.20 * t)),
                         "mean_plus_0_10": 100 * exp(-0.10 / (0.20 * t))}
        temperatures.append({"T0": t, "runs_per_k": len(part) // 47, "theory_percent": probabilities,
                             **_counters(part)})
    return {"k_count": len({r["k"] for r in rows}), **_counters(rows),
            "stage_counts": [sum(r["stage"] == s for r in rows) for s in (1, 2, 3)],
            "temperature_rows": temperatures, "perturbation_histogram": [histogram[j] for j in range(5)],
            "four_moves": histogram[4], "fewer_than_four": len(rows) - histogram[4], "no_move": histogram[0],
            "logged_reference_hits": sum(r["I"] == reference[r["k"]] for r in rows),
            "scope": "numeric_logs_and_conditional_probabilities"}


def _independent(rows, reference):
    """Keep different algorithms' units separate. A step does not imply a move."""
    records = {}
    for r in rows:
        k, method = r["k"], r["method"]
        _check(7 <= k <= 49 and method in (1, 3) and (k, method) not in records,
               "Invalid independent-start key")
        _check(r["seed"] == 20261216 + k and r["budget"] == r["repeat"] == r["order"] == 0
               and r["start_I"] == -1, "Invalid independent-start design")
        _check(r["I"] >= reference[k] and r["C"] >= 0, "Invalid independent score")
        if method == 1:
            _check(0 < r["steps"] <= 12 * 600_000 and (r["I"] == 0 or r["steps"] == 12 * 600_000),
                   "Invalid annealing steps")
        else:
            _check(r["steps"] == 6 * 5500, "Invalid tabu steps")
        records[k, method] = r
    _check(len(records) == 86, "Missing independent scores")
    report = {}
    for method in (1, 3):
        gaps = {k: records[k, method]["I"] - reference[k] for k in range(7, 50)}
        report[METHODS[method - 1]] = {
            "hit_k": [k for k, v in gaps.items() if v == 0], "total_gap": sum(gaps.values()),
            "steps": sum(records[k, method]["steps"] for k in gaps)}
    a, b = set(report["SA"]["hit_k"]), set(report["TS"]["hit_k"])
    return {"k_count": len(records) // 2, **report, "sa_hits": len(a), "ts_hits": len(b),
            "common_hits": len(a & b), "union_hits": len(a | b), "ts_extra": sorted(b - a),
            "best_of_two_gap": sum(min(records[k, m]["I"] for m in (1, 3)) - reference[k] for k in range(7, 50)),
            "scope": "independent_start_logs"}


def _initial(n, k, state):
    """Reconstruct only the starting class labels from the comparison seed."""
    def draw(bound):
        nonlocal state
        state ^= (state << 13) & 0xffffffff
        state ^= state >> 17
        state ^= (state << 5) & 0xffffffff
        return state % bound
    z = [i if i < k else draw(k) for i in range(n)]
    for i in range(n - 1, 0, -1):
        j = draw(i + 1)
        z[j], z[i] = z[i], z[j]
    return np.array(z)


def _comparison(rows, reference, scoring):
    n, left, right, weight = scoring
    alphabet = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijkl"

    def score(z):
        return int(weight[z[left] == z[right]].sum())

    saved = {}
    for r in _read("data/search_runs.csv"):
        key = (int(r["groups"]), int(r["repeat"]), METHODS.index(r["method"]) + 1,
               BUDGETS.index(r["budget"]) + 1)
        _check(key not in saved, "Duplicate saved assignment")
        saved[key] = r
    expected = set(product(SIZES, range(30), range(1, 6), (1, 2)))
    _check(saved.keys() == expected, "Missing or unexpected comparison assignment")
    starts, groups, hit = {}, defaultdict(list), Counter()
    for r in rows:
        k, rep, method, budget = r["k"], r["repeat"], r["method"], r["budget"]
        key = k, rep, method, budget
        _check(key in saved, "Missing or duplicate comparison trial")
        stored = saved.pop(key)
        seed = (20261215 + rep * 374761393) & 0xffffffff
        _check(r["seed"] == int(stored["seed"]) == seed and r["order"] == (method - rep - 1) % 5 + 1,
               "Seed or method order mismatch")
        _check(r["C"] == -1 and r["steps"] > 0 and (budget == 2 or r["steps"] == 65536),
               "Invalid comparison budget or missing-value marker")
        if (k, rep) not in starts:
            starts[k, rep] = score(_initial(n, k, seed))
        _check(starts[k, rep] == r["start_I"], "Reconstructed starting score mismatch")
        z = np.array([alphabet.index(x) for x in stored["assignment"]])
        _check(len(z) == n and set(z) == set(range(k)), "Invalid stored group labels")
        final = score(z)
        _check(r["I"] == int(stored["incompatible"]) == final and reference[k] <= final <= r["start_I"],
               "Final score mismatch")
        hit[k] += int(final == reference[k])
        groups[method, budget].append((r["steps"], final - reference[k]))
    _check(not saved, "Incomplete comparison log")
    result = []
    for (method, budget), pairs in sorted(groups.items()):
        counts, gaps = zip(*pairs)
        result.append({"method": METHODS[method - 1], "budget": BUDGETS[budget - 1],
                       "runs": len(pairs), "min_proposals": min(counts), "max_proposals": max(counts),
                       "total_proposals": sum(counts), "median_proposals": median(counts),
                       "hits": gaps.count(0), "median_gap": median(gaps), "mean_gap": sum(gaps) / len(gaps)})
    return {"runs": len(rows), "classes": n, "starts": len(starts), "k": list(SIZES),
            "hits_by_k": [hit[k] for k in SIZES], "rows": result, "scope": "start_scores_and_final_assignments"}


def collect():
    """Use only numeric logs and published inputs. No elapsed-time check or solver run."""
    reference, scoring = _reference()
    trials = _numeric("data/search_trials.csv", TRIAL)
    _check(all(r["experiment"] in (1, 2) for r in trials), "Unknown experiment code")
    return {"annealing": _annealing(_numeric("data/search_audit.csv", AUDIT), reference),
            "independent": _independent([r for r in trials if r["experiment"] == 1], reference),
            "comparison": _comparison([r for r in trials if r["experiment"] == 2], reference, scoring)}
