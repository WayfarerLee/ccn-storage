"""Additional checks for stored predictions, simulated inventories and alternative judgments.

Only the public CSV files are read. All group numbers in this module refer to the
study's saved profiles. The results describe model comparisons, not field outcomes.
"""
import csv
from itertools import combinations, product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
G, C, I, UNKNOWN = range(4)
SEEDS = (20261103, 20261104, 20261105)


def _read(file):
    with (ROOT / file).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _groups(text):
    return frozenset(int(x) for x in text.split(";") if x)


class Ratings:
    """Evaluate every distinct pair of group profiles once, without a saved pair matrix."""

    def __init__(self, profiles):
        grades = {"Compatible": G, "Caution": C, "Incompatible": I}
        codes = sorted(r["hazard"] for r in _read("data/hazards.csv") if r["hazard"] != "NR")
        rules = {}
        for r in _read("data/group_pairs.csv"):
            a, b = int(r["group_a"]), int(r["group_b"])
            _require((a, b) not in rules, "Duplicate group pair")
            mask = sum(1 << codes.index(x) for x in set(r["hazards"].split(";")) - {"", "NR"})
            rules[a, b] = rules[b, a] = (grades[r["compatibility"]], mask)
        self.index = {p: i for i, p in enumerate(dict.fromkeys(profiles))}
        n = len(self.index)
        self.level = np.full((n, n), UNKNOWN, np.int8)
        self.direct = np.zeros((n, n), np.int32)
        self.all_codes = np.zeros((n, n), np.int32)
        for a, i in self.index.items():
            for b, j in self.index.items():
                if i < j or not a or not b:
                    continue
                top = direct = union = 0
                for pair in product(a, b):
                    level, bits = rules[pair]
                    union |= bits
                    if level > top:
                        top, direct = level, 0
                    if level == top:
                        direct |= bits
                self.level[i, j] = self.level[j, i] = top
                self.direct[i, j] = self.direct[j, i] = direct
                self.all_codes[i, j] = self.all_codes[j, i] = union

    def encode(self, profiles):
        return np.array([self.index[p] for p in profiles])


def _models(rows):
    raw = {key: [_groups(r[key]) for r in rows] for key in ("groups", "rules", "tuned")}
    for seed in SEEDS:
        for kind in ("base", "extended"):
            key = f"rf_{kind}_{seed}"
            raw[kind, seed] = [p | _groups(r[key]) for p, r in zip(raw["rules"], rows)]
    return raw


def _bootstrap(model, folds, level, clusters):
    """Percentile intervals on the detection difference, resampling clusters within folds.

    The product uses the multiplicity of both endpoints. The sensitivity run counts
    a within-cluster pair once per sampled cluster, holding every draw fixed.
    """
    rng = np.random.default_rng(8)
    draws = 1000
    totals = np.zeros((2, 2, draws))
    seen = set()
    sizes = [len(np.unique(clusters[ix])) for ix in folds]
    # Fix the draw order explicitly: resample folds 0...4, then start the next replicate.
    sample = [[np.bincount(rng.integers(0, n, n), minlength=n) for n in sizes]
              for _ in range(draws)]
    for fold, ix in enumerate(folds):
        ids, row = np.unique(clusters[ix], return_inverse=True)
        _require(seen.isdisjoint(ids), "A structure cluster spans folds")
        seen.update(ids)
        n = len(ids)
        w = np.array([replicate[fold] for replicate in sample], dtype=float)
        a, b = np.triu_indices(len(ix), 1)
        def detected(key):
            p = model[key][ix]
            return (level[p[a], p[b]] == I).astype(int)
        reference = detected("groups")
        delta = detected(("extended", SEEDS[0])) - detected(("base", SEEDS[0]))
        for j, values in enumerate((reference, reference * delta)):
            counts = np.zeros((n, n))
            np.add.at(counts, (row[a], row[b]), values)
            both = ((w @ counts) * w).sum(1)
            totals[0, j] += both
            totals[1, j] += both - (w * w - w) @ counts.diagonal()
    _require(np.all(totals[:, 0] > 0), "Empty bootstrap denominator")
    limits = np.percentile(100 * totals[:, 1] / totals[:, 0], [2.5, 97.5], axis=1)
    return {"draws": draws, "seed": 8, "cluster_count": len(seen),
            "product_interval_pp": limits[:, 0].tolist(), "single_interval_pp": limits[:, 1].tolist()}


def _prediction(model, folds, level, clusters):
    y = model["groups"]
    left, right = np.concatenate([ix[np.array(np.triu_indices(len(ix), 1))] for ix in folds], axis=1)
    reference = level[y[left], y[right]] == I

    def grade(p):
        return level[p[left], p[right]]

    def metric(observed):
        tp = int(np.count_nonzero(reference & (observed == I)))
        fp = int(np.count_nonzero(~reference & (observed == I)))
        return {"true_positive": tp, "false_positive": fp,
                "precision_percent": round(100 * tp / (tp + fp), 2),
                "lower": int(np.count_nonzero(reference & (observed < I))),
                "unknown": int(np.count_nonzero(reference & (observed == UNKNOWN)))}

    deltas = []
    for seed in SEEDS:
        p, q = model["base", seed], model["extended", seed]
        a, b = grade(p), grade(q)
        common = (a != UNKNOWN) & (b != UNKNOWN)
        delta = reference * ((b == I).astype(int) - (a == I))
        deltas.append({"seed": seed, "exact_delta": int((q == y).sum() - (p == y).sum()),
                       "detected_delta": int(delta.sum()), "joint_pairs": int(common.sum()),
                       "joint_delta": int(delta[common].sum()),
                       "base_only_delta": int(delta[b == UNKNOWN].sum()),
                       "extended_only_delta": int(delta[a == UNKNOWN].sum())})
    p = model["extended", SEEDS[0]]
    one = np.stack([level[p[left], y[right]], level[y[left], p[right]]])[:, reference]
    return {"records": len(y), "pairs": len(left), "reference_I": int(reference.sum()),
            "extended": metric(grade(p)), "tuned": metric(grade(model["tuned"])),
            "one_endpoint": {"reference_I": int(one.size), "found": int((one == I).sum()),
                             "lower": int((one < I).sum()), "unknown": int((one == UNKNOWN).sum())},
            "extended_minus_base": deltas, "bootstrap": _bootstrap(model, folds, level, clusters)}


N = 12
LEFT, RIGHT = np.triu_indices(N, 1)
BIT = 1 << np.arange(N)
FULL = int(BIT.sum())


def _partitions():
    # Lexicographic restricted-growth strings without empty groups or label permutations.
    labels = np.array([x for x in product(range(3), repeat=N)
                       if x[0] == 0 and 1 in x and 2 in x and x.index(1) < x.index(2)], np.uint8)
    return np.ascontiguousarray(labels[:, LEFT] == labels[:, RIGHT], dtype=np.float32)


def _weights(grade):
    return np.choose(grade, [0, 0, 68, 67]).astype(np.float32)


def _solve(weights, inside, reference):
    # Equal weight vectors share their comparison, including the reference losses of ties.
    # Integer dot products are at most 66 * 68 and therefore exact in float32.
    unique, back = np.unique(weights, axis=0, return_inverse=True)
    winner, mean, optimum = [], [], []
    for start in range(0, len(unique), 64):
        scores = unique[start:start + 64] @ inside.T
        for row in scores:
            k = row.argmin()
            winner.append(k)
            mean.append(reference[row == row[k]].mean(dtype=np.float64))
            optimum.append(row[k])
    return tuple(np.array(values)[back.ravel()] for values in (winner, mean, optimum))


def _rank(known, models, truth, level):
    # Only the candidates' four model outputs compete. Hidden reference labels never vote.
    opponents = np.where(known, truth, models[2])
    grades = level[models[:, :, None, None], opponents[None, None, :, :]]
    varies = grades.max(0) != grades.min(0)
    varies[np.arange(N), :, np.arange(N)] = False
    points = np.where(known, -1, varies.sum(2).T)
    return np.argsort(-points, axis=1, kind="stable")


def _impact(models, level, inside, current, reference):
    # Reoptimize after changing just one prediction. The unchanged prediction contributes zero.
    perturbed = np.repeat(models[2][None, :], N * 3, axis=0)
    perturbed[np.arange(3 * N), np.arange(3 * N) // 3] = models[[0, 1, 3]].T.ravel()
    weights = _weights(level[perturbed[:, LEFT], perturbed[:, RIGHT]])
    _, _, best = _solve(weights, inside, reference)
    gap = (weights @ inside[current] - best).reshape(N, 3).sum(1)
    return np.argsort(-gap, kind="stable")


def _case(models, truth, level, inside, start):
    reference = inside @ (level[truth[LEFT], truth[RIGHT]] == I).astype(np.float32)
    start = np.r_[start, 0]
    rank = _rank((start[:, None] & BIT) != 0, models, truth, level)
    # Compute each score from the initial information alone. Reveal in this fixed order.
    paths = np.column_stack([start, start[:, None] + np.cumsum(BIT[rank[:, :3]], axis=1)])
    random = FULL - BIT[rank[:-1, :4]]  # One of the four hidden records remains hidden.
    known = np.arange(FULL + 1)[:, None] & BIT
    current = np.where(known, truth, models[2])
    weights = _weights(level[current[:, LEFT], current[:, RIGHT]])
    first, _, _ = _solve(weights[:1], inside, reference)
    impact = int(BIT[_impact(models, level, inside, first[0], reference)[:3]].sum())
    wanted = np.unique(np.r_[paths.ravel(), random.ravel(), impact])
    winner, tie_mean, _ = _solve(weights[wanted], inside, reference)
    loss = np.zeros(FULL + 1, int)
    loss[wanted] = reference[winner].astype(int)
    # For all-hidden runs retain both the first minimizer and the mean over *all* minimizers.
    positions = np.searchsorted(wanted, [paths[-1, 3], impact])
    same = inside[winner[np.searchsorted(wanted, paths[-1])]]
    observed = (same * (weights[paths[-1]] > 0)).sum(1)
    return (int(reference.min()), loss[paths[:-1]], loss[random], loss[paths[-1]], observed,
            loss[impact], tie_mean[positions])


def _outcomes(delta):
    return {"better": int((delta > 0).sum()), "equal": int((delta == 0).sum()),
            "worse": int((delta < 0).sum())}


def _information(model, folds, level):
    inside = _partitions()
    start = np.array([FULL - sum(BIT[list(x)]) for x in combinations(range(N), 4)])
    models = np.stack([model[k] for k in ("rules", ("base", SEEDS[0]), ("extended", SEEDS[0]), "tuned")])
    cases = [_case(models[:, ix], model["groups"][ix], level, inside, start)
             for fold in folds for ix in fold[:60].reshape(5, N)]
    opt, path, random, hidden, observed, impact, ties = map(np.stack, zip(*cases))
    change = path[:, :, :1] - path[:, :, 1:]
    gains = change[:, :, -1].mean(1)
    # Use integer differences for comparisons. Each random choice has probability 1/4.
    margin = (random.sum(2) - 4 * path[:, :, 3]).sum(1)
    advantage = margin / (4 * len(start))
    totals = path.sum((0, 1)) / len(start)
    excess = totals - opt.sum()
    return {
        "cases": len(cases), "partitions": len(inside), "masks_per_case": len(start),
        "masks": len(cases) * len(start), "reference_minimum": int(opt.sum()),
        "s4_totals": totals.tolist(), "random_total": float(random.mean((1, 2)).sum()),
        "s4_vs_random": _outcomes(margin), "s4_vs_start": [_outcomes(x) for x in change.transpose(2, 0, 1)],
        "excess_reduction_percent": round(float(100 * (1 - excess[-1] / excess[0])), 2),
        "gain_mean": float(gains.mean()), "gain_median": float(np.median(gains)),
        "advantage_mean": float(advantage.mean()), "advantage_median": float(np.median(advantage)),
        "all_hidden": {"s4_total": int(hidden[:, -1].sum()), "s6_total": int(impact.sum()),
                       "s4_tie_mean": float(ties[:, 0].sum()), "s6_tie_mean": float(ties[:, 1].sum()),
                       "s4_vs_start": _outcomes(hidden[:, 0] - hidden[:, -1]),
                       "case_5_2_observed": observed[21].astype(int).tolist(),
                       "case_5_2_reference": hidden[21].tolist()}
    }

def _all_totals(values, same, switched, left, right, flags):
    """For binary choices x,y the pair's value is a + bx + cy + dxy, including interactions."""
    base = int(values[0, same].sum())
    keep = same & ((switched[left] >= 0) | (switched[right] >= 0))
    a, b, c, d = values[:, keep].astype(int)
    x, y = switched[left[keep]], switched[right[keep]]
    n = flags.shape[1]
    first = np.zeros(n + 1, int)
    np.add.at(first, x, b - a)
    np.add.at(first, y, c - a)
    out = base + flags @ first[:n]
    interaction = d - b - c + a
    for i, j, delta in zip(x, y, interaction):
        if delta:
            _require(i >= 0 and j >= 0, "Interaction missing a switched record")
            out += delta * flags[:, i] * flags[:, j]
    return out


def _isolation23(labels, level, direct, switched, left, right, flags, all_I):
    # Select the eight-record group with three alternative profiles by membership alone.
    blocks = [np.flatnonzero(labels == k) for k in np.unique(labels)]
    target, = [ix for ix in blocks if len(ix) == 8 and (switched[ix] >= 0).sum() == 3]
    relevant = np.flatnonzero(np.isin(left, target) & np.isin(right, target))
    x, y = left[relevant], right[relevant]
    t = np.column_stack([flags, np.zeros(len(flags), int)])
    choices = t[:, switched[x]] + 2 * t[:, switched[y]]
    ll = level[choices, relevant]
    ww = direct[choices, relevant]
    moved = (np.arange(1, (1 << len(target)) - 1)[:, None] >> np.arange(len(target))) & 1
    kept = moved[:, np.searchsorted(target, x)] == moved[:, np.searchsorted(target, y)]
    base_ok = ~kept[:, ll[0] == I].any(1)
    robust_ok = ~kept[:, (ll == I).any(0)].any(1)

    def report(mask, size):
        local = (ll[:, mask] == I).sum(1)
        warnings = ww[:, mask].sum(1)
        total = all_I - (ll == I).sum(1) + local
        return {"moved": size, "base_C": int((ll[0, mask] == C).sum()),
                "base_I": int(local[0]), "worst_I": int(local.max()),
                "base_direct_I_codes": int(warnings[0]), "worst_direct_I_codes": int(warnings.max()),
                "local_zero": int((local == 0).sum()), "global_zero": int((total == 0).sum())}

    def choose(valid):
        sizes = moved.sum(1)
        minimum = int(sizes[valid].min())
        winners = np.flatnonzero(valid & (sizes == minimum))
        return {"feasible_splits": int(valid.sum()), "minimum_choices": len(winners),
                **report(kept[winners[0]], minimum)}

    return {"records": len(target), "directed_splits": len(moved),
            "before": report(np.ones(len(relevant), bool), 0),
            "base": choose(base_ok), "union": choose(robust_ok)}


def _alternatives(ids, current, alternatives, rules):
    allocations = _read("certificates/allocations/minimum.csv")
    _require(ids == [r["id"] for r in allocations], "Allocation record order differs")
    switches = {key: i for i, key in enumerate(alternatives)}
    switched = np.array([switches.get(t, -1) for t in ids])
    flags = (np.arange(1 << len(switches))[:, None] >> np.arange(len(switches))) & 1
    a = rules.encode(current)
    b = rules.encode([alternatives.get(t, p) for t, p in zip(ids, current)])
    left, right = np.triu_indices(len(ids), 1)

    def choices(matrix):
        return np.stack([matrix[x[left], y[right]] for y in (a, b) for x in (a, b)])

    level = choices(rules.level)
    direct, union = choices(rules.direct), choices(rules.all_codes)
    _require(not (level == UNKNOWN).any(), "Incomplete record profile")
    has_I = level == I
    number = np.bitwise_count(direct) * has_I
    variable = lambda z: int((z.min(0) != z.max(0)).sum())
    report = {"switches": len(switches), "scenarios": len(flags), "pairs": len(left),
              "variable_grade": variable(level), "variable_I": variable(has_I),
              "variable_all_codes": variable(union),
              "variable_direct_I_codes": variable(direct * has_I),
              "base_I_with_extra_codes": int(((direct[0] != union[0]) & has_I[0]).sum()),
              "base_G_to_I": int(((level[0] == G) & has_I.any(0)).sum()), "allocations": []}
    for k in range(1, 50):
        labels = np.array([int(r[f"K{k}"]) for r in allocations])
        _require(len(set(labels)) == k and min(labels) > 0, f"Invalid allocation K{k}")
        inside = labels[left] == labels[right]
        losses = _all_totals(has_I, inside, switched, left, right, flags)
        warnings = _all_totals(number, inside, switched, left, right, flags)
        report["allocations"].append({"k": k, "base_I": int(losses[0]), "worst_I": int(losses.max()),
                                      "worst_scenarios": int((losses == losses.max()).sum()),
                                      "base_direct_I_codes": int(warnings[0]),
                                      "worst_direct_I_codes": int(warnings.max())})
        if k == 23:
            isolation = _isolation23(labels, level, number, switched, left, right, flags, losses)
    return report, isolation


def collect():
    """Return computed quantities. Fixed comparison values are kept in the tests."""
    cards = _read("data/prediction/cards.csv")
    folds = [np.flatnonzero([int(r["fold"]) == i for r in cards]) for i in range(5)]
    _require(sum(map(len, folds)) == len(cards) and min(map(len, folds)) >= 60, "Invalid fold")
    raw = _models(cards)
    rulebook = Ratings(p for column in raw.values() for p in column)
    model = {name: rulebook.encode(column) for name, column in raw.items()}
    data = _read("data/materials.csv")
    ids = [r["id"] for r in data]
    current = [_groups(r["groups"]) for r in data]
    alt = _read("data/alternative_groups.csv")
    alternatives = {r["id"]: _groups(r["alternative_groups"]) for r in alt}
    _require(len(set(ids)) == len(ids) and len(alt) == len(alternatives), "Duplicate record")
    _require(all(_groups(r["groups"]) == current[ids.index(r["id"])] for r in alt),
             "Alternate table uses a different base profile")
    rules = Ratings(current + list(alternatives.values()))
    report, isolation = _alternatives(ids, current, alternatives, rules)
    clusters = np.array([int(r["cluster"]) for r in cards])
    return {"prediction": _prediction(model, folds, rulebook.level, clusters),
            "information": _information(model, folds, rulebook.level),
            "alternatives": report, "isolation23": isolation}
