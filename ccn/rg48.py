"""Reconstruct Table 4.8 from the public graph and two independent proof families."""
import csv
from collections import Counter, defaultdict
from functools import lru_cache

import numpy as np

from .data import CERTIFICATES, GROUPS, PAIR_LEVEL, minimum
from .graph import graph
from . import rg48_bounds, rg48_witnesses


def baseline():
    i, j = np.nonzero(np.triu(graph(), 1))
    combos = defaultdict(list)
    for n, (a, b) in enumerate(zip(i, j)):
        for c in {(min(x, y), max(x, y)) for x in GROUPS[a] for y in GROUPS[b] if PAIR_LEVEL[x, y] == 2}:
            combos[c].append(n)
    together = np.array([minimum(k)[i] == minimum(k)[j] for k in range(1, 50)])
    result = {}
    for (a, b), ix in combos.items():
        residual = together[:, ix].sum(1)
        for t in np.flatnonzero(residual[:-1] < residual[1:]):
            result[int(t) + 2, a, b] = int(residual[t + 1]), int(residual[t])
    if (len(combos), len(result), len({key[1:] for key in result})) != (690, 1300, 426):
        raise ValueError(
            ("comparison universe", len(combos), len(result), len({key[1:] for key in result}))
        )
    return result


def reconcile(events, base, forced, avoided, extra):
    if set(forced) & set(avoided) or (set(forced) | set(avoided)) & set(extra):
        raise ValueError("conflicting proof families")
    if (set(forced) | set(avoided) | set(extra)) - base.keys():
        raise ValueError("certificate outside observed decreases")
    seen = set()
    out = []
    for r in events:
        key = k, a, b = tuple(int(r[x]) for x in ("k", "a", "b"))
        if key in seen or base.get(key) != (int(r["base_before"]), int(r["base_after"])):
            raise ValueError(("baseline", key, base.get(key)))
        seen.add(key)
        label = "F" if key in forced else "W" if key in avoided else "U"
        if r["v5"] != label or r["old"] not in (("W", "U") if label == "W" else (label,)):
            raise ValueError(("classification", key))
        w = avoided.get(key, extra.get(key, {}))
        f = forced.get(key, {})
        out.append(
            dict(
                event_id=f"K{k}-{a}-{b}",
                k=k,
                a=a,
                b=b,
                base_before=base[key][0],
                base_after=base[key][1],
                old=r["old"],
                v5=label,
                followup="W" if key in extra else label,
                method=f.get("method", "witness" if w else "open"),
                lower=f.get("lower", ""),
                upper=f.get("upper", ""),
                before_id=w.get("before_id", ""),
                after_id=w.get("after_id", ""),
                before=w.get("before", ""),
                after=w.get("after", ""),
            )
        )
    if seen != base.keys():
        raise ValueError("missing decrease")
    if Counter((r["old"], r["v5"], r["followup"]) for r in out) != {
        ("F", "F", "F"): 446,
        ("W", "W", "W"): 776,
        ("U", "W", "W"): 60,
        ("U", "U", "W"): 14,
        ("U", "U", "U"): 4,
    }:
        raise ValueError("edition totals")
    return out


@lru_cache(maxsize=1)
def audit():
    with (CERTIFICATES / "rg48_events.csv").open(encoding="utf8", newline="") as f:
        return reconcile(
            csv.DictReader(f),
            baseline(),
            rg48_bounds.check(),
            rg48_witnesses.check(),
            rg48_witnesses.check_extra(),
        )
