"""최소 군 수. 서로 모두 비적합한 q건(하한)과 q군의 비적합 쌍 없는 배치(상한)를 함께 확인한다.

certificates/minimum_groups.json 의 항목마다 판정을 다시 만들고, 저장된 집합과 배치를 원자료로 검사한다.
증거를 찾는 과정은 이 검사에 필요하지 않다.
"""
from functools import lru_cache
import numpy as np
from .data import ALTERNATIVE, CERTIFICATES, GROUPS, IDS, MATERIALS, OFFICIAL, PAIR_LEVEL, POSITION, allocation, numbers, read_json
from .graph import changed, graph, inside, is_clique, levels

SUBSETS = {"official": np.array(OFFICIAL), "definition": ~np.array(OFFICIAL),
           "batch_matched": np.array([r["batch"] == "matched_456" for r in MATERIALS]),
           "batch_reviewed": np.array([r["batch"] == "reviewed_554" for r in MATERIALS])}


@lru_cache(maxsize=None)
def certificates():
    return {c["name"]: c for c in read_json(CERTIFICATES / "minimum_groups.json")}


def edges(c):
    """증명서가 말하는 판정의 비적합 그래프"""
    if c["kind"] in ("base", "without35", "union", "union9", "caution"):
        return graph(c["kind"])
    if c["kind"] == "subset":
        return graph()
    return levels(changed({t: numbers(g) for t, g in c["changes"].items()})) == 2


@lru_cache(maxsize=None)
def minimum_groups(name):
    """증명서를 확인하고 (최소 군 수, 비적합 쌍의 수)를 돌려준다."""
    c = certificates()[name]
    e, labels, members = edges(c), allocation("minimum_groups", name), [POSITION[t] for t in c["clique"]]
    use = SUBSETS[name] if c["kind"] == "subset" else np.ones(len(IDS), bool)
    q = np.flatnonzero(use)
    k = len(set(labels[q].tolist()))
    good = bool((labels[q] > 0).all()) and use[members].all() and is_clique(e, members) and inside(e[np.ix_(q, q)], labels[q]) == 0
    if not good or len(members) != k or k != c["minimum_groups"]:
        raise ValueError(f"최소 군 수의 증거가 맞지 않습니다: {name}")
    return k, int(e[np.ix_(q, q)].sum()) // 2


def options(t):
    return (GROUPS[POSITION[t]], ALTERNATIVE[t]) if t in ALTERNATIVE else (GROUPS[POSITION[t]],)


def incompatible(a, b):
    return any(PAIR_LEVEL[x, y] == 2 for x in a for y in b)


def every_combination():
    """13건의 8,192가지 판정 조합에서 최소 군 수가 항상 48 또는 49임을 확인하고, 49가 되는 원인 기록 네 건을 돌려준다."""
    base = certificates()["base"]["clique"]
    four = [t for t in ALTERNATIVE if certificates()[f"alternative {t}"]["minimum_groups"] == 49]

    def always(members, fixed):
        """fixed에 정한 판정을 두고 나머지가 어느 판정이든 서로 모두 비적합한가"""
        o = {t: fixed.get(t, options(t)) for t in members}
        return all(incompatible(a, b) for i, t in enumerate(members) for u in members[:i] for a in o[t] for b in o[u])
    ok = minimum_groups("any of nine alternatives")[0] == 48 and minimum_groups("any alternative")[0] == 49
    ok &= always(base, {t: (GROUPS[POSITION[t]],) for t in four})                             # 네 건이 모두 기준 판정이면 48
    ok &= all(always(certificates()[f"alternative {t}"]["clique"], {t: (ALTERNATIVE[t],)}) for t in four)   # 한 건이라도 바뀌면 49
    if not ok:
        raise ValueError("판정 조합의 증거가 맞지 않습니다")
    return four
