"""비적합 최소 배치에서 피할 수 없는 경고.

48건이 서로 모두 비적합하므로, K군(32~48)에 48-K쌍만 남으면 그 쌍은 모두 이 48건 안에 있고 서로 겹치지 않는다.
이 사실은 서로 모두 비적합한 48건을 어떻게 골라도 성립하므로, 남는 쌍은 여러 48건 집합에 공통된 32건 안에서만 생긴다.
따라서 경고 수의 최솟값과 최댓값은 32건의 짝짓기 문제가 되고, 저장된 767건 배치가 그 값을 실제로 이룬다.
"""
from functools import lru_cache
import numpy as np
from .data import CERTIFICATES, GROUPS, POSITION, allocation, minimum, read_json
from .graph import graph, hazards, inside, is_clique

CODES = ["G", "R3", "E", "R1", "F", "T", "R4", "C", "R2", "UR"]


@lru_cache(maxsize=None)
def core():
    """저장된 48건 집합 12벌에 공통된 기록. 남는 쌍은 어느 집합에서든 그 안에 있어야 하므로 이 기록들 사이에서만 생긴다."""
    e, sets = graph(), [[POSITION[t] for t in q] for q in read_json(CERTIFICATES / "cliques48.json")]
    if not all(len(q) == 48 and is_clique(e, q) for q in sets):
        raise ValueError("48건 집합이 아닙니다")
    return sorted(set.intersection(*map(set, sets)))


def forced():
    """서로 모두 비적합한 48건을 어떻게 골라도 들어가는 기록.

    48군 배치에는 비적합 쌍이 없으므로 48건 집합은 군마다 정확히 한 건씩 고른 것이다. 다른 어떤 군의 후보와도
    비적합하지 않은 기록을 지워 가다가 후보가 하나만 남는 군의 기록은 모든 집합에 들어간다.
    """
    e, labels = graph(), minimum(48)
    near = [frozenset(np.flatnonzero(r).tolist()) for r in e]
    d, again = [frozenset(np.flatnonzero(labels == g).tolist()) for g in sorted(set(labels.tolist()))], True
    while again:
        again = False
        for a in range(48):
            k = frozenset(v for v in d[a] if all(b == a or near[v] & d[b] for b in range(48)))
            if k != d[a]:
                d[a], again = k, True
    return sorted(next(iter(x)) for x in d if len(x) == 1)


@lru_cache(maxsize=None)
def table():
    """경고마다 (32군의 최소, 최대, 기본 배치, 피할 수 있는 가장 적은 군 수)"""
    import networkx as nx
    e, c, out = graph(), core(), {}
    warn = {(a, b): hazards(GROUPS[a], GROUPS[b]) for i, a in enumerate(c) for b in c[i + 1:]}

    def count(labels, h):
        pairs = [(i, j) for i, j in zip(*np.nonzero(np.triu(e))) if labels[i] == labels[j]]
        if not all(p in warn for p in pairs):
            raise ValueError("32건 밖에 비적합 쌍이 있습니다")
        return sum(h in warn[p] for p in pairs), len(pairs)

    def best(h, sign):
        g = nx.Graph()
        g.add_weighted_edges_from((a, b, 100 + sign * (h in w)) for (a, b), w in warn.items())
        m = nx.max_weight_matching(g, maxcardinality=True)
        return sum(h in warn[min(p), max(p)] for p in m), len(m)
    for h in CODES:
        low, high = best(h, -1), best(h, 1)
        g = nx.Graph()
        g.add_nodes_from(c)
        g.add_edges_from(p for p, w in warn.items() if h not in w)
        free = 48 - len(nx.max_weight_matching(g, maxcardinality=True))
        if low[1] != 16 or high[1] != 16:
            raise ValueError
        for name, want, k in ((f"{h}_min", low[0], 32), (f"{h}_max", high[0], 32), (f"{h}_avoid{free}", 0, free)):
            labels = allocation("warnings_K32", name)                # 실제 배치로도 같은 값이 나오는가
            if len(set(labels.tolist())) != k or count(labels, h) != (want, 48 - k):
                raise ValueError(name)
        out[h] = (low[0], high[0], count(minimum(32), h)[0], free)
    return out


def exchangeable():
    """32건의 496쌍 가운데 32군 최소 배치에서 함께 놓일 수 있음을 배치로 확인한 쌍의 수"""
    e, seen = graph(), set()
    for k in range(31):
        labels = allocation("warnings_K32", f"pair_{k}")
        if inside(e, labels) != 16 or len(set(labels.tolist())) != 32:
            raise ValueError
        seen |= {(i, j) for i, j in zip(*np.nonzero(np.triu(e))) if labels[i] == labels[j]}
    return len(seen)
