"""다른 판정이 가능한 13건의 8,192가지 조합에서 배치에 남는 비적합 쌍"""
from itertools import combinations
import numpy as np
from .data import ALTERNATIVE, GROUPS, IDS, POSITION
from .graph import graph, inside
from .minimum import incompatible

SWITCH = list(ALTERNATIVE)
COMBINATIONS = (np.arange(1 << len(SWITCH))[:, None] >> np.arange(len(SWITCH))) & 1


def additive():
    """두 기록이 함께 바뀔 때에만 생기는 변화가 없는가. 없으면 조합의 값은 기록별 증감의 합이다."""
    g = {t: GROUPS[POSITION[t]] for t in SWITCH}
    return all(incompatible(ALTERNATIVE[a], ALTERNATIVE[b]) - incompatible(ALTERNATIVE[a], g[b]) - incompatible(g[a], ALTERNATIVE[b]) + incompatible(g[a], g[b]) == 0
               for a, b in combinations(SWITCH, 2))


def increments(labels):
    """(기준 판정의 비적합 쌍, 기록을 하나만 바꿀 때의 증감 13개)"""
    e, out = graph(), []
    for t in SWITCH:
        i = POSITION[t]
        same = [int(j) for j in np.flatnonzero(labels == labels[i]) if j != i]
        out.append(sum(incompatible(ALTERNATIVE[t], GROUPS[j]) - bool(e[i, j]) for j in same))
    return inside(e, labels), np.array(out)


def counts(labels):
    """조합마다 남는 비적합 쌍(8,192개)"""
    b, c = increments(labels)
    return b + COMBINATIONS @ c
