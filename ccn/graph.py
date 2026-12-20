"""쌍의 등급과 비적합 그래프. 두 물질의 모든 그룹 조합 가운데 가장 엄격한 등급이 쌍의 등급이다."""
from functools import lru_cache
import numpy as np
from .data import ALTERNATIVE, GROUPS, IDS, PAIR_HAZARDS, PAIR_LEVEL, POSITION

CODES = sorted({a for a, _ in PAIR_LEVEL})
_INDEX = {g: i for i, g in enumerate(CODES)}


def membership(groups):
    """기록 x 그룹의 0/1 표"""
    m = np.zeros((len(groups), len(CODES)), np.float32)
    for i, s in enumerate(groups):
        m[i, [_INDEX[g] for g in s]] = 1
    return m


def related(groups, condition, other=None):
    """조건에 맞는 그룹 조합을 하나라도 가진 쌍을 True로 표시한다(대각선은 False)."""
    q = np.array([[condition(a, b) for b in CODES] for a in CODES], np.float32)
    x = membership(groups)
    out = (x @ q @ (x if other is None else membership(other)).T) > 0
    if other is None:
        np.fill_diagonal(out, False)
    return out


def levels(groups=None):
    """쌍마다 0 적합, 1 주의, 2 비적합"""
    groups = GROUPS if groups is None else groups
    return np.where(related(groups, lambda a, b: PAIR_LEVEL[a, b] == 2), 2,
                    related(groups, lambda a, b: PAIR_LEVEL[a, b] >= 1).astype(int)).astype(np.int8)


def changed(changes):
    """기준 판정에서 일부 기록의 그룹만 바꾼 목록"""
    groups = list(GROUPS)
    for t, g in changes.items():
        groups[POSITION[t]] = frozenset(g)
    return groups


def hazards(a, b):
    """두 그룹 집합 사이에서 비적합한 그룹 조합에 붙은 경고"""
    return frozenset().union(*(PAIR_HAZARDS[x, y] for x in a for y in b if PAIR_LEVEL[x, y] == 2), frozenset())


def identical_pairs(m):
    """그룹 구성이 완전히 같으면서 비적합으로 판정되는 쌍"""
    return [(i, j) for i, j in zip(*np.nonzero(np.triu(m == 2))) if GROUPS[i] == GROUPS[j]]


@lru_cache(maxsize=None)
def base():
    m = levels()
    m.flags.writeable = False
    return m


@lru_cache(maxsize=None)
def graph(name="base"):
    """이름으로 부르는 비적합 그래프.

    base       기준 판정
    without35  그룹 구성이 같은 35쌍을 비적합에서 뺀 판정
    reduced    T0425와 T0572를 다른 판정으로 바꾼 그래프. 기준 그래프의 부분그래프이므로 여기서 얻은 하한은 기준에도 성립한다.
    caution    주의 이상인 쌍
    union      13건이 어느 판정이든 비적합이 될 수 있는 쌍을 모두 남긴 그래프
    union9     T0749, T0804, T0829, T0830은 기준 판정에 두고 나머지 9건에 대해 만든 union
    """
    m = base()
    e = m == 2
    if name == "without35":
        e = e.copy()
        for i, j in identical_pairs(m):
            e[i, j] = e[j, i] = False
    elif name == "reduced":
        small = levels(changed({t: ALTERNATIVE[t] for t in ("T0425", "T0572")})) == 2
        if (small & ~e).any():
            raise ValueError("부분그래프가 아닙니다")
        e = small
    elif name == "caution":
        e = m >= 1
    elif name in ("union", "union9"):
        free = [t for t in ALTERNATIVE if name == "union" or t not in ("T0749", "T0804", "T0829", "T0830")]
        options = [{g, ALTERNATIVE[t]} if t in free else {g} for t, g in zip(IDS, GROUPS)]
        e = e.copy()
        for t in free:
            i = POSITION[t]
            for j in range(len(IDS)):
                if j != i:
                    e[i, j] = e[j, i] = any(PAIR_LEVEL[x, y] == 2 for a in options[i] for b in options[j] for x in a for y in b)
    elif name != "base":
        raise KeyError(name)
    e = np.array(e)
    e.flags.writeable = False
    return e


def inside(e, labels):
    """같은 군에 든 쌍 가운데 e에 표시된 쌍의 수"""
    labels = np.asarray(labels)
    return int(e[labels[:, None] == labels[None, :]].sum()) // 2


def classes(e):
    """비적합한 상대가 완전히 같은 기록끼리 묶은 부류. 같은 부류 안에는 비적합 쌍이 없다."""
    found = {}
    for i, row in enumerate(e):
        found.setdefault(row.tobytes(), []).append(i)
    return list(found.values())


def is_clique(e, members):
    """서로 모두 비적합한가"""
    q = np.asarray(members)
    return len(set(q.tolist())) == len(q) and int(e[np.ix_(q, q)].sum()) == len(q) * (len(q) - 1)
