"""군별 지수. 군의 지수 = 100 x (비적합 쌍 + 주의 쌍 / 2) / 전체 쌍. 기록이 한 건뿐인 군은 쌍이 없어 평균에서 뺀다."""
from collections import namedtuple
from fractions import Fraction
import numpy as np
from .graph import base

Block = namedtuple("Block", "records pairs incompatible caution")


def blocks(labels, m=None):
    """군마다 기록 수, 전체 쌍, 비적합 쌍, 주의 쌍 (군 번호 순서)"""
    m, labels, out = base() if m is None else m, np.asarray(labels), []
    for g in sorted(set(labels.tolist())):
        v = np.flatnonzero(labels == g)
        s = m[np.ix_(v, v)]
        out.append(Block(len(v), len(v) * (len(v) - 1) // 2, int((s == 2).sum()) // 2, int((s == 1).sum()) // 2))
    return out


def index(b):
    return Fraction(100 * (2 * b.incompatible + b.caution), 2 * b.pairs)


def score(b):
    """배치 전체의 값. 계산은 모두 분수로 하고 마지막에만 반올림한다."""
    use = [x for x in b if x.pairs]
    cost = sum(Fraction(2 * x.incompatible + x.caution, 2) for x in use)
    v = [index(x) for x in use]
    return dict(incompatible=sum(x.incompatible for x in use), caution=sum(x.caution for x in use), cost=cost,
                mean=sum(v) / len(v), maximum=max(v), weighted=100 * cost / sum(x.pairs for x in use), groups=len(use))
