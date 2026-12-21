"""Table 4.8에서 배치의 선택으로 감소를 피할 수 있는 사건을 검산한다.

groups는 공개 자료의 767개 기록 순서대로 적은 군 번호다. 각 행은 배치 하나이며
before는 K→K−1, after는 K+1→K 사건에서 이 배치를 쓰는 RG 조합 a:b의 목록이다.
W는 제5판의 회피 사건, X는 제5판에서 판정하지 못한 사건 중 후속 검산으로 찾은 증인이다.
증인은 군 수와 비적합 쌍의 총수를 기본 배치와 대조한다. 전역 하한은 prove가 담당한다.
"""
from functools import lru_cache

import numpy as np

from .data import CERTIFICATES, GROUPS, IDS, PAIR_LEVEL, minimum, table
from .graph import graph


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _verify(rows, prefix, count):
    _require(len(set(IDS)) == len(IDS) == len(GROUPS) == 767, "기록 순서 또는 수")
    i, j = np.nonzero(np.triu(graph(), 1))
    _require(len(i) == 100662, "기준 판정의 비적합 쌍 수")
    before, after, partitions = {}, {}, set()

    @lru_cache(maxsize=None)
    def base(k):
        labels = minimum(k)
        _require(len(set(labels)) == k, f"기본 배치의 군 수 {k}")
        return int(np.count_nonzero(labels[i] == labels[j]))

    @lru_cache(maxsize=None)
    def members(a):
        return np.array([a in g for g in GROUPS])

    @lru_cache(maxsize=None)
    def edges(a, b):
        _require(a <= b and PAIR_LEVEL.get((a, b)) == 2, f"비적합 RG 조합이 아닙니다 {a}:{b}")
        # 한 기록이 양쪽 RG를 다 가지더라도 비순서쌍을 한 번만 센다.
        x, y = members(a), members(b)
        mask = (x[i] & y[j]) | (y[i] & x[j])
        return i[mask], j[mask]

    def residual(labels, a, b):
        u, v = edges(a, b)
        return int(np.count_nonzero(labels[u] == labels[v]))

    for n, row in enumerate(rows, 1):
        wid, k = row["id"], int(row["k"])
        _require(wid == f"{prefix}{n:04d}" and 1 <= k <= 49, f"증인 번호 또는 군 수 {n}")
        labels = np.array([int(v) for v in row["groups"].split(";")])
        _require(len(labels) == len(IDS) and list(dict.fromkeys(labels)) == list(range(1, k + 1)),
                 f"{wid}의 기록 수 또는 군 번호")
        _require(np.count_nonzero(labels[i] == labels[j]) == base(k), f"{wid}의 비적합 쌍 총수")
        signature = bytes(labels.tolist())
        _require(signature not in partitions, f"{wid}의 배치 중복")
        partitions.add(signature)
        _require(row["before"] or row["after"], f"{wid}의 대상 사건 없음")
        for column, high, dest in (("before", k, before), ("after", k + 1, after)):
            if row[column]:
                for pair in row[column].split(";"):
                    a, b = map(int, pair.split(":"))
                    key = high, a, b
                    _require(2 <= high <= 49 and key not in dest, f"사건 범위 또는 중복 {key}")
                    dest[key] = residual(labels, a, b), wid

    _require(before.keys() == after.keys() and len(before) == count, f"전후 증인이 짝을 이루는 {count}건이 필요합니다")
    result = {}
    for key in sorted(before):
        k, a, b = key
        x, src = before[key]
        y, dst = after[key]
        _require(residual(minimum(k), a, b) > residual(minimum(k - 1), a, b), f"기본 배치에서 감소하지 않음 {key}")
        _require(x <= y, f"배치를 바꾸어도 증인에서 감소함 {key}")
        result[key] = {"before": x, "after": y, "before_id": src, "after_id": dst}
    return result


def _rows(prefix):
    rows = table(CERTIFICATES / "rg48_witnesses.csv")
    _require(all(r["id"].startswith(("W", "X")) and set(r) == {"id", "k", "before", "after", "groups"}
                 for r in rows), "증인 표의 형식")
    return [r for r in rows if r["id"].startswith(prefix)]


def check():
    """제5판 836건의 (상위 K, 작은 RG, 큰 RG)별 잔류 쌍 수와 전후 배치 번호를 반환한다."""
    return _verify(_rows("W"), "W", 836)


def check_extra():
    """후속 검산의 회피 증인만 반환한다. 제5판에 포함된 사건은 check()에서 따로 확인한다."""
    return _verify(_rows("X"), "X", 14)
