"""처음의 비적합 쌍을 가장 적게 하는 것과 48구획으로 끝내는 것이 함께 이루어질 수 없음을 보이는 하한.

48구획으로 끝나면 서로 모두 비적합한 48건이 구획마다 하나씩 들어가므로, 구획을 그 기록의 이름으로 부를 수 있다.
다른 기록은 이름이 된 기록과 비적합하면 그 구획에 들어갈 수 없다. 이렇게 지워 가면 많은 기록의 구획이 정해진다.
남는 선택은 T0025와 T0089의 자리로 나누어 본다. 갈래마다 구획과 일부 기록에 값을 붙여, 어떤 처음 군에서도
(값의 합) - (군 안의 비적합 쌍) <= limit 임을 확인하면  비적합 쌍 >= (값의 합) - K x limit 이다.
"""
from functools import lru_cache
import numpy as np
from .data import CERTIFICATES, IDS, POSITION, read_json
from .graph import graph, is_clique


def largest(price, cost):
    """(값의 합 - 비적합 쌍)의 최댓값. 빠짐없는 분기 탐색."""
    best = 0

    def bound(left):
        left, total = sorted(left, key=lambda q: -q[1]), 0
        while left:
            together, rest = [], []
            for q in left:
                (together if all(cost[q[0]][z[0]] for z in together) else rest).append(q)
            s = top = 0
            for k, q in enumerate(together):                         # 서로 비적합한 k+1번째는 앞의 k개와 쌍을 이룬다
                s += q[1] - k
                top = max(top, s)
            total, left = total + top, rest
        return total

    def visit(left, value):
        nonlocal best
        best = max(best, value)
        if left and value + bound(left) > best:
            i, p = max(left, key=lambda q: q[1])
            rest = [q for q in left if q[0] != i]
            visit([(j, w - cost[i][j]) for j, w in rest if w > cost[i][j]], value + p)
            visit(rest, value)
    visit(list(enumerate(price)), 0)
    return best


@lru_cache(maxsize=None)
def leaves():
    """(갈래마다의 구획 후보, 이름이 된 48건)"""
    e, n = graph(), len(IDS)
    names = [POSITION[t] for t in read_json(CERTIFICATES / "conflict.json")[0]["compartment_prices"]]
    if len(names) != 48 or not is_clique(e, names):
        raise ValueError("48건이 서로 모두 비적합하지 않습니다")
    near = [np.flatnonzero(r).tolist() for r in e]

    def spread(d, todo):
        d = list(d)
        while todo:
            v = todo.pop()
            k = next(iter(d[v]))
            for u in near[v]:
                if k in d[u]:
                    d[u] = d[u] - {k}
                    if not d[u]:
                        return None
                    if len(d[u]) == 1:
                        todo.append(u)
        return d

    def close(d):
        d, again = spread(d, [v for v in range(n) if len(d[v]) == 1]), True
        while d and again:
            again = False
            for v in range(n):
                if 1 < len(d[v]) <= 3:                               # 후보가 셋 이하이면 하나씩 넣어 보고 모순인 것을 지운다
                    ok = {k for k in d[v] if spread([{k} if u == v else x for u, x in enumerate(d)], [v]) is not None}
                    if not ok:
                        return None
                    if ok != d[v]:
                        d[v], again = ok, True
                        if len(ok) == 1:
                            d = spread(d, [v])
                            if d is None:
                                return None
        return d

    def split(d, t):
        v = POSITION[t]
        return {IDS[names[k]]: close([{k} if u == v else x for u, x in enumerate(d)]) for k in sorted(d[v])}
    whole = close([{names.index(v)} if v in names else {k for k, c in enumerate(names) if not e[v, c]} for v in range(n)])
    out = {}
    for a, d in split(whole, "T0025").items():
        if d and a == "T0798":
            out.update({(a, b): x for b, x in split(d, "T0089").items() if x})
        elif d:
            out[a, ] = d
    return out, names


@lru_cache(maxsize=None)
def lines():
    """갈래마다 확인한 (값의 합, 한도)의 목록"""
    e, (found, names), out = graph(), leaves(), {}
    for c in read_json(CERTIFICATES / "conflict.json"):
        d = found[tuple(c["branch"])]
        items = [[v for v in range(len(IDS)) if d[v] == {k}] for k in range(48)]
        price = [c["compartment_prices"][IDS[v]] for v in names]
        placed = {v for s in items for v in s}
        for t, p in c["record_prices"].items():
            if POSITION[t] in placed:
                raise ValueError("한 기록에 값이 두 번 붙었습니다")
            items.append([POSITION[t]])
            price.append(p)
        cost = [[int(e[np.ix_(a, b)].sum()) if i != j else 0 for j, b in enumerate(items)] for i, a in enumerate(items)]
        if largest(price, cost) > c["limit"]:
            raise ValueError("한도를 넘는 군이 있습니다")
        out.setdefault(tuple(c["branch"]), []).append((sum(price), c["limit"]))
    if set(out) != set(found):
        raise ValueError("확인하지 않은 갈래가 있습니다")
    return out


def lower(k):
    """48구획으로 끝나는 배치가 처음 k군일 때 가질 수 있는 비적합 쌍의 하한"""
    return min(max(total - k * limit for total, limit in v) for v in lines().values())
