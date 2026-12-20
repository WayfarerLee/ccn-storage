"""격리에 필요한 칸.

개별 격리: 비적합 쌍이 남지 않도록 기록을 하나씩 새 칸으로 옮긴다. 옮기지 않는 기록은 서로 비적합하지 않아야 하므로
          필요한 칸 = 비적합 상대가 있는 기록 - (서로 비적합하지 않은 가장 큰 묶음) 이다.
묶음 격리: 서로 비적합하지 않은 기록은 한 칸에 함께 둔다. 필요한 칸 = (군 안을 비적합 쌍 없이 나누는 최소 칸) - 1 이다.

independent()와 colors()는 빠짐없는 분기 탐색이며 정수만 쓴다. curve()만 scipy의 정수계획(HiGHS)을 쓴다.
"""
import sys
import numpy as np
from .graph import classes

sys.setrecursionlimit(20000)


def blocks_of(e, labels):
    labels = np.asarray(labels)
    for g in sorted(set(labels.tolist())):
        v = np.flatnonzero(labels == g)
        yield g, v, e[np.ix_(v, v)]


def independent(b, weight):
    """서로 비적합하지 않은 기록의 묶음 가운데 값의 합이 가장 큰 것: (합, 기록 번호)"""
    cls = [c for c in classes(b) if b[c[0]].any()]
    w = [sum(int(weight[i]) for i in c) for c in cls]
    order = sorted(range(len(cls)), key=lambda k: -w[k])
    link = [sum(1 << j for j in range(len(cls)) if b[cls[i][0], cls[j][0]]) for i in range(len(cls))]
    best, pick = -1, []

    def bound(rest):
        """남은 부류를 서로 모두 비적합한 묶음으로 나누면 묶음마다 하나씩만 고를 수 있다."""
        total = 0
        while rest:
            clique, left = link[rest[0]], []
            total += w[rest[0]]
            for k in rest[1:]:
                if clique >> k & 1:
                    clique &= link[k]
                else:
                    left.append(k)
            rest = left
        return total

    def visit(chosen, value, rest):
        nonlocal best, pick
        if value > best:
            best, pick = value, chosen
        while rest and value + bound(rest) > best:
            k = rest[0]
            rest = rest[1:]
            visit(chosen + [k], value + w[k], [j for j in rest if not link[k] >> j & 1])
    visit([], 0, order)
    chosen = sorted(i for k in pick for i in cls[k])
    if b[np.ix_(chosen, chosen)].any():
        raise AssertionError
    return best, chosen


def single_cells(b):
    """개별 격리에 필요한 칸"""
    active = int(b.any(1).sum())
    return active - independent(b, np.ones(len(b), int))[0] if active else 0


def clique(q):
    """서로 모두 비적합한 큰 묶음(하한으로만 쓰므로 가장 크지 않아도 된다)"""
    best = []
    for s in range(len(q)):
        c, left = [s], q[s].copy()
        while left.any():
            i = np.flatnonzero(left)
            k = int(i[np.argmax(q[np.ix_(i, i)].sum(1))])
            c.append(k)
            left &= q[k]
        best = max(best, c, key=len)
    return best


def colorable(q, k, start):
    """k칸으로 나눌 수 있는가. 쓸 수 있는 칸이 가장 적은 기록부터 빠짐없이 나누어 본다."""
    n, color = len(q), [-1] * len(q)
    near = [np.flatnonzero(r).tolist() for r in q]
    used = [[0] * k for _ in range(n)]

    def put(v, c, d):
        color[v] = c if d > 0 else -1
        for u in near[v]:
            used[u][c] += d
    for c, v in enumerate(start):
        put(v, c, 1)

    def visit(left, top):
        if not left:
            return True
        v = max(left, key=lambda i: (sum(x > 0 for x in used[i]), len(near[i])))
        for c in range(min(k, top + 1)):
            if not used[v][c]:
                put(v, c, 1)
                if visit(left - {v}, max(top, c + 1)):
                    return True
                put(v, c, -1)
        return False
    return visit(frozenset(range(n)) - set(start), len(start))


def colors(b):
    """비적합 쌍 없이 나누는 데 필요한 최소 칸"""
    if not b.any():
        return 1
    first = [c[0] for c in classes(b)]
    q = b[np.ix_(first, first)]
    while True:                                                      # 비적합 상대가 다른 기록의 일부뿐이면 그 기록의 칸에 함께 둘 수 있다
        m = q.astype(np.int32)
        miss = m @ (1 - m)                                           # miss[i, j] = i의 상대이면서 j의 상대가 아닌 기록의 수
        np.fill_diagonal(miss, 1)
        drop = np.flatnonzero((miss == 0).any(1))
        if not len(drop):
            break
        keep = [i for i in range(len(q)) if i != drop[0]]
        q = q[np.ix_(keep, keep)]
    c = clique(q)
    k = len(c)
    while not colorable(q, k, c):
        k += 1
    return k


def needs(e, labels, single=True):
    """(개별 격리의 추가 칸, 묶음 격리 후의 구획 수)"""
    t = total = 0
    for _, _, b in blocks_of(e, labels):
        total += colors(b)
        if single:
            t += single_cells(b)
    return t, total


def left_after(b, cells):
    """한 군에 비적합 쌍이 없는 칸 cells개를 더할 때 남는 비적합 쌍의 최솟값(정수계획)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_matrix
    total = int(b.sum()) // 2
    if not cells or not total:
        return total
    cls = [c for c in classes(b) if b[c[0]].any()]
    q = b[np.ix_([c[0] for c in cls], [c[0] for c in cls])]
    m, edges = len(cls), [(i, j) for i in range(len(cls)) for j in range(i + 1, len(cls)) if q[i, j]]
    rows, upper, uncovered = [], [], set(edges)
    for i in range(m):                                               # 부류는 많아야 한 칸으로 옮긴다
        rows.append([(i * cells + c, 1) for c in range(cells)])
        upper.append(1)
    for i, j in edges:                                               # 새 칸에는 서로 비적합한 부류를 함께 두지 않는다
        if (i, j) not in uncovered:
            continue
        c, left = [i, j], q[i] & q[j]
        while left.any():
            k = int(np.flatnonzero(left)[0])
            c.append(k)
            left = left & q[k]
        uncovered -= {(min(x, y), max(x, y)) for x in c for y in c if x != y}
        for s in range(cells):
            rows.append([(x * cells + s, 1) for x in c])
            upper.append(1)
    for k, (i, j) in enumerate(edges):                               # 둘 다 남으면 그 쌍이 남는다
        rows.append([(m * cells + k, -1)] + [(x * cells + s, -1) for x in (i, j) for s in range(cells)])
        upper.append(-1)
    r, c, v = zip(*((a, j, x) for a, row in enumerate(rows) for j, x in row))
    cost = [0] * (m * cells) + [len(cls[i]) * len(cls[j]) for i, j in edges]
    z = milp(cost, constraints=LinearConstraint(coo_matrix((v, (r, c)), (len(rows), len(cost))).tocsr(), -np.inf, upper), bounds=Bounds(0, 1),
             integrality=[1] * (m * cells) + [0] * len(edges), options=dict(mip_rel_gap=0))
    if z.status:
        raise RuntimeError(z.message)
    labels = np.zeros(len(b), int)                                   # 답의 배치를 정수로 다시 센다
    for i in range(m):
        for s in range(cells):
            if z.x[i * cells + s] > .5:
                labels[cls[i]] = s + 1
    same = labels[:, None] == labels[None, :]
    if (b & same & (labels > 0)).any() or int((b & same).sum()) // 2 != round(z.fun):
        raise AssertionError
    return round(z.fun)


def curve(e, labels, most):
    """추가 칸 0~most개를 군들에 나누어 줄 때 남는 비적합 쌍의 최솟값"""
    best = [0] * (most + 1)
    for _, _, b in blocks_of(e, labels):
        v = [int(b.sum()) // 2]
        while v[-1] and len(v) <= most:
            v.append(left_after(b, len(v)))
        best = [min(best[t - j] + v[min(j, len(v) - 1)] for j in range(t + 1)) for t in range(most + 1)]
    return best
