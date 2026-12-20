"""모의 재고 25개: 열두 건을 세 군으로 나눌 때 예측 모형과 확인 순서가 남기는 비적합 쌍.

묶음마다 앞에서부터 열두 건씩 다섯 개를 잘라 재고로 쓴다. 배치는 현재 아는 정보에서 점수의 합이 가장 작은 첫 배치이며,
점수는 비적합 68, 정하지 못함 67, 나머지 0이다. 세 군으로 나누는 86,526가지를 모두 본다.
확인 순서는 아직 확인하지 않은 물질의 실제 그룹을 쓰지 않고 정한다.
"""
import itertools
import os
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
from .data import PAIR_HAZARDS
from .prediction import GENERAL, UNKNOWN, cards, grade

N, FULL = 12, 1 << 12
A, B = np.triu_indices(N, 1)
MODELS = ["작용기 규칙", "결합 모형(기본)", "결합 모형(확장)", "문턱 조정 모형"]
ORDERS = ["빈칸과 불일치", "예측의 엇갈림", "비적합 상대 수", "등급이 바뀔 쌍", "경고가 바뀔 쌍", "배치에 미칠 영향"]
HIDDEN = (12, 8, 6, 4, 2)                                            # 예측값으로 채운 물질의 수


def partitions():
    """열두 건을 빈 군 없이 세 군으로 나누는 모든 방법(사전 순서)"""
    v, top = np.zeros((1, N), np.uint8), np.zeros(1, np.uint8)
    for i in range(1, N):
        a, k, m = np.repeat(v, 3, 0), np.tile(np.arange(3, dtype=np.uint8), len(v)), np.repeat(top, 3)
        ok = k <= m + 1
        v, k, m = a[ok], k[ok], m[ok]
        v[:, i] = k
        top = np.maximum(m, k)
    return v[top == 2]


def hazard_bits():
    kinds = sorted(set().union(*PAIR_HAZARDS.values()) - {"NR"})
    return np.array([[sum(1 << kinds.index(h) for h in PAIR_HAZARDS[a, b] if h != "NR") for b in GENERAL] for a in GENERAL], np.int64), len(kinds)


def one(case):
    """재고 하나의 결과. known의 비트는 확인한 물질을 뜻하며 4,096가지 상태를 모두 계산한다."""
    truth, fold, _, models = cards()
    ids = np.flatnonzero(fold == case // 5)[N * (case % 5):][:N]
    y, m = truth[ids], [models[x][ids] for x in MODELS]
    parts = partitions()
    same = (parts[:, A] == parts[:, B]).astype(np.float32)
    real = grade(y, y)[A, B]
    loss = np.rint(same @ (real == 2).astype(np.float32)).astype(int)
    known = np.arange(FULL)[:, None] >> np.arange(N) & 1
    hidden = N - known.sum(1)

    def state(p):
        """상태마다 66쌍의 등급: 확인한 물질은 실제 그룹, 나머지는 예측 그룹"""
        both = np.vstack([p, y])
        g = grade(both, both)
        return g[A + N * known[:, A], B + N * known[:, B]]

    def weight(g):
        return np.where(g == UNKNOWN, 67, np.where(g == 2, 68, 0)).astype(np.float32)

    def best(w):
        """점수표마다 (가장 작은 값을 주는 첫 배치, 그 값)"""
        u, back = np.unique(w, axis=0, return_inverse=True)
        arg, value = np.zeros(len(u), int), np.zeros(len(u), int)
        for i in range(0, len(u), 256):
            s = u[i:i + 256] @ same.T
            arg[i:i + 256], value[i:i + 256] = s.argmin(1), np.rint(s.min(1))
        return arg[back.ravel()], value[back.ravel()]
    out = {"incompatible": int((real == 2).sum()), "optimum": int(loss.min()), "models": {}, "orders": {}}
    for name, p in zip(MODELS, m):
        g = state(p)[0]
        row = np.stack([g, np.where(real == 2, 2, g),                # 그대로, 누락한 비적합 쌍만 바로잡음,
                        np.where((real != 2) & (g == 2), real, g)])  # 잘못 비적합으로 예측한 쌍만 바로잡음
        kept = loss[best(weight(row))[0]]
        out["models"][name] = dict(missed=int(((real == 2) & (g != 2)).sum()), false=int(((real != 2) & (g == 2)).sum()), left=[int(x) for x in kept])
    g = state(m[2])
    arg, _ = best(weight(g))
    left = loss[arg]
    start = np.flatnonzero(np.isin(hidden, HIDDEN))
    rank = np.full((FULL, len(ORDERS), N), -np.inf)
    both, every = np.vstack([m[2], y]), np.vstack(m)
    level = grade(every, both)
    bits, kinds = hazard_bits()
    warn = np.array([[np.bitwise_or.reduce(bits[np.ix_(p, q)], axis=None) if p.any() and q.any() else -1 for q in both] for p in every])
    jobs, sheets = [], []
    for a in range(N):
        other = np.array([i for i in range(N) if i != a])
        pos = [int(np.flatnonzero((A == min(a, i)) & (B == max(a, i)))[0]) for i in other]
        st = start[known[start, a] == 0]
        empty = not m[2][a].any()
        rank[st, 0, a] = 2 * empty + (m[1][a] != m[2][a]).any()
        rank[st, 1, a] = 2 * empty + np.mean([(p[a] ^ q[a]).sum() / max(1, (p[a] | q[a]).sum()) for p, q in itertools.combinations(m, 2)])
        rank[st, 2, a] = (g[st][:, pos] == 2).sum(1)
        column = other + N * known[st][:, other]
        swap = np.stack([level[a + N * h][column] for h in range(4)])    # a의 그룹을 네 모형의 예측으로 바꾸어 본 등급
        rank[st, 3, a] = (swap.max(0) != swap.min(0)).sum(1)
        w = np.stack([warn[a + N * h][column] for h in range(4)])
        ok = w >= 0
        union, common = np.bitwise_or.reduce(np.where(ok, w, 0), 0), np.bitwise_and.reduce(np.where(ok, w, (1 << kinds) - 1), 0)
        rank[st, 4, a] = (np.where(ok.any(0), np.bitwise_count(union & ~common), 0) + (ok.any(0) & ~ok.all(0))).sum(1)
        rank[st, 5, a] = 0
        for h in (0, 1, 3):                                          # 예측을 바꾸었을 때 배치를 다시 고르면 줄어드는 점수
            z = weight(g[st])
            z[:, pos] = weight(swap[h])
            sheets.append(z)
            jobs.append((a, st, (z * same[arg[st]]).sum(1)))
    value, i = best(np.vstack(sheets))[1], 0
    for a, st, now in jobs:
        rank[st, 5, a] += (now - value[i:i + len(st)]) / 268
        i += len(st)
    order = np.argsort(-rank, axis=2, kind="stable")                 # 점수가 같으면 앞에 있는 물질부터
    bit = 1 << np.arange(N)
    for h in HIDDEN:
        s0 = start[hidden[start] == h]
        rest = np.array([np.flatnonzero(known[x] == 0) for x in s0])
        for b in range(min(h, 6) + 1):
            every_way = np.stack([s0 + (bit[rest[:, list(q)]].sum(1) if b else 0) for q in itertools.combinations(range(h), b)])
            v = left[every_way]
            out["orders"][h, b, "무작위"], out["orders"][h, b, "가장 좋은 선택"] = v.mean(), v.min(0).mean()
            for k, name in enumerate(ORDERS):
                out["orders"][h, b, name] = left[s0 + (bit[order[s0, k, :b]].sum(1) if b else 0)].mean()
    return out


@lru_cache(maxsize=None)
def cases():
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ.setdefault(k, "2")
    with ProcessPoolExecutor(min(8, max(1, (os.cpu_count() or 2) // 2))) as pool:
        return list(pool.map(one, range(25)))


def total(hidden, checked, order):
    return sum(c["orders"][hidden, checked, order] for c in cases())
