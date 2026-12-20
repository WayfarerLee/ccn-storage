"""예측한 그룹으로 정한 쌍의 등급. 저장된 예측(data/prediction/cards.csv)을 공식 그룹과 대조한다. 모형을 다시 학습하지는 않는다."""
from functools import lru_cache
import numpy as np
from .data import DATA, GROUP_NAME, PAIR_LEVEL, numbers, table

GENERAL = sorted(GROUP_NAME)                                         # 일반 반응성 그룹 68종
UNKNOWN = 3                                                          # 그룹을 하나도 예측하지 못하여 등급을 정하지 못함
_LEVEL = np.array([[PAIR_LEVEL[a, b] for b in GENERAL] for a in GENERAL])
SEEDS = (20261103, 20261104, 20261105)


def _matrix(rows, column):
    ix = {g: i for i, g in enumerate(GENERAL)}
    m = np.zeros((len(rows), len(GENERAL)), bool)
    for i, r in enumerate(rows):
        m[i, [ix[g] for g in numbers(r[column])]] = True
    return m


@lru_cache(maxsize=None)
def cards():
    """(공식 그룹, 묶음 번호, 구조 덩어리, {모형: 예측})"""
    rows = table(DATA / "prediction" / "cards.csv")
    rules = _matrix(rows, "rules")
    models = {"작용기 규칙": rules, "랜덤 포리스트(기본)": _matrix(rows, f"rf_base_{SEEDS[0]}"), "랜덤 포리스트(확장)": _matrix(rows, f"rf_extended_{SEEDS[0]}")}
    models["결합 모형(기본)"] = rules | models["랜덤 포리스트(기본)"]
    models["결합 모형(확장)"] = rules | models["랜덤 포리스트(확장)"]
    models["문턱 조정 모형"] = _matrix(rows, "tuned")
    return _matrix(rows, "groups"), np.array([int(r["fold"]) for r in rows]), np.array([int(r["cluster"]) for r in rows]), models


def grade(a, b):
    """두 그룹 표 사이의 등급: 0 적합, 1 주의, 2 비적합, 3 정하지 못함"""
    x, y = a.astype(np.float32), b.astype(np.float32)
    g = (x @ (_LEVEL >= 1).astype(np.float32) @ y.T > 0).astype(np.int8)
    g[x @ (_LEVEL == 2).astype(np.float32) @ y.T > 0] = 2
    g[~a.any(1)] = UNKNOWN
    g[:, ~b.any(1)] = UNKNOWN
    return g


@lru_cache(maxsize=None)
def results():
    """모형마다 센 값. 쌍은 같은 묶음 안에서만 센다."""
    truth, fold, _, models = cards()
    out, pairs, bad = {m: np.zeros(9, np.int64) for m in models}, 0, 0
    for f in range(5):
        ix = np.flatnonzero(fold == f)
        up = np.triu_indices(len(ix), 1)
        full = grade(truth[ix], truth[ix])
        real = full[up] == 2
        pairs, bad = pairs + len(real), bad + int(real.sum())
        for m, p in models.items():
            g = grade(p[ix], p[ix])[up]
            one = grade(p[ix], truth[ix])                            # 한 물질만 예측값을 쓴 경우(방향이 둘이므로 대각선 밖 전체)
            wrong = (full == 2) & ~np.eye(len(ix), dtype=bool)
            out[m] += [(real & (g == 2)).sum(), (real & (g < 2)).sum(), (real & (g == UNKNOWN)).sum(), (~real & (g == 2)).sum(), (real & (g == 0)).sum(), (real & (g == 1)).sum(),
                       (wrong & (one == 2)).sum(), (wrong & (one < 2)).sum(), (wrong & (one == UNKNOWN)).sum()]
    names = ("found", "lower", "unknown", "false", "as_compatible", "as_caution", "one_found", "one_lower", "one_unknown")
    single = truth.sum(1) == 1
    return pairs, bad, {m: dict(zip(names, map(int, v)), predicted=int(models[m].any(1).sum()), exact=int((models[m] == truth).all(1).sum()),
                                exact_single=int((models[m] == truth).all(1)[single].sum()), exact_multi=int((models[m] == truth).all(1)[~single].sum())) for m, v in out.items()}


def seeds():
    """학습의 난수마다 (그룹이 모두 일치한 물질의 차, 탐지한 비적합 쌍의 차): 결합 모형 확장 - 기본"""
    rows = table(DATA / "prediction" / "cards.csv")
    truth, fold, _, models = cards()
    out = {}
    for s in SEEDS:
        a, b = (models["작용기 규칙"] | _matrix(rows, f"rf_{k}_{s}") for k in ("base", "extended"))
        n = 0
        for f in range(5):
            ix = np.flatnonzero(fold == f)
            t = np.triu(grade(truth[ix], truth[ix]) == 2, 1)
            n += int((t & (grade(b[ix], b[ix]) == 2)).sum()) - int((t & (grade(a[ix], a[ix]) == 2)).sum())
        out[s] = int((b == truth).all(1).sum()) - int((a == truth).all(1).sum()), n
    return out
