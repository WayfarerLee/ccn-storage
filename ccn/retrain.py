"""저장된 특징과 규칙에서 모형을 다시 학습하여 저장된 예측과 견준다(scikit-learn 필요).

1. 구조가 비슷한 물질(지문의 겹침 비율 0.70 이상)과 같은 물질을 한 덩어리로 묶고, 큰 덩어리부터 가장 작은 묶음에 넣어 다섯 묶음을 만든다.
2. 묶음마다 나머지 네 묶음으로 랜덤 포리스트를 학습한다. 기본은 앞 2,208개, 확장은 2,614개 특징을 쓴다.
3. 문턱 조정 모형은 안쪽 묶음 하나로 그룹마다 문턱을 고른다.
논문의 예측은 scikit-learn 1.8.0으로 만들었다. 다른 판에서는 일부 물질의 예측이 달라질 수 있으므로 같은 정도를 숫자로 적는다.
"""
import time
import numpy as np
from .data import DATA, table
from .prediction import GENERAL, SEEDS, cards, grade, _matrix

BASE = 2208                                                          # 지문 2,048 + 규칙 68 + 원자와 결합 92


def features():
    z = np.load(DATA / "prediction" / "features.npz")
    return np.hstack([np.unpackbits(z["fingerprint"], axis=1).astype(np.float32), z["other"]])


def split(x, identity):
    """다섯 묶음을 다시 만든다."""
    n, bits = len(x), x[:, :2048].astype(np.int32)
    both = bits @ bits.T
    size = bits.sum(1)
    near = 100 * both >= 70 * (size[:, None] + size[None, :] - both)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(i, j):
        a, b = find(i), find(j)
        parent[max(a, b)] = min(a, b)
    first = {}
    for i, g in enumerate(identity):
        join(i, first.setdefault(g, i))
    for i, j in zip(*np.nonzero(np.triu(near, 1))):
        join(int(i), int(j))
    blocks = {}
    for i in range(n):
        blocks.setdefault(find(i), []).append(i)
    fold, count = np.zeros(n, int), np.zeros(5, int)
    for b in sorted(blocks.values(), key=lambda b: (-len(b), b[0])):
        k = int(count.argmin())
        fold[b] = k
        count[k] += len(b)
    return fold, np.array([find(i) for i in range(n)])


def fit(x, y, train, test, seed, workers):
    from sklearn.ensemble import RandomForestClassifier
    m = RandomForestClassifier(n_estimators=256, max_features="sqrt", min_samples_leaf=1, class_weight="balanced_subsample", random_state=seed, n_jobs=workers)
    m.fit(x[train], y[train])
    return np.array([p[:, list(c).index(1)] if 1 in c else np.zeros(int(test.sum())) for p, c in zip(m.predict_proba(x[test]), m.classes_)]).T


def found(predicted, truth, fold):
    """탐지한 비적합 쌍"""
    n = 0
    for f in range(5):
        ix = np.flatnonzero(fold == f)
        n += int((np.triu(grade(truth[ix], truth[ix]) == 2, 1) & (grade(predicted[ix], predicted[ix]) == 2)).sum())
    return n


def main(say, seed, workers, strict=False):
    import sklearn
    if strict and seed not in SEEDS:
        say("이 난수에 대응하는 저장 예측이 없습니다.")
        return 1
    start, x, rows = time.time(), features(), table(DATA / "prediction" / "cards.csv")
    y, fold, cluster, _ = cards()
    again = split(x, [r["identity_group"] for r in rows])
    if not (np.array_equal(again[0], fold) and np.array_equal(again[1], cluster)):
        say("다섯 묶음이 저장된 것과 다릅니다.")
        return 1
    rules = _matrix(rows, "rules")
    if not np.array_equal(x[:, 2048:2048 + len(GENERAL)] > 0, rules):
        say("특징에 든 규칙 예측이 저장된 것과 다릅니다.")
        return 1
    say(f"다섯 묶음을 다시 만들어 저장된 것과 같음을 확인했습니다. scikit-learn {sklearn.__version__}")
    result = {}
    for name, width in (("기본", BASE), ("확장", x.shape[1])):
        p = np.zeros(y.shape)
        for f in range(5):
            p[fold == f] = fit(x[:, :width], y, fold != f, fold == f, seed, workers)
            say(f"  랜덤 포리스트({name}) 묶음 {f + 1}/5  {time.time() - start:.0f}초")
        result[name] = p
    compare = [(f"랜덤 포리스트({n})", result[n] >= .5, f"rf_{c}_{seed}") for n, c in (("기본", "base"), ("확장", "extended"))] if seed in SEEDS else []
    if seed == SEEDS[0]:
        tuned, choice = np.zeros(y.shape, bool), np.array([.9, .75, .5, .25, .1])
        for f in range(5):
            inner = (f + 1) % 5
            p = fit(x, y, (fold != f) & (fold != inner), fold == inner, seed, workers)[None] >= choice[:, None, None]
            t = y[fold == inner]
            score = 2 * (p & t).sum(1) / np.maximum(1, p.sum(1) + t.sum(0))
            best = choice[score.argmax(0)]
            best[t.sum(0) == 0] = .5
            tuned[fold == f] = (result["확장"][fold == f] >= best) | rules[fold == f]
            say(f"  문턱 조정 묶음 {f + 1}/5  {time.time() - start:.0f}초")
        compare.append(("문턱 조정 모형", tuned, "tuned"))
    for name, new, column in compare:
        old = _matrix(rows, column)
        a, b = new | rules, old | rules                              # 논문의 결합 모형은 규칙과 합친 것이다
        say(f"{name}: 예측이 같은 물질 {int((new == old).all(1).sum()):,}/{len(y):,}, 규칙과 합쳤을 때 그룹이 모두 일치 {int((a == y).all(1).sum()):,} (저장 {int((b == y).all(1).sum()):,}), "
            f"탐지한 비적합 쌍 {found(a, y, fold):,} (저장 {found(b, y, fold):,})")
    if not compare:
        say(f"저장된 예측이 없는 난수입니다. 결합 모형: 그룹이 모두 일치 {[int(((result[n] >= .5) | rules == y).all(1).sum()) for n in result]}")
    exact = bool(compare) and all(np.array_equal(new, _matrix(rows, column)) for _, new, column in compare)
    if not exact:
        say("저장된 예측과 완전히 일치하지 않거나 비교 대상이 없습니다.")
    else:
        say("이 난수에 대응하는 저장 예측과 모두 일치합니다.")
    return 1 if strict and not exact else 0
