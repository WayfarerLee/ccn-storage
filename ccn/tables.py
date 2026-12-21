"""논문의 표를 저장소의 자료에서 다시 계산한다.

함수마다 표 하나의 본문 행을 돌려준다. 다시 계산한 칸은 논문에 적힌 모양의 글자로, 설명이나 이름처럼 계산 대상이 아닌 칸은
None으로 둔다. None인 칸은 check.py가 "확인하지 않은 칸"으로 따로 센다.
"""
import re
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from statistics import median
import numpy as np
from . import conflict, inventory, judgments, prediction, warnings32
from .bounds import balanced
from .data import (ALTERNATIVE, CERTIFICATES, DATA, GROUP_NAME, GROUPS, IDS, MATERIALS, OFFICIAL, PAIR_HAZARDS, PAIR_LEVEL, POSITION,
                   allocation, minimum, numbers, read_json, table)
from .graph import base, graph, identical_pairs, inside
from .index import Block, blocks, index, score
from .isolation import blocks_of, colors, curve, independent, needs, single_cells
from .minimum import certificates, every_combination, minimum_groups

TABLES = {}
TIN = ("T0804", "T0829", "T0830")                                    # 유기주석 싸이오에스터 세 건
LEVEL_NAME = ("적합", "주의", "비적합")


def reproduces(number):
    def register(f):
        TABLES[number] = f
        return f
    return register


def require(condition, message):
    if not condition:
        raise ValueError(message)


# 숫자의 모양 ---------------------------------------------------------------------------------------

def whole(x):
    return f"{int(x):,}"


def signed(x):
    return "0" if not x else ("+" if x > 0 else "−") + f"{abs(int(x)):,}"


def fixed(x, digits=2):
    return f"{float(x):,.{digits}f}"


def trimmed(x):
    return f"{float(x):g}"


def or_zero(x):
    return "0" if not x else fixed(x)


def span(v):
    """이어진 군 수를 '22~26' 꼴로 적는다."""
    v = sorted(v)
    require(v == list(range(v[0], v[-1] + 1)), "이어지지 않은 범위입니다")
    return f"{v[0]}~{v[-1]}" if len(v) > 1 else str(v[0])


# 여러 표에 쓰는 값 -----------------------------------------------------------------------------------

@lru_cache(maxsize=None)
def cost(k):
    """기본 배치의 비적합 쌍. 이보다 적을 수 없다는 증명은 bounds.py에 있다."""
    labels = minimum(k)
    require(len(set(labels.tolist())) == k, "군 수가 다릅니다")
    return inside(graph(), labels)


@lru_cache(maxsize=None)
def without35(k):
    """35쌍을 제외한 판정에서 k군의 최솟값을 이루는 배치의 비적합 쌍"""
    labels = allocation("minimum_without35" if 10 <= k <= 47 else "minimum", f"K{k}")
    require(len(set(labels.tolist())) == k, "군 수가 다릅니다")
    return inside(graph("without35"), labels)


@lru_cache(maxsize=None)
def cells(k):
    """기본 배치의 (개별 격리 추가 칸, 묶음 격리 추가 칸, 묶음 격리 후 구획)"""
    single, total = needs(graph(), minimum(k))
    return single, total - k, total


@lru_cache(maxsize=None)
def final48(k):
    """48구획으로 끝나는 배치의 처음 군 번호. 저장된 칸까지 나누면 정말 48구획이고 비적합 쌍이 없는지 확인한다."""
    g, c = allocation("other", f"final48_K{k}"), allocation("other", f"final48_K{k}_cell")
    joint = g * 1000 + c
    require(len(set(joint.tolist())) == 48 and inside(graph(), joint) == 0 and len(set(g.tolist())) == k, "48구획 배치가 아닙니다")
    return g


def compartments(name, labels):
    """판정 name에서 묶음 격리까지 마친 구획 수"""
    return needs(graph(name), labels, single=False)[1]


@lru_cache(maxsize=None)
def pairs_in_groups(k):
    """비적합 쌍이 있는 군마다 (비적합 쌍, 그 쌍에 든 기록 수)"""
    return [(int(b.sum()) // 2, int(b.any(1).sum())) for _, _, b in blocks_of(graph(), minimum(k)) if b.any()]


@lru_cache(maxsize=None)
def eight():
    """23군 기본 배치에서 유기주석 세 건과 메타크릴레이트(T0681)가 함께 있는 군의 여덟 기록"""
    labels = minimum(23)
    v = [IDS[i] for i in np.flatnonzero(labels == labels[POSITION["T0681"]])]
    require(len(v) == 8 and set(TIN) <= set(v), "여덟 기록이 아닙니다")
    return v


def eight_pairs(moved, switched=(), level=2):
    """여덟 건 가운데 moved를 새 칸으로 옮기고 switched를 다른 판정으로 바꾸었을 때 같은 칸에 남는 쌍의 수"""
    g = {t: ALTERNATIVE[t] if t in switched else GROUPS[POSITION[t]] for t in eight()}
    return sum(max(PAIR_LEVEL[x, y] for x in g[a] for y in g[b]) == level for a, b in combinations(eight(), 2) if (a in moved) == (b in moved))


# 1장~3장 --------------------------------------------------------------------------------------------

@lru_cache(maxsize=None)
def scheme_blocks():
    out = defaultdict(list)
    for r in table(DATA / "reference_schemes.csv"):
        out[r["scheme"]].append(Block(*(int(r[c]) for c in ("units", "pairs", "incompatible", "caution"))))
    return out


@reproduces("1.4")
def earlier_study():
    out = []
    for name in ("existing", "noaa_initial", "noaa_merged", "noaa_isolated"):
        b = scheme_blocks()[name]
        s = score(b)
        out.append([None, None, fixed(s["mean"]), fixed(s["maximum"]), whole(s["incompatible"]), whole(s["caution"]), whole(sum(x.records for x in b if x.pairs))])
    return out


@reproduces("2.2")
def six_materials():
    """A, B, C, D는 서로 모두 비적합하고 E, F는 모두와 적합하다. 표의 두 배치가 31가지 가운데 가장 좋은지도 확인한다."""
    def value(parts):
        b = [Block(len(p), len(p) * (len(p) - 1) // 2, sum(x in "ABCD" and y in "ABCD" for x, y in combinations(p, 2)), 0) for p in parts]
        return score(b), b
    ways = [value([[x for i, x in enumerate("ABCDEF") if (m >> i & 1) == s] for s in (1, 0)])[0] for m in range(1, 32)]
    out = []
    for parts, key in ((("ABE", "CDF"), "incompatible"), (("AE", "BCDF"), "mean")):
        s, b = value(parts)
        require(s[key] == min(w[key] for w in ways), "가장 좋은 배치가 아닙니다")
        out.append([None, None, None, whole(s["incompatible"]), " / ".join(or_zero(index(x)) for x in b), fixed(s["mean"])])
    return out


@reproduces("2.5")
def shapes():
    def g(n, pairs):
        m = np.zeros((n, n), bool)
        for a, b in pairs:
            m[a, b] = m[b, a] = True
        return m
    examples = [g(2, [(0, 1)]), g(4, [(0, 1), (0, 2), (0, 3)]), g(4, [(0, 1), (2, 3)]), g(3, [(0, 1), (0, 2), (1, 2)]),
                g(5, [(a, b) for a in (0, 1) for b in (2, 3, 4)])]
    return [[None, whole(m.sum() // 2), whole(single_cells(m)), whole(colors(m) - 1)] for m in examples]


@reproduces("3.3")
def candidates():
    kinds = ("benchmark", "existing_cameo_context_review", "structure_inference")
    c = Counter((r["initial_evidence"], r["evidence"] if r["decision"] == "included" else "excluded") for r in table(DATA / "candidates.csv"))
    body = [[sum(v for (i, _), v in c.items() if i == k)] + [c[k, x] for x in ("official", "definition", "excluded")] for k in kinds]
    return [[None, *map(whole, r)] for r in body + [np.sum(body, 0)]]


EXCLUDED = [("석유·오일·천연물 및 조성 분포",), ("고분자·가변 사슬·혼합 유도체",), ("광물·재료·복합 무기 조성",), ("선택한 원본이 다성분 제품", "원명칭에 명시된 다성분 혼합물"),
            ("이성질체·치환 범위 미지정", "복합 염·착물: 별도 제외 근거 미기록"), ("EVIDENCE_UNRESOLVED_AT_CUTOFF",), ("KNOWN_RG_PROFILE_UNRESOLVED",),
            ("AQUEOUS_FORM_OUT_OF_SCOPE",)]


@reproduces("3.4")
def exclusions():
    n, s = Counter(), Counter()
    for r in table(DATA / "candidates.csv"):
        if r["decision"] == "excluded":
            key = next(i for i, x in enumerate(EXCLUDED) if (r["exclusion_class"] or r["exclusion_reason"]) in x)
            n[key] += 1
            s[key] += int(r["establishments"])
    return [[None, whole(n[i]), whole(s[i]), None] for i in range(8)] + [[None, whole(sum(n.values())), whole(sum(s.values())), None]]


@lru_cache(maxsize=None)
def other_cards():
    """기록마다 같은 CAS 번호로 찾은 카드의 그룹 구성. 번호 자체는 저장소에 없고 짝지은 결과만 있다."""
    out = defaultdict(set)
    for r in table(DATA / "same_cas_cards.csv"):
        out[r["id"]].add(numbers(r["groups"]))
    return out


@reproduces("3.5")
def evidence():
    cards, group = other_cards(), dict(zip(IDS, GROUPS))
    official = [t for t, o in zip(IDS, OFFICIAL) if o]
    definition = [t for t, o in zip(IDS, OFFICIAL) if not o]
    require(all(group[t] in cards.get(t, ()) for t in official), "공식 근거에 같은 구성의 카드가 없습니다")
    none = [t for t in definition if t not in cards]
    same = [t for t in definition if group[t] in cards.get(t, ())]
    n = [len(official), sum(bool(cards[t] - {group[t]}) for t in official), len(definition), len(none), len(same), len(definition) - len(none) - len(same)]
    return [[None, whole(x), None] for x in n]


def with_and(word):
    """받침이 있으면 '과', 없으면 '와'"""
    return word + ("과" if (ord(word[-1]) - 0xAC00) % 28 else "와")


@reproduces("3.6")
def pair_examples():
    out = []
    for a, b in (("T0001", "T0003"), ("T0097", "T0010"), ("T0375", "T0001"), ("T0010", "T0038")):
        c = [(x, y, PAIR_LEVEL[x, y]) for x in sorted(GROUPS[POSITION[a]]) for y in sorted(GROUPS[POSITION[b]])]
        top = int(base()[POSITION[a], POSITION[b]])
        require(top == max(v for *_, v in c), "쌍의 등급이 다릅니다")
        out.append([None, " ".join(f"{with_and(GROUP_NAME[x])} {GROUP_NAME[y]}: {LEVEL_NAME[v]}" for x, y, v in c), LEVEL_NAME[top]])
    return out


def single_changes():
    return [c for c in certificates().values() if c["kind"] == "other card"]


@reproduces("3.7")
def conditions():
    n, cards = len(ALTERNATIVE), single_changes()
    return [[None, None, f"{len(IDS)}건"], [None, None, f"{len(identical_pairs(base()))}쌍"], [None, None, f"{n}건, {2 ** n:,}가지 조합"],
            [None, None, f"{len({t for c in cards for t in c['changes']})}건, {len(cards)}가지 판정"],
            [None, None, f"공식 근거 {sum(OFFICIAL)}건, 정의 근거 {len(IDS) - sum(OFFICIAL)}건"]]


@reproduces("3.9")
def hazard_counts():
    c = Counter(h for (a, b), s in PAIR_HAZARDS.items() if a <= b and PAIR_LEVEL[a, b] == 2 for h in s)
    return [[None, None, whole(c[h])] for h in ("R1", "G", "R3", "F", "T", "E", "C", "R4", "R2", "UR")]


@reproduces("3.11")
def two_bounds():
    (line,) = price_lines("reduced", ("27-31",))
    total, limit = map(float, line)
    return [[str(k), whole(balanced(48, k)), whole(total - limit * k), whole(cost(k))] for k in range(30, 35)]


# 4.1절 최소 군 수 --------------------------------------------------------------------------------------

@reproduces("4.1")
def identical():
    sets = defaultdict(set)
    for i, j in identical_pairs(base()):
        sets[tuple(sorted(GROUPS[i]))] |= {i, j}
    out = sorted(((", ".join(GROUP_NAME[g] for g in k), len(v), len(v) * (len(v) - 1) // 2, k) for k, v in sets.items()), key=lambda r: (-r[2], len(r[3]), r[3]))
    return [[a, whole(b), whole(c), None] for a, b, c, _ in out] + [[None, whole(sum(r[1] for r in out)), whole(sum(r[2] for r in out)), None]]


@reproduces("4.2")
def alternatives():
    rows = []
    for ids in (["T0749"], ["T0060"], ["T0322"], ["T0375"], ["T0425"], ["T0572"], ["T0942"], TIN, ["T0706"], ["T0112", "T0563"]):
        (k, n), = {minimum_groups(f"alternative {t}") for t in ids}  # 한 행에 묶인 기록은 결과가 같아야 한다
        each = "각 " if len(ids) > 1 else ""
        rows.append([None, None, None, each + signed(n - minimum_groups("base")[1]), each + str(k)])
    every_combination()
    return rows


@reproduces("4.3")
def other_judgments():
    names = ["alternative T0749", "T0599 solution card", "T0035 spent oxide card", "T0097 flammable solution card", "T0372 urea solution card", "T0097 and T0372"]
    last, = {minimum_groups(f"T0818 without {g}")[0] for g in (8, 32)}
    require(minimum_groups("T0818 without 31")[0] == 48, "T0818")
    return [[None, None, str(k)] for k in [minimum_groups(n)[0] for n in names] + [last]]


# 4.2절 군 수에 따른 최솟값 ------------------------------------------------------------------------------

@reproduces("4.5")
def minima():
    total, out = int(graph().sum()) // 2, []
    for k in (48, 40, 32, 31, 26, 23, 20, 16, 12, 8, 5, 4, 3, 2, 1):
        share = Fraction(100 * cost(k), total)
        out.append([str(k), whole(cost(k)), whole(cost(k) - cost(k + 1)), (trimmed(share) if share in (0, 100) else fixed(share)) + "%", whole(without35(k))])
    return out


@reproduces("4.6")
def search_methods():
    """저장된 2,400회 실행의 마지막 배치를 모두 원자료로 다시 채점한다. 실행 자체는 다시 하지 않는다."""
    cls = [[POSITION[t] for t in r["members"].split(";")] for r in table(DATA / "search_classes.csv")]
    require(sorted(i for c in cls for i in c) == list(range(len(IDS))), "부류가 기록 전체를 나누지 않습니다")
    digit = {x: i for i, x in enumerate("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijkl")}
    size, first = np.array([len(c) for c in cls]), [c[0] for c in cls]
    require(all((graph()[c] == graph()[c[0]]).all() for c in cls), "부류 안의 기록은 비적합 상대가 같아야 합니다")
    weight = graph()[np.ix_(first, first)] * np.outer(size, size)
    runs = defaultdict(list)
    for r in table(DATA / "search_runs.csv"):
        k, labels = int(r["groups"]), np.array([digit[x] for x in r["assignment"]])
        value = int(weight[labels[:, None] == labels[None, :]].sum()) // 2
        require(value == int(r["incompatible"]) and len(set(labels.tolist())) == k and value >= cost(k), "저장된 실행의 값이 배치와 다릅니다")
        runs[r["method"], r["budget"]].append(value - cost(k))
    out = []
    for m in ("SA", "TA", "TS", "ILS", "GLS"):
        row = [None]
        for b in ("proposals_65536", "time_30ms"):
            v = runs[m, b]
            require(len(v) == 240, "실행이 240회가 아닙니다")
            row += [whole(v.count(0)), trimmed(median(v))]
        out.append(row)
    return out


@reproduces("4.7")
def shapes_left():
    out = []
    for k in (40, 32, 31, 27, 26, 23, 20, 16, 12, 8, 5, 3):
        g = pairs_in_groups(k)
        top = max(n for n, _ in g)
        out.append([str(k), whole(cost(k)), whole(len(g)), whole(sum(n == 1 for n, _ in g)), whole(sum(r for _, r in g)), f"{top:,} ({percent(top, cost(k))}%)"])
    return out


def percent(a, b):
    """소수 첫째 자리까지, 반은 올려 적는다."""
    return f"{int(Fraction(1000 * a, b) + Fraction(1, 2)) / 10:.1f}"


@reproduces("4.8")
def decreases():
    """사건별 증인과 경계를 대조한다. M/A 전제의 재증명은 ccn.edition5에서 실행한다."""
    from .rg48 import audit
    events = audit()
    counts = Counter(r["v5"] for r in events)
    return [[None, whole(n), None] for n in [counts["F"], counts["W"], counts["U"], len(events)]]


@reproduces("4.9")
def warnings():
    require(warnings32.exchangeable() == 496, "32건의 모든 쌍을 확인하지 못했습니다")
    require(warnings32.core() == warnings32.forced(), "공통 기록이 다릅니다")
    return [[None, *map(str, warnings32.table()[h])] for h in warnings32.CODES]


# 4.3절 격리 -------------------------------------------------------------------------------------------

@reproduces("4.10")
def same_minimum():
    out = []
    for k in (17, 15):
        for labels in (minimum(k), allocation("other", f"robust_K{k}")):
            a, b = needs(graph(), labels)
            out.append([str(k), whole(inside(graph(), labels)), None, str(a), str(b - k)])
    return out


@reproduces("4.11")
def goals():
    return [[None, str(k), None] for k in [len(IDS)] + [minimum_groups(n)[0] for n in ("caution", "any alternative", "base", "without35")]]


@reproduces("4.12")
def isolation():
    out = []
    for k in (32, 31, 27, 26, 23, 21, 20, 17, 12, 10, 7, 6, 3, 2, 1):
        a, b, c = cells(k)
        out.append([str(k), whole(cost(k)), str(a), str(b), str(c), str(c - 48)])
    return out


@reproduces("4.13")
def two_goals():
    out = []
    for k in range(26, 21, -1):
        n = inside(graph(), final48(k))
        require(conflict.lower(k) == n, "하한과 실제 배치가 다릅니다")
        out.append([str(k), whole(cost(k)), str(cells(k)[2]), whole(n), whole(n - cost(k))])
    return out


@reproduces("4.14")
def both_goals():
    both = [k for k in range(2, 49) if cells(k)[2] == 48]
    apart = [k for k in range(22, 27) if conflict.lower(k) > cost(k)]
    more = sorted({inside(graph(), final48(k)) - cost(k) for k in apart})
    require(len(more) == 2 and conflict.lower(21) == 76 and cost(21) == 73, "21군의 하한")
    rest = [cells(k)[2] for k in range(2, 16)]
    return [[span(both), None, None], [span(apart), f"불가능. {more[0]}쌍 또는 {more[1]}쌍을 더 남겨야 함", None], ["21", None, None], [None, None, None],
            [None, f"확인하지 못함. 기본 배치는 {min(rest)}~{max(rest)}구획을 사용함", None], [None, None, f"{cells(1)[2]}구획"]]


@lru_cache(maxsize=None)
def curves(k):
    return curve(graph(), minimum(k), 27), curve(graph(), final48(k), 27)


@reproduces("4.15")
def extra_cells():
    a, b = curves(23)
    return [[str(n), str(a[n]), str(b[n]), signed(b[n] - a[n])] for n in (0, 1, 2, 5, 10, 20, 25, 26)]


@reproduces("4.16")
def turning_points():
    out = []
    for k in range(26, 21, -1):
        a, b = curves(k)
        better = next(n for n in range(28) if b[n] < a[n])
        equal = [n for n in range(better) if a[n] == b[n]]
        need = [compartments("base", x) - k for x in (minimum(k), final48(k))]
        require([a.index(0), b.index(0)] == need, "두 계산의 칸 수가 다릅니다")
        out.append([str(k), signed(b[0] - a[0]), span(equal) if equal else "없음", str(better), f"{need[0]} / {need[1]}"])
    return out


@reproduces("4.17")
def one_cell_or_group():
    from scipy.optimize import linear_sum_assignment
    e, labels = graph(), minimum(23)
    degree = (e & (labels[:, None] == labels[None, :])).sum(1)

    def best(pools):
        """줄어드는 쌍이 가장 많은 묶음. 같으면 옮기는 기록이 적은 쪽."""
        got = []
        for v in pools:
            value, pick = independent(e[np.ix_(v, v)], 1000 * degree[v] - (degree[v] > 0))
            got.append((value, [int(v[i]) for i in pick if degree[v[i]]]))
        pick = max(got)[1]
        moved = labels.copy()
        moved[pick] = 99
        return [None, str(inside(e, moved)), str(len(pick)), str(len(set(labels[pick].tolist())))]
    meet = np.array([[int(((labels == a) & (minimum(24) == b)).sum()) for b in sorted(set(minimum(24).tolist()))] for a in sorted(set(labels.tolist()))])
    i, j = linear_sum_assignment(-meet)
    return [[None, str(cost(23)), "0", "0"], best([v for _, v, _ in blocks_of(e, labels)]), best([np.arange(len(IDS))]),
            [None, str(cost(24)), str(len(IDS) - int(meet[i, j].sum())), None]]


@reproduces("4.18")
def under_any_judgment():
    return [[str(k)] + [str(compartments(g, x)) for g in ("base", "union") for x in (minimum(k), final48(k))] for k in range(26, 21, -1)]


# 4.4절 지수 -------------------------------------------------------------------------------------------

@reproduces("4.19")
def two_allocations():
    out = []
    for labels in (minimum(3), allocation("other", "mean_K3")):
        b = blocks(labels)
        out += [[None, f"{i + 1}군", whole(x.records), whole(x.pairs), whole(x.incompatible), whole(x.caution), or_zero(index(x))] for i, x in enumerate(b)]
        out.append([None, None, *(whole(sum(x[i] for x in b)) for i in range(4)), f"평균 {fixed(score(b)['mean'])}"])
    return out


@reproduces("4.20")
def mean_or_pairs():
    out = []
    for k in range(3, 9):
        a, b = blocks(minimum(k)), blocks(allocation("other", f"mean_K{k}"))
        require(len(b) == k, "군 수가 다릅니다")
        s, t = score(a), score(b)
        out.append([str(k), whole(s["incompatible"]), fixed(s["mean"]), whole(t["incompatible"]), fixed(t["mean"]), f"{max(x.records for x in b)}건", fixed(t["incompatible"] / s["incompatible"], 1)])
    return out


@reproduces("4.21")
def seven_schemes():
    names = ("noaa_initial", "stanford", "harvard", "merck", "fred_hutchinson", "existing", "imperial")
    s = {n: score(scheme_blocks()[n]) for n in names}

    def rank(key, n):
        return str(1 + sum(s[m][key] < s[n][key] for m in names))
    return [[None, str(s[n]["groups"]), whole(s[n]["incompatible"]), fixed(s[n]["cost"], 1), fixed(s[n]["mean"]), *(rank(k, n) for k in ("incompatible", "cost", "mean"))] for n in names]


@reproduces("4.22")
def index_after_cell():
    out = []
    for k in (7, 13, 16, 21):
        labels, moved = minimum(k), allocation("one_cell", f"K{k}") > 0
        g, = set(labels[moved].tolist())
        a, b = score(blocks(labels)), score(blocks(np.where(moved, 99, labels)))
        one, parts = blocks(np.where(labels == g, 1, 0))[1], blocks(np.where(labels == g, 1 + moved, 0))[1:]
        require(parts[1].incompatible == 0, "새 칸에 비적합 쌍이 있습니다")
        after = Block(one.records, one.pairs, sum(x.incompatible for x in parts), sum(x.caution for x in parts))
        same = a["mean"] + (index(after) - index(one)) / a["groups"]   # 분모를 처음 군의 전체 쌍으로 고정한 평균
        out.append([str(k), whole(a["incompatible"]), whole(b["incompatible"]), fixed(a["mean"]), fixed(b["mean"]), f"{fixed(a['maximum'])} → {fixed(b['maximum'])}", fixed(same)])
    return out


# 4.5절 예측과 확인, 판정의 변화 ---------------------------------------------------------------------------

@reproduces("4.24")
def models():
    return [[None, *(whole(v[k]) for k in ("predicted", "exact", "found", "lower", "unknown", "false"))] for v in prediction.results()[2].values()]


@reproduces("4.25")
def corrections():
    c = inventory.cases()
    return [[m, *(whole(sum(x["models"][m][k] for x in c)) for k in ("missed", "false")), *(whole(sum(x["models"][m]["left"][i] for x in c)) for i in range(3))]
            for m in inventory.MODELS]


ORDER = ["무작위", "비적합 상대 수", "빈칸과 불일치", "예측의 엇갈림", "등급이 바뀔 쌍", "경고가 바뀔 쌍", "배치에 미칠 영향", "가장 좋은 선택"]


@reproduces("4.26")
def checking_order():
    out = []
    for o in ORDER:
        few = [fixed(inventory.total(4, b, o), 1) for b in (1, 2, 3)]
        many = [inventory.total(12, b, o) for b in (3, 6)]
        gap = [round(c["orders"][4, 3, "무작위"] - c["orders"][4, 3, o], 9) for c in inventory.cases()]
        last = "" if o in (ORDER[0], ORDER[-1]) else f"{sum(x > 0 for x in gap)}·{sum(x == 0 for x in gap)}·{sum(x < 0 for x in gap)}"
        out.append([None, *few, *(fixed(x, 1) if o == ORDER[0] else whole(round(x)) for x in many), last])
    return out


@reproduces("4.27")
def worst_judgment():
    require(judgments.additive(), "조합의 값이 기록별 증감의 합이 아닙니다")
    out = []
    for k in (3, 5, 9, 10, 16, 23, 26, 32, 40, 48):
        b, c = judgments.increments(minimum(k))
        d = dict(zip(judgments.SWITCH, c.tolist()))
        tin, = {d[t] for t in TIN}
        top = int(judgments.counts(minimum(k)).max())
        out.append([str(k), whole(b), whole(top), whole(top - b), str(tin), str(d["T0749"])])
    return out


@reproduces("4.28")
def forty():
    four = every_combination()
    on = judgments.COMBINATIONS[:, [judgments.SWITCH.index(t) for t in four]].any(1)
    least = np.where(on, balanced(49, 40), balanced(48, 40))         # 서로 모두 비적합한 49건 또는 48건이 주는 하한
    values = [judgments.counts(x) for x in (minimum(40), allocation("other", "planA_K40"), allocation("other", "planB_K40"))]
    reached = np.zeros(len(least), bool)
    for v in values:
        require((v >= least).all(), "하한보다 작은 값이 있습니다")
        reached |= v == least
    require(reached.all(), "조합별 최솟값을 이루는 배치가 없습니다")
    return [[None, whole(v[0]), whole(v.max()), whole((v - least).max()), whole((v == least).sum())] for v in values]


@reproduces("4.29")
def eight_under_judgment():
    out = []
    for n in range(4):
        row = [None]
        for moved in ((), ("T0681",), TIN):
            v, = {eight_pairs(moved, s) for s in combinations(TIN, n)}
            row.append(str(v))
        out.append(row)
    return out


@reproduces("4.33")
def comparison():
    plans = ((), ("T0681",), TIN)
    require({t for t in eight() if t in ALTERNATIVE} == set(TIN), "여덟 건 안의 다른 판정")
    worst = [max(eight_pairs(p, s) for n in range(4) for s in combinations(TIN, n)) for p in plans]
    return [[None, *("2" if p else "1" for p in plans)], [None, *(str(len(p)) for p in plans)], [None, *(str(eight_pairs(p)) for p in plans)],
            [None, *(str(eight_pairs(p, level=1)) for p in plans)], [None, *map(str, worst)],
            [None, *("유기주석 세 건" if w > eight_pairs(p) else "없음" for p, w in zip(plans, worst))]]


@reproduces("4.38")
def chain():
    a, b = minimum(23), final48(23)
    c = {g: [compartments(g, x) for x in (a, b)] for g in ("base", "union")}
    p, q = score(blocks(allocation("other", "mean_K3"))), score(blocks(minimum(3)))
    r = prediction.results()[2]
    x, y = r["결합 모형(확장)"], r["결합 모형(기본)"]
    return [[None, f"비적합 {cost(23)}쌍", f"{inside(graph(), b)}쌍", f"모두 분리하는 데 {c['base'][0]}구획 대 {c['base'][1]}구획", None],
            [None, f"{c['base'][1]}구획", f"{c['base'][0]}구획", f"13개 기록의 모든 판정에 대비하면 {c['union'][1]}구획 대 {c['union'][0]}구획", None],
            [None, f"평균 지수 {fixed(p['mean'])}점", f"{fixed(q['mean'])}점", f"비적합 {whole(p['incompatible'])}쌍 대 {whole(q['incompatible'])}쌍", None],
            [None, f"그룹이 모두 일치한 물질 {whole(x['exact'])}건", f"{whole(y['exact'])}건", f"탐지한 비적합 쌍 {whole(x['found'])}쌍 대 {whole(y['found'])}쌍", None]]


# 부록 -------------------------------------------------------------------------------------------------

def price_lines(graph_name, names):
    """값 증명서의 (값의 합, 한도). 부등식 자체는 bounds.py가 확인한다."""
    c = {x["name"]: x for x in read_json(CERTIFICATES / "bounds.json") if x["graph"] == graph_name}
    return [[trimmed(Fraction(sum(c[n]["prices"].values()), c[n]["scale"])), trimmed(Fraction(c[n]["limit"], c[n]["scale"]))] for n in names]


@reproduces("가.1")
def appendix_bounds():
    """제5판 가.1의 가격 부등식 계수를 증명서에서 읽어 인쇄 정밀도에 맞춘다."""
    prices = {x["name"]: x for x in read_json(CERTIFICATES / "bounds.json") if x["graph"] == "reduced"}
    body = []
    for name in ("27-31", "23-26", "22", "21", "19-20", "18", *map(str, range(17, 4, -1))):
        c = prices[name]
        total = Fraction(sum(c["prices"].values()), c["scale"])
        limit = Fraction(c["limit"], c["scale"])
        fines = Fraction(sum(t[0] for t in c["triples"]), c["scale"])
        def display(v):
            if v.denominator > 100:
                return f"{float(v):,.3f}"
            return f"{float(v):,.3f}".rstrip("0").rstrip(".")
        body.append([None, None, display(total), display(limit),
                     display(fines) if fines else None, None])
    return [[None] * 6] * 2 + body + [[None] * 6] * 3


@reproduces("가.2")
def appendix_bounds35():
    body = [[None, None, *v, None] for v in price_lines("without35", ("without35 25-27", "without35 23-24", "without35 21-22", "without35 19-20"))]
    return [[None] * 5] * 2 + body + [[None] * 5] * 2


@reproduces("가.3")
def appendix_claims():
    every_combination()
    two = sorted({minimum_groups("any of nine alternatives")[0], minimum_groups("any alternative")[0]})
    ends = {end: {minimum_groups(n)[0] for n in certificates() if n.startswith(f"all cards {end}")} for end in ("min", "max", "UNION")}
    used = {k: {max((total - k * limit, total, limit) for total, limit in v)[1:] for v in conflict.lines().values()} for k in range(22, 27)}
    require(all(used[k] == {(192, 6) if k >= 24 else (286, 10)} for k in used), "48구획 하한에 쓴 값의 합과 한도")
    apart = [k for k in used if conflict.lower(k) > cost(k)]
    rows = [f"최소 군 수 {minimum_groups('base')[0]}", f"35쌍을 제외한 최소 군 수 {minimum_groups('without35')[0]}",
            f"13개 기록의 8,192가지 조합에서 최소 군 수 {two[0]} 또는 {two[1]}", f"다른 카드를 허용할 때 {min(ends['min'])}~{max(ends['max'])}군과 {max(ends['UNION'])}군",
            f"{span(apart)}군에서 초기의 최선과 최종 단계의 최선이 일치하지 않음", f"21군에서 48구획으로 완료하기 위해서는 초기에 {conflict.lower(21)}쌍 이상이 남음"]
    return [[r, None, None, None, None] for r in rows] + [[None] * 5] * 4


@reproduces("나.1")
def appendix_minima():
    out = []
    for k in range(49, 0, -1):
        labels, g = minimum(k), pairs_in_groups(k)
        out.append([str(k), whole(cost(k)), whole(without35(k)), whole(inside(base() == 1, labels)), str(len(g)), str(sum(r for _, r in g)), str(np.bincount(labels).max())])
    return out


@reproduces("나.2")
def appendix_isolation():
    out = []
    for k in range(49, 0, -1):
        s = score(blocks(minimum(k)))
        out.append([str(k), *map(str, cells(k)), *(fixed(s[x]) for x in ("mean", "maximum", "weighted")), str(s["groups"])])
    return out


@reproduces("다.1")
def appendix_groups():
    n = Counter(g for s in GROUPS for g in s)
    return [[r["group"], r["name_ko"], r["name_en"], str(n[int(r["group"])])] for r in table(DATA / "groups.csv")]


def short(name):
    """여러 이름 가운데 첫째"""
    return re.split(r"\s*;\s*|\s+:\s+", name.strip())[0].strip()


@reproduces("다.2")
def appendix_materials():
    kind = {"definition_1": "정의 1", "definition_2": "정의 2", "definition_3": "정의 3"}
    same = {IDS[i] for p in identical_pairs(base()) for i in p}
    core = {IDS[i] for i in warnings32.forced()}
    degree, out = graph().sum(1), []
    for i, r in enumerate(MATERIALS):
        t = r["id"]
        source = r["cameo_cards"].replace(";", ", ") if OFFICIAL[i] else kind[r["evidence_level"]]
        out.append([str(i + 1), short(r["name_ko"]), ", ".join(map(str, sorted(GROUPS[i]))), source, str(degree[i]),
                    "".join(x for x, s in (("a", same), ("b", ALTERNATIVE), ("c", core)) if t in s)])
    return out


@reproduces("다.3")
def appendix_cards():
    out, n = [], minimum_groups("base")[1]
    for c in single_changes():
        (t, g), = c["changes"].items()
        k, m = minimum_groups(c["name"])
        i = POSITION[t]
        require(numbers(g) in other_cards()[t], "같은 물질의 카드에 없는 구성입니다")
        out.append([str(i + 1), short(MATERIALS[i]["name_ko"]), ", ".join(map(str, sorted(GROUPS[i]))), g.replace(";", ", "), signed(m - n), str(k)])
    return out


@reproduces("라.2")
def appendix_errors():
    return [[None, *(whole(v[k]) for k in ("one_found", "one_lower", "one_unknown", "as_compatible", "as_caution", "exact_single", "exact_multi"))]
            for v in prediction.results()[2].values()]


@reproduces("라.3")
def appendix_orders():
    return [[str(h), o, *(fixed(inventory.total(h, b, o), 1) if b <= min(h, 6) else "" for b in range(7))] for h in inventory.HIDDEN for o in ORDER]
