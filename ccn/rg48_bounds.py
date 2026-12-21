"""Table 4.8. 모든 비적합 최소 배치에서 감소하는 446개 전환의 경계.

각 사건은 (전 K, 작은 RG, 큰 RG)다. 사건 목록에는 정답 수치를 넣지 않는다.
pairs에는 기준 비적합 이웃이 같은 부류의 첫 출현 순서로, 서로 비적합한 두
부류 i<j를 사전순으로 나열했다. M은 동반 필수, A는 분리 필수라는 주장이다.
O와 ?는 모두 무제약으로 처리한다. 이 두 표시의 구분이나 선택 가능성은 쓰지 않는다.

check()는 2~14군의 M/A와 비적합 최솟값을 전제로 경계를 재계산한다.
verify_small()은 2~4군의 전제를 직접 검증한다. 5~14군의 가격 검산은 별도다.
21→20군은 check() 안에서 별도 정수 부등식으로 증명한다.

사영의 원리. 같은 이웃 부류는 내부 간선이 없다. 부류별로 한 기록을 독립적으로
고르게 뽑아 그 기록의 군으로 부류 전체를 옮기면 비적합 수의 기댓값이 보존된다.
빈 군을 허용해도 군을 쪼개는 데 비용이 들지 않으므로 최솟값은 같다. 따라서
최적 배치의 모든 사영은 최적이다. 구체적인 두 기록의 관계를 시험할 때에는
두 기록이 대표로 뽑히는 사영을 택한다. RG별 수의 기댓값까지 보존하고자 할
때에는 RG 구성도 같은 부류로 더 잘게 나눈다.
"""
from collections import Counter, defaultdict
from itertools import combinations
from types import SimpleNamespace

import networkx as nx
import numpy as np

from . import bounds
from .data import CERTIFICATES, GROUPS, IDS, PAIR_LEVEL, minimum, read_json
from .graph import classes, graph, inside


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _read():
    return read_json(CERTIFICATES / "rg48_bounds.json")


def _classes():
    groups = classes(graph())
    first = [g[0] for g in groups]
    links = graph()[np.ix_(first, first)]
    pairs = [(i, j) for i, j in combinations(range(len(groups)), 2) if links[i, j]]
    _require((len(groups), len(pairs)) == (172, 8435), "부류 또는 부류쌍 수")
    return groups, pairs


def _roles(data, k, pairs):
    line = data["pairs"][str(k)]
    _require(len(line) == len(pairs) and set(line) <= set("MAO?"), f"{k}군 쌍 표시")
    return line


def _weighted(groups, pairs, roles, k, target):
    """D·I + 동반된 M 부류쌍 수 − 동반된 A 부류쌍 수를 최소화하는 문제.

    D는 두 보정항의 전체 변동 폭보다 크다. 따라서 D·target + M의 개수보다
    작은 해가 없으면 I가 더 작은 해도, I가 같으면서 M/A에 어긋난 해도 없다.
    2·3군은 M의 비적합 수만으로 target 전부가 채워져 A 항을 빼도 된다.
    """
    use_a = k == 4
    d = (len(pairs) if use_a else roles.count("M")) + 1
    a = np.zeros((len(groups), len(groups)), dtype=np.int64)
    compulsory = 0
    for (u, v), role in zip(pairs, roles, strict=True):
        weight = len(groups[u]) * len(groups[v])
        if role == "M":
            compulsory += weight
        a[u, v] = a[v, u] = d * weight + (role == "M") - (use_a and role == "A")
    _require(use_a or compulsory == target, f"{k}군 필수 쌍의 합")
    cutoff = d * target + roles.count("M")
    # partition.cpp: 누적 비용은 전체 가중치 이하, 우선순위는 차수의 3배 이하.
    # 둘째 최솟값의 초기값 2^29보다 모든 차수가 작아야 한다.
    n = len(groups)
    anchor = np.zeros(n, int)
    unit = 1
    if k == 4:
        # 모든 양의 가중치가 D−1 이상이다. 이보다 큰 간선도 하한에는 D−1만 쓴다.
        unit = d - 1
        clique = next(c["clique"] for c in read_json(CERTIFICATES / "minimum_groups.json") if c["name"] == "base")
        index = {IDS[g[0]]: i for i, g in enumerate(groups)}
        chosen = []
        for i in [index[t] for t in clique if t in index] + list(range(n)):
            if len(groups[i]) == 1 and i not in chosen and all(a[i, j] >= unit for j in chosen):
                chosen.append(i)
        anchor[chosen] = unit
    _require(0 < cutoff <= int(a.sum()) // 2 < 2**30 and int(a.sum(1).max()) + n*unit < 2**29
             and n*(n+1)*unit < 2**30, "분기 검사기의 정수 범위 초과")
    return SimpleNamespace(A=a, anchor=anchor), cutoff


def verify_small(program, workers=None, through=4):
    """기존 partition 실행 파일로 K=2부터 through까지 검사하고 군별 노드 수를 반환한다."""
    _require(through in (2, 3, 4), "마지막 군 수")
    data, (groups, pairs) = _read(), _classes()
    result = {}
    for k, parts, depth in ((2, 1, 0), (3, 7, 6), (4, 257, 10)):
        if k > through:
            break
        roles = _roles(data, k, pairs)
        plan = minimum(k)
        _require(len(set(plan)) == k, "기본 배치의 군 수")
        g, cutoff = _weighted(groups, pairs, roles, k, inside(graph(), plan))
        result[k] = bounds.branch(g, k, cutoff, str(program), parts, depth, workers)
    return result


def _projection(k, edge_i, edge_j, twin, must, possible, target, tags):
    """동일 RG 사영 후 남는 부류 선택을 열거한다. 허용집합을 넓히는 완화만 쓴다."""
    together = nx.Graph()
    together.add_nodes_from(range(len(GROUPS)))
    representative = {}
    for u, rg in enumerate(GROUPS):
        together.add_edge(u, representative.setdefault((twin[u], rg), u))
    together.add_edges_from(zip(edge_i[must], edge_j[must]))
    block = np.empty(len(GROUPS), int)
    for n, part in enumerate(nx.connected_components(together)):
        block[list(part)] = n
    a, b = block[edge_i], block[edge_j]
    apart = nx.Graph()
    apart.add_nodes_from(range(int(block.max()) + 1))
    apart.add_edges_from(zip(a[~possible], b[~possible]))
    _require(not nx.number_of_selfloops(apart), "필수 동반과 필수 분리의 충돌")
    clique = nx.max_weight_clique(apart, weight=None)[0]
    _require(len(clique) == k, f"{k}군 분리 클리크")
    # 클리크로 군 이름을 정한 뒤, 군이 정해진 이웃과 같은 선택지를 지운다.
    domain = {v: {v} if v in clique else set(clique) for v in apart}
    while True:
        before = sum(map(len, domain.values()))
        for v, colors in domain.items():
            if len(colors) == 1:
                for u in apart[v]:
                    domain[u] -= colors
        if sum(map(len, domain.values())) == before:
            break
    _require(all(domain.values()), "빈 후보군")
    fixed = {v: next(iter(d)) for v, d in domain.items() if len(d) == 1}
    weights = Counter(zip(np.minimum(a[possible], b[possible]), np.maximum(a[possible], b[possible])))
    # 어떤 잔류 간선에도 닿지 않는 미정 성분은 무시한다. 더 넓은 집합의 경계도 유효하다.
    live = sorted({v for pair in weights for v in pair} - fixed.keys())
    remaining = target - sum(w for (u, v), w in weights.items()
                             if u == v or u in fixed and v in fixed and fixed[u] == fixed[v])

    def weight(u, v):
        return weights[min(u, v), max(u, v)]

    cost = {v: {g: sum(weight(u, v) for u, h in fixed.items() if h == g) for g in domain[v]} for v in live}
    live.sort(key=lambda v: max(cost[v].values()) - min(cost[v].values()), reverse=True)
    # 배열의 각 원소가 부분 배치 하나다. 뒤 성분의 고정 이웃 비용만 미리 뺀다.
    choices, paid = {}, np.zeros(1, int)
    for n, v in enumerate(live):
        limit = remaining - sum(min(cost[u].values()) for u in live[n + 1:])
        keep = {}
        for g in sorted(domain[v]):
            total = paid + cost[v][g]
            for u, colors in choices.items():
                if g in domain[u]:
                    total += (colors == g) * (target + 1 if u in apart[v] else weight(u, v))
            kept = np.flatnonzero(total <= limit)
            keep[g] = kept, total[kept]
        parents = np.concatenate([j for j, _ in keep.values()])
        paid = np.concatenate([c for _, c in keep.values()])
        choices = {u: colors[parents] for u, colors in choices.items()}
        choices[v] = np.repeat(list(keep), [len(j) for j, _ in keep.values()])
    valid = paid == remaining
    _require(valid.any(), f"{k}군 사영 후보 없음")
    fixed.update({u: colors[valid] for u, colors in choices.items()})
    result = {}
    for tag, indices in tags.items():
        count = np.zeros(int(valid.sum()), int)
        for h in indices:
            if possible[h]:
                count += fixed[a[h]] == fixed[b[h]]
        result[tag] = int(count.min()), int(count.max())
    return result


def _middle(data):
    """21→20군은 M/A를 읽지 않는다. 교집합 그래프 가격과 두 번째 정수 부등식을 쓴다.

    각 군 점수는 가격 합에서 d배 내부 비용을 뺀 값이다. 점수 상한 B와 총 여유
    slack이 주어지면 각 군의 부족분 B−점수는 0~slack이다. 한 부류를 지워도
    B를 넘지 못하므로, 각 부류가 치르는 내부 비용의 d배는 가격+slack 이하다.
    slack<d이면 가격이 0인 부류는 잔류 간선에 관여하지 못한다.

    양의 가격 부류만 남겨 가능한 군들을 빠짐없이 포함하는 집합을 열거한다.
    이때 가격과 바깥 비용이 같은 단위 클리크는 인원수로 합친다. 각 후보에
    (개별 부류 포함 여부, 클리크 인원수, 1, 부족분)의 정수 선형식을 적용한다.
    모든 후보에서 0 이상, 배제할 후보에서 양수, 전체 합은 0임을 검사한다.
    """
    r = bounds.Reduced("reduced")
    certs = read_json(CERTIFICATES / "bounds.json")
    costs = r.A.tolist()
    ans = {}
    for k in (20, 21):
        c, = [z for z in certs if z["graph"] == "reduced" and k in z["groups"]]
        d, limit = c["scale"], c["limit"]
        _require(not c["triples"] and d > 0 and all(type(v) is int and v >= 0 for v in c["prices"].values()),
                 f"{k}군 가격 조건")
        plan = minimum(k)
        target = inside(graph(), plan)
        _require(len(set(plan)) == k and bounds.certificate(c, {"reduced": r})[0][k] == target,
                 f"{k}군 교집합 하한과 기준 배치")
        w = [0] * len(costs)
        for t, value in c["prices"].items():
            w[r.position[t]] = value
        slack = k * limit + d * target - sum(w)
        _require(0 <= slack < d, f"{k}군 정수 여유")
        active = [v for v in range(len(w)) if w[v]]
        twins = defaultdict(list)
        for v in active:
            twins[w[v], tuple(costs[v][u] if u != v else 1 for u in active)].append(v)
        big = max(twins.values(), key=len)
        rest = [v for v in active if v not in big]
        # 두 그래프의 최솟값이 같아 기준 최적해에 교집합 밖의 잔류 간선은 없다.
        # 20군에서는 두 RG 조합 중 어느 하나라도 가능한 부류쌍을 함께 금지한다.
        # 21군에서는 별개인 두 부류 130과 143이 갈라지는 후보를 금지한다.
        cut = data["dual"][str(k)]
        _require(len(cut) == len(rest) + 3 and all(type(x) is int for x in cut), "정수 계수")
        _require(sum(cut[:-3]) + len(big)*cut[-3] + k*cut[-2] + slack*cut[-1] == 0, "전체 계수 합")
        restricted = set()
        for i, j in combinations(active, 2):
            if costs[i][j] and any(42 in GROUPS[x] and GROUPS[y] & {71, 76} or
                                    42 in GROUPS[y] and GROUPS[x] & {71, 76}
                                    for x in r.classes[i] for y in r.classes[j]):
                restricted.add(tuple(sorted(big[0] if t in big else t for t in (i, j))))
        _require(130 in rest and 143 in rest, "21군 부류")
        if k == 21:
            for tag in (71, 76):
                count = sum(42 in GROUPS[x] and tag in GROUPS[y] or 42 in GROUPS[y] and tag in GROUPS[x]
                            for x in r.classes[130] for y in r.classes[143])
                _require(count == 3 and costs[130][143] == 3 and PAIR_LEVEL[42, tag] == 2, "21군 필수 조합")
        number = 0

        def visit(start, group, value, slots):
            nonlocal number
            if value >= limit - slack:
                _require(value <= limit, "점수 상한")
                number += 1
                lhs = sum(q for u, q in zip(rest, cut) if u in group)
                lhs += slots*cut[-3] + cut[-2] + (limit-value)*cut[-1]
                if k == 20:
                    hit = any(tuple(sorted(big[0] if t in big else t for t in pair)) in restricted
                              for pair in combinations(group, 2))
                else:
                    hit = 130 in group and 143 not in group
                _require(lhs >= int(hit), f"{k}군 후보의 정수 부등식")
            for pos in range(start, len(rest)):
                u = rest[pos]
                trial = group + [u]
                if all(d*sum(costs[t][j] for j in trial) <= w[t] + slack for t in trial):
                    visit(pos + 1, trial, value + w[u] - d*sum(costs[u][j] for j in group), slots)

        for m in range(len(big) + 1):
            if d*(m - 1) <= w[big[0]] + slack:
                visit(0, big[:m], m*w[big[0]] - d*m*(m - 1)//2, m)
        _require(number == {20: 1960, 21: 2673}[k], f"{k}군 후보 수")
        ans[k] = number
    return ans


def verify_middle():
    """두 정수 부등식으로 대조한 군 후보 수."""
    return _middle(_read())


def _check(data):
    groups, pairs = _classes()
    events = data["events"]
    _require(len(events) == 446 and all(len(v) == 3 and all(type(i) is int for i in v) for v in events),
             "사건 형식 또는 개수")
    events = {tuple(v) for v in events}
    _require(len(events) == 446, "사건 중복")
    edge_i, edge_j = np.nonzero(np.triu(graph(), 1))
    twin = np.empty(len(GROUPS), int)
    for n, members in enumerate(groups):
        twin[members] = n
    index = np.full((len(groups), len(groups)), -1, int)
    for n, (u, v) in enumerate(pairs):
        index[u, v] = index[v, u] = n
    reduced = index[twin[edge_i], twin[edge_j]]
    _require(len(edge_i) == 100662 and reduced.min() >= 0, "부류쌍 대응")
    tags, needed = {}, defaultdict(set)
    for k, a, b in events:
        _require(3 <= k <= 14 or k == 21 and a == 42 and b in (71, 76), f"상위 군 수 {k}")
        _require(a <= b and PAIR_LEVEL.get((a, b)) == 2, f"RG 조합 {a}, {b}")
        if (a, b) not in tags:
            x = np.array([a in s for s in GROUPS])
            y = np.array([b in s for s in GROUPS])
            tags[a, b] = np.flatnonzero((x[edge_i] & y[edge_j]) | (x[edge_j] & y[edge_i]))
        needed[k].add((a, b))
        needed[k-1].add((a, b))

    lower, upper, actual, projected = {}, {}, {}, {}
    for k, active in sorted(needed.items()):
        plan = minimum(k)
        same = plan[edge_i] == plan[edge_j]
        _require(len(set(plan)) == k, f"기본 배치 군 수 {k}")
        target = int(same.sum())
        for tag in active:
            actual[k, tag] = int(same[tags[tag]].sum())
        if k > 14:
            continue
        roles = np.array(list(_roles(data, k, pairs)))[reduced]
        must, possible = roles == "M", roles != "A"
        _require(not np.any(must & ~same) and not np.any(same & ~possible), f"{k}군 기본 배치와 쌍 경계")
        # M ⊆ 잔류 ⊆ P, |잔류|=I*. 해당 조합과 그 여집합에서 각각 세어 더 강한 쪽을 취한다.
        n_must, n_possible = int(must.sum()), int(possible.sum())
        for tag in active:
            m, p = int(must[tags[tag]].sum()), int(possible[tags[tag]].sum())
            lower[k, tag] = max(m, target - (n_possible - p))
            upper[k, tag] = min(p, target - (n_must - m))
        if k in (4, 8, 10):
            subset = {tag: tags[tag] for tag in active}
            for tag, interval in _projection(k, edge_i, edge_j, twin, must, possible, target, subset).items():
                projected[k, tag] = interval

    _middle(data)
    result = {}
    for k, a, b in sorted(events):
        tag = a, b
        if k == 21:
            low, high, method = 3, 0, "dual"
            scope = "20·21군 교집합 가격 및 정수 부등식 직접 검산"
        else:
            low, high, method = lower[k, tag], upper[k-1, tag], "pair"
            if low <= high:
                low = max(low, projected.get((k, tag), (low, None))[0])
                high = min(high, projected.get((k-1, tag), (None, high))[1])
                method = "projection"
            scope = f"{k}·{k-1}군의 M/A와 최소 비적합 수를 전제로 한 경계. 전제는 별도 검산"
        _require(actual[k, tag] >= low > high >= actual[k-1, tag], f"경계 불일치 {k}, {tag}")
        result[k, a, b] = {"lower": low, "upper": high, "method": method, "scope": scope}
    return result


def check():
    """(K, RG1, RG2)별로 K군 하한과 K−1군 상한을 계산한다. 극값의 달성은 요구하지 않는다."""
    return _check(_read())
