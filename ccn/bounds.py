"""군 수마다 비적합 쌍이 얼마보다 적을 수 없는지를 확인한다.

실제 배치가 보여 주는 값(상한)과 여기서 확인하는 하한이 같으면 그 값이 최솟값이다. 하한의 근거는 세 가지이다.

1. 집합   서로 모두 비적합한 q건을 K개 군에 넣으면 적어도 (고르게 나누었을 때의) 쌍이 남는다.
2. 값     부류마다 값 w를 붙인다. 어떤 군 S에서도  w(S) - d x (S 안의 비적합 쌍) <= limit  이면
          비적합 쌍의 합 >= (w의 합 - K x limit) / d  이다. 값은 certificates/bounds.json에 있고, 부등식은 여기서 새로 확인한다.
3. 분기   부류를 군에 넣는 모든 방법을 나누어 본다 (2~4군, 그리고 15군의 마지막 3쌍).

부류로 줄여도 되는 이유: 임의의 배치에서 부류마다 기록 하나를 고르게 뽑아 부류 전체를 그 기록의 군으로 옮기면
비적합 쌍 수의 평균은 그대로이다. 따라서 부류를 통째로 옮긴 배치 가운데 원래보다 나쁘지 않은 것이 있다.
"""
import itertools
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from .data import CERTIFICATES, IDS, POSITION, ROOT, minimum, read_json
from .graph import classes, graph, inside, is_clique


def balanced(q, k):
    """서로 모두 비적합한 q건을 k개 군에 나눌 때 남는 가장 적은 쌍"""
    a, b = divmod(q, k)
    return b * (a + 1) * a // 2 + (k - b) * a * (a - 1) // 2


class Reduced:
    """그래프를 부류로 줄인 것: 부류 사이의 비적합 쌍 수 A, 크기 1이면서 서로 모두 비적합한 부류 anchor"""

    def __init__(self, name):
        self.name, self.edges = name, graph(name)
        self.classes = classes(self.edges)
        first = [c[0] for c in self.classes]
        size = np.array([len(c) for c in self.classes], np.int64)
        self.position = {IDS[i]: k for k, i in enumerate(first)}
        self.link = self.edges[np.ix_(first, first)]
        self.A = self.link * np.outer(size, size)
        if any(self.edges[np.ix_(c, c)].any() for c in self.classes) or int(self.A.sum()) != int(self.edges.sum()):
            raise ValueError("부류가 잘못되었습니다")
        clique = next(x for x in read_json(CERTIFICATES / "minimum_groups.json") if x["name"] == ("without35" if name == "without35" else "base"))["clique"]
        anchor = []                                                  # 저장된 집합에서 시작해 남은 부류로 넓힌다
        for k in [self.position[t] for t in clique if t in self.position] + list(range(len(first))):
            if size[k] == 1 and k not in anchor and all(self.link[k, a] for a in anchor):
                anchor.append(k)
        self.anchor = np.zeros(len(first), int)
        self.anchor[anchor] = 1


def compiler(folder, names=("price", "partition")):
    """C++17 컴파일러로 proofs/ 의 프로그램을 만든다. 없으면 None."""
    made = {}
    exe = next((shutil.which(x) for x in (os.environ.get("CXX"), "g++", "clang++") if x and shutil.which(x)), None)
    for name in names:
        source, out = ROOT / "proofs" / f"{name}.cpp", Path(folder) / (name + (".exe" if os.name == "nt" else ""))
        if exe:
            subprocess.run([exe, "-O2", "-std=c++17", str(source), "-o", str(out)], check=True)
        elif shutil.which("cl"):
            subprocess.run(["cl", "/nologo", "/EHsc", "/O2", "/std:c++17", "/utf-8", str(source), f"/Fe:{out}"], check=True, cwd=folder, stdout=subprocess.DEVNULL)
        else:
            return None
        made[name] = str(out)
    return made


def call(program, words):
    r = subprocess.run([program], input=" ".join(map(str, words)), capture_output=True, text=True)
    return r.returncode, r.stdout


def price_python(g, w, d, limit, triples=(), anchor=None, near=None):
    """price.cpp와 같은 내용을 확인하는 파이썬 구현. 컴파일러가 없을 때와 두 구현을 대조할 때 쓴다.

    (본 갈래의 수, 목록)을 돌려준다. near를 주면 값이 limit - near 이상인 군을 {기준 집합 밖의 부류: 부족분}으로 모두 적는다.
    """
    A, chosen = (g.A.astype(object) * d).tolist(), g.anchor if anchor is None else anchor
    anchor = np.flatnonzero(chosen).tolist()
    others = [a for a in np.flatnonzero(w).tolist() if not chosen[a]]
    fine = {a: [(x, set(t) - {a}) for x, *t in triples if a in t] for a in others}
    link = {a: [A[a][c] for c in anchor] for a in others}
    need, keep, found, nodes = limit + 1 if near is None else limit - near, 1 if near is None else -near, {}, 0

    def visit(value, gain, left, members):
        nonlocal nodes
        nodes += 1
        best = value
        for k, x in enumerate(sorted(gain, reverse=True)):           # 기준 집합에서 k+1번째로 고르는 것은 앞의 k개와 비적합하다
            if x <= k * d:
                break
            best += x - k * d
        if best > limit:
            raise ValueError("한도를 넘는 군이 있습니다")
        if best >= need:
            found[members] = limit - best
        spare, total, sums = [], 0, []
        for a, x in left:                                            # 두 부류에 같은 값을 한 번만 물린다
            x = max(x, 0)
            for k, (b, y) in enumerate(spare):
                s = min(A[a][b], y, x)
                if s > 0:
                    x -= s
                    spare[k] = (b, y - s)
            spare.append((a, x))
            total += x
            sums.append(total)
        for i in range(len(left) - 1, -1, -1):
            if best + sums[i] < need:
                break
            a, x = left[i]
            rest = [(b, y - A[a][b]) for b, y in left[:i] if y - A[a][b] >= keep]
            pay = sum(f for f, t in fine[a] if len(t & members) == 1)    # 세 부류 가운데 둘째가 들어올 때 벌점을 낸다
            visit(value + x - pay, [p - q for p, q in zip(gain, link[a])], rest, members | {a})
    visit(0, [int(w[c]) for c in anchor], sorted(((a, int(w[a])) for a in others), key=lambda q: (q[1], q[0])), frozenset())
    return nodes, found


def certificate(c, reduced, program=None, near=None):
    """값 증명서 하나를 확인하고 ({군 수: 하한}, 갈래 수, 한도에 가까운 군)을 돌려준다."""
    g = reduced[c["graph"]]
    w = np.zeros(len(g.classes), object)
    for t, x in c["prices"].items():
        w[g.position[t]] = int(x)
    d, limit, found = c["scale"], c["limit"], {}
    triples = [(x, *(g.position[t] for t in ts)) for x, *ts in c["triples"]]
    anchor = g.anchor.copy()
    anchor[[i for _, *t in triples for i in t]] = 0                  # 벌점이 걸린 부류는 기준 집합에서 뺀다
    if program:
        code, out = call(program, [len(w), d, limit, -1 if near is None else near, len(triples), *w, *anchor, *g.A.ravel(), *itertools.chain(*triples)])
        *sets, last = out.splitlines() or [""]
        if code or not last.startswith("ok"):
            raise ValueError(f"증명서 {c['name']}: {last or code}")
        nodes = int(last.split()[1])
        for q in sets:
            gap, *members = map(int, q.split()[1:])
            found[frozenset(members)] = gap
    else:
        nodes, found = price_python(g, w, d, limit, triples, anchor, near)
    total = sum(w) - sum(x for x, *_ in triples)                     # 세 부류의 벌점은 배치 전체에서 많아야 한 번 낸다
    return {k: -(-(total - k * limit) // d) for k in c["groups"]}, nodes, found


def fifteen(c, reduced, target, program=None):
    """15군의 마지막 단계. 비적합 쌍이 target개보다 적은 배치가 없음을 확인하고 (본 덮개의 수, 덮개마다의 하한 가운데 최솟값)을 돌려준다.

    값 증명서의 하한은 216이다. 배치의 비적합 쌍은 정확히 216 + (군마다 한도에 모자라는 값의 합) 이상이므로, 219보다 적으려면
    모든 군의 부족분을 더해 2 이하여야 한다. 부족분이 2 이하인 군만으로 값이 붙은 부류를 겹치지 않게 나누는 방법을 모두 센 다음,
    방법마다 기준 집합과 값이 0인 부류를 가장 유리하게 넣어도 target개 이상이 남는지 본다.
    """
    from scipy.optimize import linear_sum_assignment
    g, k = reduced[c["graph"]], c["groups"][0]
    slack = target - 1 - certificate(c, reduced, program)[0][k]
    if c["scale"] != 1 or slack < 0:
        raise ValueError
    sets = certificate(c, reduced, program, near=slack)[2]
    anchor, priced = np.flatnonzero(g.anchor), [g.position[t] for t in c["prices"]]
    inner = [a for a in priced if not g.anchor[a]]
    zero = [a for a in range(len(g.classes)) if a not in set(priced) and not g.anchor[a]]
    if not set(anchor.tolist()) <= set(priced) or frozenset() not in sets:
        raise ValueError
    bit = {a: 1 << i for i, a in enumerate(inner)}
    masks = sorted((sum(bit[a] for a in s), gap, s) for s, gap in sets.items() if s)
    having = {i: [m for m in masks if m[0] >> i & 1] for i in range(len(inner))}
    covers = []

    def visit(left, used, gap):
        if gap + sets[frozenset()] * (k - len(used)) > slack or len(used) > k:
            return
        if not left:
            covers.append(used)
            return
        few = None
        for i in range(len(inner)):                                  # 들어갈 수 있는 군이 가장 적은 부류부터
            if left >> i & 1:
                fit = [m for m in having[i] if not m[0] & ~left and gap + m[1] <= slack]
                if few is None or len(fit) < len(few):
                    few = fit
                    if len(few) < 2:
                        break
        for m, x, s in few:
            visit(left & ~m, used + [s], gap + x)
    visit((1 << len(inner)) - 1, [], 0)
    group = [frozenset()] * k
    zero.sort(key=lambda z: -g.A[z, anchor].sum())
    lowest = None
    for used in covers:
        rows = np.array([g.A[list(s)].sum(0) if s else np.zeros(len(g.A), int) for s in (used + group)[:k]])
        own = sum(int(g.A[np.ix_(list(s), list(s))].sum()) // 2 for s in used)
        seat = next(m for m in range(1, len(anchor) + 1) if own + m * (m + 1) // 2 >= target or m == len(anchor))    # 한 군에 m+1건이 들면 이미 target 이상이다
        cost = np.repeat(rows[:, anchor].T, seat, axis=1) + np.tile(np.arange(seat), k)    # 기준 집합의 x+1번째는 앞의 x건과 비적합하다

        def best(extra=0):
            m = cost + extra
            i, j = linear_sum_assignment(m)
            return own + int(m[i, j].sum())
        low = best() + int(rows[:, zero].min(0).sum())
        for z in zero if low < target else ():                       # 값이 0인 부류 하나를 어느 군에 넣든 늘어나는 쌍까지 센다
            low = max(low, min(int(rows[x, z]) + best(np.outer(g.A[z, anchor], np.repeat(np.arange(k) == x, seat))) for x in range(k)))
            if low >= target:
                break
        lowest = low if lowest is None else min(lowest, low)
    if lowest is not None and lowest < target:
        raise ValueError(f"15군: {lowest}쌍인 배치를 배제하지 못했습니다")
    return len(covers), lowest


def branch(g, k, target, program, parts, depth, workers):
    """비적합 쌍이 target개보다 적은 k군 배치가 없음을 확인한다. 본 갈래의 수를 돌려준다."""
    body = [*g.anchor, *g.A.ravel()]

    def one(p):
        code, out = call(program, [len(g.A), k, target, p, parts, depth, *body])
        word = out.split()
        if code or word[:3] != ["complete", str(p), str(parts)]:
            raise ValueError(f"{k}군: {out.strip() or code}")
        return int(word[3]), int(word[4])
    with ThreadPoolExecutor(workers) as pool:
        done = list(pool.map(one, range(parts)))
    if len({f for _, f in done}) != 1 or done[0][1] < 1:             # 모든 조각이 같은 수의 시작 갈래를 보았는가
        raise ValueError("조각의 갈래 수가 서로 다릅니다")
    return sum(n for n, _ in done)


def lower_bounds(say=print, programs=None, least=2, workers=None):
    """(기준 판정, 35쌍 제외 판정)의 {군 수: (하한, 방법)}. programs가 없으면 2~9군은 확인하지 않는다."""
    workers = workers or max(1, (os.cpu_count() or 2) // 2)
    reduced = {k: Reduced(k) for k in ("reduced", "without35")}
    best = {"reduced": {}, "without35": {}}

    def put(name, k, value, how):
        if value > best[name].get(k, (-1,))[0]:
            best[name][k] = value, how
    for name, key, q in (("reduced", "base", 48), ("without35", "without35", 34)):
        members = next(c for c in read_json(CERTIFICATES / "minimum_groups.json") if c["name"] == key)["clique"]
        if len(members) != q or not is_clique(graph("base" if name == "reduced" else name), [POSITION[t] for t in members]):
            raise ValueError("서로 모두 비적합한 집합이 아닙니다")
        for k in range(1, 50):
            put(name, k, balanced(q, k), f"서로 모두 비적합한 {q}건")
    put("reduced", 1, int(graph().sum()) // 2, "배치가 하나뿐임")
    put("without35", 1, int(graph("without35").sum()) // 2, "배치가 하나뿐임")
    price = programs and programs["price"]
    for c in read_json(CERTIFICATES / "bounds.json"):
        if not price and min(c["groups"]) < 10:
            continue
        low, nodes, _ = certificate(c, reduced, price)
        for k, v in low.items():
            put(c["graph"], k, v, "기록에 붙인 값")
        say(f"  값 증명서 {c['name']:<16} 갈래 {nodes:>9,}  하한 {low}")
        if c["groups"] == [15]:
            target = inside(graph(), minimum(15))
            covers, lowest = fifteen(c, reduced, target, price)
            put("reduced", 15, target, "기록에 붙인 값과 빠짐없는 분류")
            say(f"  15군의 마지막 단계: 남은 {covers:,}가지 모두 {lowest}쌍 이상")
    if programs:
        for k, parts, depth in ((2, 1, 0), (3, 7, 6), (4, 257, 10)):
            if k >= least:
                target = inside(graph(), minimum(k))
                nodes = branch(reduced["reduced"], k, target, programs["partition"], parts, depth, workers)
                put("reduced", k, target, "빠짐없는 분기")
                say(f"  {k}군: {target:,}쌍보다 적은 배치 없음 (갈래 {nodes:,})")
    for k in range(2, 19):                                           # 35쌍을 빼면 비적합 쌍은 많아야 35쌍 준다
        put("without35", k, best["reduced"][k][0] - 35, "기준 판정의 하한 - 35")
    return best
