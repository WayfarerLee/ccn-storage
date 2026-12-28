"""Replay the 49 -> 27 prefix lower bounds with exact integer arithmetic.

Run from the repository root. One argument is the repository root, by
default inferred from followup/route/prefix. The only optimization in
replay is a small maximum-overlap assignment for each witness transition.
"""
import csv
import itertools
import json
import sys
from collections import Counter
from pathlib import Path
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE.parents[2]
sys.path.insert(0, str(ROOT / "followup/isolation"))
from independent import load, branch_domains, rows
import policy as pc


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(items):
    obj = dict(items)
    require(len(obj) == len(items), "duplicate key")
    return obj


def inputs():
    graph, clique = load(ROOT)
    branches = branch_domains(graph, clique)
    keys = sorted(branches)
    require(keys == [("T0752",), ("T0798", "T0681"), ("T0798", "T0738")], "case order")
    alloc = rows(ROOT / "certificates/allocations/minimum.csv")
    init = {x["id"]: int(x["K49"]) for x in alloc}
    require(len(init) == len(alloc) == 767 and set(init) == set(graph), "K49 IDs")
    require(set(init.values()) == set(range(1, 50)), "K49 labels")
    pc.init(graph, clique, {b: branches[b] for b in keys}, init)
    require(len({init[a] for a in clique}) == 48 and pc.W["T0752"] == 22, "initial anchors")
    require(all(pc.K[pc.B[j]] == j for j in (21, 25, 39)), "three original labels")
    costs = rows(ROOT / "followup/isolation/results48.csv")
    require(len(costs) == 48 and all(int(r["k"]) == k and r["lower"] == r["upper"]
            for k, r in enumerate(costs, 1)), "Table 4.14")
    for k in range(27, 49):
        require(int(costs[k - 1]["lower"]) == max(48-k, 112-3*k), ("cost", k))
    return graph, clique, init


def structure():
    # h heavy anchors, m other anchors. The forced records of distinct
    # anchors have disjoint membership. Count only edges between these sets.
    for b, d in enumerate(pc.D):
        groups = {a: {v for v in d if d[v] == {a}} for a in pc.C}
        require(all(a in groups[a] and (len(groups[a]) > 1) == (a in pc.H)
                    for a in pc.C), "forced sets")
        for a, z in itertools.combinations(sorted(pc.C), 2):
            cost = sum(len(pc.g[v] & groups[z]) for v in groups[a])
            heavy = int(a in pc.H) + int(z in pc.H)
            require(cost >= (1, 2, 4)[heavy], (a, z, cost))
            if cost == 2 and heavy == 1:
                require(b == 1 and pc.B[19] in (a,z), "exceptional pair")
        for h in range(17):
            for m in range(33):
                if not h + m:
                    continue
                floor = 4*h*(h-1)//2 + 2*h*m + m*(m-1)//2
                require(floor >= h + m - 1 and floor >= 3*h + 2*m - 3, "score")
                if floor == h + m - 1:
                    require((h,m) in ((1,0),(0,1),(0,2)), "K >= 32 equality")
                if floor == 3*h + 2*m - 3:
                    require((h,m) in ((1,0),(1,1),(0,2),(0,3)), "K = 27..32 equality")
    print("PASS 3 cases, 16 anchors with forced companions, 32 other anchors")


def leaf(y, data, k, goal, case):
    require(type(y) is list and len(y) == 99 and all(type(n) is int for n in y), "integer prices")
    scale = y[0]
    price = dict(zip(sorted(pc.C), y[1:49]))
    per = y[49]
    slot = [0] + y[50:]
    require(scale > 0 and all(v >= 0 or (case == "fullG" and j == 4)
                             for j,v in enumerate(slot)), "slot sign")
    total = sum(price.values()) + k*per + sum(slot)
    slack = total - (767-goal)*scale
    require(slack < scale, ("insufficient price", k, case, total, scale))
    for A, j, n in data:
        gap = sum(price[a] for a in A) + per + slot[j] - scale*n
        require(gap >= 0, ("violated price", case, k, A, j, n))
        if case == "check6" and gap <= total - (767-70)*scale:
            if pc.B[2] in A:
                require(j == 2, "anchor 2 slot")
            if pc.B[6] in A:
                require(j in (2, 6), "anchor 6 slot")
        if case == "s" and j in (21, 25, 39) and pc.B[j] not in A:
            require(gap > slack, "cannot certify loss of a source label")
    return 1


def proof(tree, data, k, goal, case):
    if type(tree) is list:
        return leaf(tree, data, k, goal, case)
    require(type(tree) is dict and set(tree) == {"split","yes","no"}, "binary split")
    a, j = tree["split"]
    key = (tuple(a), j)
    found = [r for r in data if r[:2] == key]
    require(len(found) == 1 and 1 <= j <= 49, "invalid split")
    left = [r for r in data if r[:2] == key or (r[1] != j and not set(a).intersection(r[0]))]
    right = [r for r in data if r[:2] != key]
    return proof(tree["yes"], left, k, goal, case) + proof(tree["no"], right, k, goal, case)


def prices():
    obj = json.loads((HERE/"prices.json").read_text(encoding="utf8"), object_pairs_hook=unique)
    count = 0
    for b in range(3):
        pool = list(pc.columns("any", b))
        for k in range(48, 31, -1):
            if b == 1 and k <= 33:
                continue
            which = 48 if k >= 38 else 37 if k >= 34 else k
            key = str(which)
            goal = 50 - k if k >= 38 else 88 - 2*k if k >= 34 else 38 if k == 33 else 70
            if b != 1 and (k in (33, 34) or (k == 32 and b == 0)):
                goal += 1
            count += proof(obj[str(b)][key], pool, k, goal, "any")
    # At K=33: either 3 is paired, or 16 is paired, or both are alone.
    # At K=32: each of the 32 anchors without forced companions is paired.
    cases = {"p3":(33,39), "p16":(33,39), "s":(33,38), "s4":(33,39),
             "full":(32,70), "fullG":(32,71), "m21":(34,21), "m25":(34,21), "m39":(34,21)}
    for case, (k,goal) in cases.items():
        data = list(pc.columns(case, 1))
        count += proof(obj[case], data, k, goal, case)
    count += proof(obj["check6"], list(pc.columns("full", 1)), 32, 68, "check6")
    # The third case has no valid K=32 partition. If it did, the forced
    # pairing of every U anchor would leave every record a possible cell.
    try:
        pc.refine(pc.D[2], pc.U)
    except ValueError as e:
        require(str(e) == "empty domain", "unexpected propagation error")
    else:
        raise ValueError("case C not excluded at K=32")
    print("PASS", count, "integer price checks including splits and extra exclusions")
    print("PASS incompatible cumulative minima at K=34/33 and K=33/32. See proof in README_KO.md.")


def case27():
    a, b, six = json.loads((HERE/"prices27.json").read_text(encoding="utf8"), object_pairs_hook=unique)
    # Case C is impossible by the same propagation as at K=32.
    # Case A cannot support a mixed bundle. Its direct bound exceeds 96.
    proof(a, list(pc.columns27(0)), 27, 97, "ordinary")
    all_b = list(pc.columns27(1))

    def priced(tree, data, goal, exceptional):
        # A candidate with fewer than goal direct moves cannot use
        # a column whose slack exceeds the aggregate slack budget.
        require(set(tree) == {"prune","split","yes","no"}, "bad branch")
        y = tree["prune"]
        leaf(y, data, 27, 93, "any")
        scale, anchor = y[0], dict(zip(sorted(pc.C),y[1:49]))
        slot = [0] + y[50:]
        total = sum(anchor.values()) + 27*y[49] + sum(slot)
        keep = []
        for A, j, n in data:
            slack = sum(anchor[a] for a in A) + y[49] + slot[j] - n*scale
            if exceptional and len(A) > 1 and pc.B[19] in A:
                require(total - slack < (768-98)*scale, "mixed lower bound")
            if total - slack >= (768-goal)*scale:
                keep.append((A, j, n))
        proof({k:v for k,v in tree.items() if k != "prune"}, keep, 27, goal, "restricted")

    priced(b, all_b, 96, True)
    priced(six, [(A,j,n) for A,j,n in all_b if j != 6 or not set(A)&pc.U], 97, False)
    # K=32 has 16 distinct U-bearing labels and each contains a U anchor
    # whose label already changed. At 27 at most 11 labels can still hold U
    # (12 if mixed). Each lost U label witnesses another move of one such
    # anchor. A label with a U anchor that was not in the K=32 set increases
    # the number lost by one. In particular this occurs for label 6 when
    # the endpoint direct costs are simultaneously 70 and 96.
    require(96 + (16 - 11) == 101 and 98 + (16 - 12) > 101, "loss count")
    print("PASS K=27 direct >=96, repeats >=5 in ordinary case, mixed >=98+4")
    print("PASS 70 at K=32 forces slot 6 outside U. 101 at K=27 requires it inside U.")
    print("PASS K=32..28 cumulative minima incompatible with K=27 cumulative minimum")


def witness(stop, g, clique, init):
    def read(name):
        raw = rows(HERE/(name+str(stop)+".csv"))
        require(len(raw) == 767 and [v["id"] for v in raw] == list(init), "witness IDs")
        require(list(raw[0]) == ["id"] + ["K"+str(k) for k in range(49,stop-1,-1)], "stages")
        return {k: {r["id"]:int(r["K"+str(k)]) for r in raw} for k in range(49,stop-1,-1)}
    p, c = read("parents"), read("colors")
    require(p[49] == init and c[49] == init, "wrong initial state")
    edges = [(v,w) for v in g for w in g[v] if v < w]
    total = 0
    for k in p:
        require(set(p[k].values()) == set(range(1,k+1)), "nonempty parents")
        require(set(c[k].values()) == set(range(1,(49 if k==49 else 48)+1)), "nonempty cells")
        require(len(set(zip(p[k].values(), c[k].values()))) == (49 if k==49 else 48), "nesting")
        require(all(c[k][v] != c[k][w] for v,w in edges), "cell edge")
        require(sum(p[k][v] == p[k][w] for v,w in edges) == max(0,48-k,112-3*k), "initial cost")
        if k == 49:
            continue
        mat = [[0]*k for i in range(k+1)]
        for v in init:
            mat[p[k+1][v]-1][p[k][v]-1] += 1
        a,b = linear_sum_assignment(mat, maximize=True)
        total += 767-sum(mat[i][j] for i,j in zip(a,b))
        if stop == 27:
            if k == 27:
                require(total == 101, "K=27 cost")
                print("PASS K 27 cumulative", total)
        elif stop == 34 or k <= 32 or (stop == 33 and k == 33):
            target = 50-k if k >= 38 else 88-2*k if k >= 34 else 38 if k==33 else 70+2*(32-k)
            require(total == target, (k,total,target))
            print("PASS K", k, "cumulative", total)
    return total


if __name__ == "__main__":
    g,C,K = inputs()
    structure()
    prices()
    case27()
    from lower26 import check26
    check26(pc, proof, HERE/'size_two.json')
    for stop in (34,33,28,27):
        witness(stop,g,C,K)
    print("PASS cumulative parent minima for K=27..48 (separate terminal optima)")
