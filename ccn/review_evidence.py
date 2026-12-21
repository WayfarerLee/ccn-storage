"""공개 배치에서 32군의 일곱 경고와 22~26군의 격리 결과를 검산한다."""
from itertools import combinations

import networkx as nx
import numpy as np

from . import bounds, conflict, tables, warnings32
from .data import CERTIFICATES, GROUPS, IDS, ROOT, allocation, minimum, read_json
from .graph import graph, hazards, inside
from .tables import require


def _warnings():
    # 검증된 48건 집합들의 교집합 밖에는 최소 배치의 16쌍이 생길 수 없다.
    core = warnings32.core()
    require(len(core) == 32, "48건 집합들의 공통 기록 수")
    separate = warnings32.table()
    codes = [h for h in warnings32.CODES if separate[h][0] > 0]
    require(len(codes) == 7, "32군에서 피할 수 없는 경고의 종류 수")
    e = graph()
    direct = {(a, b): hazards(GROUPS[a], GROUPS[b]) for a, b in combinations(core, 2)}

    def score(labels):
        require(len(set(labels.tolist())) == 32 and min(labels) > 0, "32군의 군 번호")
        pairs = [p for p in direct if labels[p[0]] == labels[p[1]]]
        require(inside(e, labels) == len(pairs) == 16 and len({v for p in pairs for v in p}) == 32,
                "32군의 잔류 비적합 16쌍이 완전 짝짓기를 이루지 않습니다")
        counts = [sum(h in direct[p] for p in pairs) for h in codes]
        return {"I": len(pairs), "counts": counts, "total": sum(counts)}

    base = score(minimum(32))
    other = score(allocation("other", "warnings7_K32"))
    require(base["counts"] == [separate[h][2] for h in codes], "기본 배치의 경고별 수")
    # 같은 쌍에 붙은 같은 코드는 한 번만 세고, 서로 다른 코드는 각각 센다.
    g = nx.Graph()
    g.add_weighted_edges_from((a, b, len(s.intersection(codes))) for (a, b), s in direct.items())
    matching = nx.min_weight_matching(g)
    lower = sum(g[a][b]["weight"] for a, b in matching)
    require(len(matching) == 16 and lower == other["total"], "일곱 경고 합계의 하한과 달성값이 다릅니다")
    return {"k": 32, "codes": codes, "base": base, "warnings7_K32": other,
            "sum_of_minima": sum(separate[h][0] for h in codes), "joint_lower": lower,
            "scope": "기준 판정의 32군 비적합 최소 배치에서 일곱 직접 경고를 쌍별로 센 합계. 경고별 최솟값은 서로 다른 배치에서 얻을 수 있다."}


def _isolation():
    ks = range(22, 27)
    reduced = {"reduced": bounds.Reduced("reduced")}
    lower = {}
    for c in read_json(CERTIFICATES / "bounds.json"):
        if c["graph"] == "reduced" and set(c["groups"]).intersection(ks):
            lower.update(bounds.certificate(c, reduced)[0])
    rows = []
    for k in ks:
        base, plan = minimum(k), tables.final48(k)
        cells = allocation("other", f"final48_K{k}_cell")
        require(min(base) > 0 and min(plan) > 0 and min(cells) > 0 and len(set(zip(plan, cells))) == 48,
                f"{k}군의 군 번호 또는 모군별 구획 수")
        initial, bound, attained = tables.cost(k), conflict.lower(k), inside(graph(), plan)
        require(lower.get(k) == initial and initial < bound == attained, f"{k}군의 하한과 배치 대조 실패")
        rows.append({"k": k, "initial_lower": lower[k], "initial_I": initial,
                     "lower48": bound, "I48": attained, "delta": attained - initial,
                     "base_compartments": tables.cells(k)[2], "plan48_compartments": 48,
                     "union_base": tables.compartments("union", base),
                     "union_plan48": tables.compartments("union", plan)})
    return {"rows": rows, "scope": "모군을 유지하는 묶음 격리. 초기 비적합 최소와 48구획 조건부 최소는 기준 판정에서 검증했다. 총 구획 수와 13개 판정의 합집합 결과는 고정한 두 배치의 비교다."}


def collect():
    """값을 먼저 계산하고 공개 표의 대응 칸과 대조한다. 파일을 쓰지 않는다."""
    require(len(IDS) == len(set(IDS)) == 767, "기록 수 또는 중복 번호")
    warnings, isolation = _warnings(), _isolation()
    expected = {t["table"]: t["rows"] for t in read_json(ROOT / "expected" / "tables.json")}
    for t, fields in (("4.13", ("k", "initial_I", "base_compartments", "I48", "delta")),
                      ("4.18", ("k", "base_compartments", "plan48_compartments", "union_base", "union_plan48"))):
        got = [[str(r[f]) for f in fields] for r in reversed(isolation["rows"])]
        require(got == expected[t], f"Table {t}와 격리 검산 결과가 다릅니다")
    return {"warnings7": warnings, "isolation": isolation}
