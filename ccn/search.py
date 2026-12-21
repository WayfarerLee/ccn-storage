"""탐색 방법의 비교 실험 가운데 시도 횟수를 정한 1,200회를 다시 실행하여 저장된 결과와 견준다(C++ 컴파일러 필요)."""
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from .bounds import call, compiler
from .data import DATA, POSITION, table
from .graph import graph


def weights():
    """탐색에 쓴 172개 부류 사이의 비적합 쌍 수"""
    cls = [[POSITION[t] for t in r["members"].split(";")] for r in table(DATA / "search_classes.csv")]
    size, first = np.array([len(c) for c in cls]), [c[0] for c in cls]
    return graph()[np.ix_(first, first)] * np.outer(size, size)


def main(say, program, workers, strict=False):
    saved = {(int(r["groups"]), int(r["repeat"]), r["method"]): (int(r["incompatible"]), r["assignment"])
             for r in table(DATA / "search_runs.csv") if r["budget"] == "proposals_65536"}
    sizes, w = sorted({k for k, *_ in saved}), weights()
    with tempfile.TemporaryDirectory() as folder:
        program = program or (compiler(folder, ("search",)) or {}).get("search")
        if not program:
            say("C++ 컴파일러를 찾지 못하여 실행하지 않았습니다.")
            return 1

        def run(k):
            code, out = call(program, [len(w), k, 30, *w.ravel()])
            if code:
                raise RuntimeError(f"탐색 프로그램이 멈추었습니다: {code}")
            return [(k, *line.split()) for line in out.splitlines()]
        with ThreadPoolExecutor(workers) as pool:
            rows = [r for part in pool.map(run, sizes) for r in part]
    keys = {(k, int(rep), method) for k, rep, _, method, _, _ in rows}
    if len(rows) != 1200 or len(keys) != len(rows) or keys != saved.keys():
        say("1,200개의 고유한 실행 키와 저장된 조건이 일치하지 않습니다.")
        return 1
    same, value = Counter(), Counter()
    for k, rep, _, method, low, assignment in rows:
        a, b = saved[k, int(rep), method]
        value[method] += int(low) == a
        same[method] += (int(low), assignment) == (a, b)
    for m in ("SA", "TA", "TS", "ILS", "GLS"):
        say(f"  {m:<4} 240회 가운데 남은 쌍이 같은 실행 {value[m]}, 배치까지 같은 실행 {same[m]}")
    if len(rows) == len(saved) == sum(same.values()):
        say("1,200회 모두 저장된 배치와 같습니다.")
        return 0
    say("SA와 TA는 지수 함수를 쓰므로 계산기나 컴파일러가 다르면 일부 실행이 달라질 수 있습니다. 나머지 세 방법은 같아야 합니다.")
    return 0 if not strict and all(same[m] == 240 for m in ("TS", "ILS", "GLS")) else 1
