"""python -m ccn check | prove | retrain | search"""
import argparse
import csv
import os
import sys
import tempfile
import time
from pathlib import Path
from .data import ROOT

RESULTS = ROOT / "results"


def say(text=""):
    print(text, flush=True)


def check(a):
    from .check import compare
    say("논문의 표를 다시 계산하여 칸마다 견줍니다.")
    _, bad, _ = compare(say, set(a.table) or None, None if a.table else RESULTS / "tables.csv")
    return 1 if bad else 0


def prove(a):
    from . import bounds
    from .tables import cost, without35
    say("비적합 쌍이 더 적은 배치가 없음을 확인합니다.")
    with tempfile.TemporaryDirectory() as folder:
        programs = None
        if not a.python:
            programs = {n: str(next(Path(a.programs).glob(n + "*"))) for n in ("price", "partition")} if a.programs else bounds.compiler(folder)
            say("C++ 검산 프로그램을 씁니다." if programs else "C++ 컴파일러를 찾지 못했습니다. 파이썬으로 10군 이상만 확인합니다.")
        found = bounds.lower_bounds(say, programs, workers=a.workers)
    rows, wrong, open_ = [], 0, []
    for name, actual in (("기준 판정", cost), ("35쌍 제외", without35)):
        low = found["reduced" if name == "기준 판정" else "without35"]
        for k in range(1, 50):
            value, how = low[k]
            if programs is None and k < 10 and value != actual(k):
                open_.append((name, k))
                rows.append([name, k, actual(k), "", "확인하지 않음(C++ 필요)"])
                continue
            wrong += value != actual(k)
            rows.append([name, k, actual(k), value, how])
    RESULTS.mkdir(exist_ok=True)
    with open(RESULTS / "bounds.csv", "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["judgment", "groups", "incompatible_pairs_of_allocation", "proved_lower_bound", "method"])
        w.writerows(rows)
    say(f"군 수 {len(rows)}가지: 하한과 배치가 같음 {len(rows) - wrong - len(open_)}, 다름 {wrong}, 확인하지 않음 {len(open_)}")
    return 1 if wrong else 0


def retrain(a):
    from .retrain import main
    return main(say, a.seed, a.workers)


def search(a):
    from .search import main
    return main(say, a.program, a.workers)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    p = argparse.ArgumentParser(prog="python -m ccn", description="화학물질 군 분류 연구의 재현 프로그램")
    half = max(1, (os.cpu_count() or 2) // 2)
    s = p.add_subparsers(dest="command", required=True)
    c = s.add_parser("check", help="논문의 표를 다시 계산하여 견준다 (약 30초)")
    c.add_argument("table", nargs="*", help="표 번호. 비우면 모두")
    c.set_defaults(run=check)
    c = s.add_parser("prove", help="최솟값의 하한을 확인한다 (C++ 컴파일러가 있으면 전체)")
    c.add_argument("--python", action="store_true", help="C++를 쓰지 않고 파이썬으로만 확인한다")
    c.add_argument("--programs", help="이미 만든 price, partition 프로그램이 있는 폴더")
    c.add_argument("--workers", type=int, default=half)
    c.set_defaults(run=prove)
    c = s.add_parser("retrain", help="예측 모형을 다시 학습한다 (scikit-learn 필요)")
    c.add_argument("--seed", type=int, default=20261103)
    c.add_argument("--workers", type=int, default=half)
    c.set_defaults(run=retrain)
    c = s.add_parser("search", help="탐색 방법의 비교 실험을 다시 실행한다 (C++ 컴파일러 필요)")
    c.add_argument("--program", help="이미 만든 search 프로그램")
    c.add_argument("--workers", type=int, default=half)
    c.set_defaults(run=search)
    a = p.parse_args()
    start = time.time()
    code = a.run(a)
    say(f"걸린 시간 {time.time() - start:.0f}초. " + ("맞지 않는 것이 있습니다." if code else "" if a.command in ("retrain", "search") else "확인한 값은 모두 맞습니다."))
    return code


if __name__ == "__main__":
    sys.exit(main())
