"""자료 읽기. 이 모듈은 저장소의 data/ 와 certificates/ 만 읽는다."""
import csv
import json
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CERTIFICATES = ROOT / "certificates"
LEVEL = {"Compatible": 0, "Caution": 1, "Incompatible": 2}          # 적합, 주의, 비적합
csv.field_size_limit(10 ** 7)


def table(path):
    """CSV 한 개를 사전의 목록으로 읽는다."""
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def numbers(text):
    """'1;10;100' -> frozenset({1, 10, 100})"""
    return frozenset(int(x) for x in text.split(";") if x)


MATERIALS = table(DATA / "materials.csv")
IDS = [r["id"] for r in MATERIALS]
POSITION = {t: i for i, t in enumerate(IDS)}
NAME = {r["id"]: r["name_ko"].split(";")[0].strip() for r in MATERIALS}
GROUPS = [numbers(r["groups"]) for r in MATERIALS]                   # 기준 판정의 반응성 그룹
OFFICIAL = [r["evidence"] == "official" for r in MATERIALS]
GROUP_NAME = {int(r["group"]): r["name_ko"] for r in table(DATA / "groups.csv")}
ALTERNATIVE = {r["id"]: numbers(r["alternative_groups"]) for r in table(DATA / "alternative_groups.csv")}   # 다른 판정이 가능한 13건

PAIR_LEVEL, PAIR_HAZARDS = {}, {}                                    # 그룹 쌍의 등급과 경고
for _r in table(DATA / "group_pairs.csv"):
    for _k in ((int(_r["group_a"]), int(_r["group_b"])), (int(_r["group_b"]), int(_r["group_a"]))):
        PAIR_LEVEL[_k] = LEVEL[_r["compatibility"]]
        PAIR_HAZARDS[_k] = frozenset(x for x in _r["hazards"].split(";") if x)


@lru_cache(maxsize=None)
def allocation(file, column):
    """certificates/allocations/ 의 배치 한 열. 767건의 군 번호(0은 대상이 아님)를 기록 순서대로 돌려준다."""
    import numpy as np
    rows = table(CERTIFICATES / "allocations" / f"{file}.csv")
    if [r["id"] for r in rows] != IDS:
        raise ValueError(f"{file}.csv 의 기록 순서가 materials.csv 와 다릅니다")
    v = np.array([int(r[column]) for r in rows])
    v.flags.writeable = False
    return v


def minimum(k):
    """군이 k개일 때의 기본 배치(비적합 최소)."""
    return allocation("minimum", f"K{k}")
