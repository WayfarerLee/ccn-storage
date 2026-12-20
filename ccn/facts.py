"""논문 본문에 적힌 주요 수치를 다시 계산한다. 표에 없는 값만 모았다."""
from collections import Counter
from fractions import Fraction
import numpy as np
from . import inventory, judgments
from .data import ALTERNATIVE, DATA, IDS, OFFICIAL, PAIR_LEVEL, minimum, table
from .graph import base, classes, graph
from .minimum import minimum_groups


def percent(a, b, digits=2):
    return f"{float(Fraction(100 * a, b)):.{digits}f}%"


def facts():
    """이름마다 다시 계산한 값(논문에 적힌 모양)"""
    out = {}
    # 자료의 선정
    count = [int(r["establishments"]) for r in table(DATA / "survey_counts.csv")]
    small = table(DATA / "survey_counts_small.csv")[0]                # 사업장이 3곳 이하인 물질은 합계만 있다
    rows = len(count) + int(small["substances"])
    if rows != int(small["last_rank"]) or len(count) + 1 != int(small["first_rank"]) or min(count) < 4:
        raise ValueError("두 파일의 순위가 이어지지 않습니다")
    total, run = sum(count) + int(small["establishments_total"]), np.cumsum(count)
    if count != sorted(count, reverse=True):
        raise ValueError("사업장 수의 순서가 아닙니다")
    first = int(np.argmax(20 * run > 19 * total)) + 1                # 누적 합이 95%를 처음 넘는 순위
    chosen = [x for x in count if x >= count[first - 1]]
    out["목록의 행"] = f"{rows:,}행"
    out["95%를 처음 넘는 순위"] = f"{first:,}번째"
    out["그때의 누적 합"] = f"{int(run[first - 1]):,}곳({percent(int(run[first - 1]), total)})"
    out["그 물질의 사업장 수"] = f"{count[first - 1]}곳"
    out["후보의 수"] = f"{len(chosen):,}건"
    out["후보의 사업장 수 합"] = f"{sum(chosen):,}곳"
    out["후보의 비율"] = percent(sum(chosen), total)
    rows = table(DATA / "candidates.csv")
    if [int(r["establishments"]) for r in rows] != chosen:
        raise ValueError("후보의 사업장 수가 목록과 다릅니다")
    kept = [r["decision"] == "included" for r in rows]
    for a, b in ((1, 100), (101, 300), (301, 600), (601, 1010)):
        out[f"{a}~{b}위에서 포함된 비율"] = percent(sum(kept[a - 1:b]), b - a + 1, 1)
    # 쌍의 등급
    n, m = len(IDS), base()
    up = m[np.triu_indices(n, 1)]
    level = Counter(up.tolist())
    out["기록"] = f"{n}건"
    out["쌍"] = f"{n * (n - 1) // 2:,}쌍"
    for k, name in ((0, "적합"), (1, "주의"), (2, "비적합")):
        out[f"{name} 쌍"] = f"{level[k]:,}쌍"
        out[f"{name} 쌍의 비율"] = percent(level[k], len(up))
    groups = {a for a, _ in PAIR_LEVEL}
    out["그룹"] = f"{len(groups)}종"
    out["그룹 쌍"] = f"{sum(a <= b for a, b in PAIR_LEVEL):,}쌍"
    for k, name in ((0, "적합"), (1, "주의"), (2, "비적합")):
        out[f"{name}한 그룹 쌍" if k != 1 else "주의가 필요한 그룹 쌍"] = f"{sum(a <= b and v == k for (a, b), v in PAIR_LEVEL.items()):,}쌍"
    out["공식 근거"] = f"{sum(OFFICIAL)}건"
    out["비적합 상대가 같은 부류"] = f"{len(classes(graph()))}개 부류"
    # 최소 군 수
    out["공식 근거의 기록만 쓴 최소 군 수"] = str(minimum_groups("official")[0])
    out["정의 근거의 기록만 쓴 최소 군 수"] = str(minimum_groups("definition")[0])
    out["공식 근거의 기록만 쓴 비적합 쌍"] = f"{minimum_groups('official')[1]:,}쌍"
    ends = [minimum_groups(f"definition cards {x}")[0] for x in ("min0", "max0")]
    out["정의 근거 13건의 카드를 바꿀 때의 최소 군 수"] = f"{ends[0]}에서 {ends[1]}까지"
    out["판정 조합"] = f"{2 ** len(ALTERNATIVE):,}가지"
    out["48군 배치의 최대 조합"] = f"{int(judgments.counts(minimum(48)).max())}쌍"
    # 모의 재고
    c = inventory.cases()
    pairs = sum(x["incompatible"] for x in c)
    out["모의 재고의 비적합 쌍"] = f"{pairs:,}쌍"
    out["모의 재고에서 모두 알 때 남는 쌍"] = f"{sum(x['optimum'] for x in c)}쌍"
    for name in ("문턱 조정 모형", "결합 모형(확장)"):
        out[f"모의 재고에서 {name}이 탐지한 쌍"] = f"{pairs - sum(x['models'][name]['missed'] for x in c)}쌍"
    return out
