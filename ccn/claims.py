"""Deterministic public evidence map. Run python -m ccn.claims [--write]."""
import argparse
import ast
import csv
import io
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "CLAIMS.csv"
HEADER = ("한국어 제목", "제5판 ID", "계산판 표 ID", "데이터소스", "코드 함수", "검증서/증거", "명령어", "검증범위", "유형", "상태")
DASH = "—"
PRIVATE = "비공개 검증 제외"
CHECK = "python -m ccn check"
REVIEW = "python -m ccn.review"
PROVE = "python -m ccn prove"
FULL = "python -m ccn.edition5 --workers 8"
ANALYSIS = "python -m unittest tests.test_edition5_analysis"
SEARCH = "python -m unittest tests.test_edition5_search"
WEB = "python -m unittest tests.test_webapp tests.test_web_warnings"
AT = "ccn.edition5_analysis."
ST = "ccn.edition5_search."
DATA = "data/materials.csv | data/group_pairs.csv"
ALT = DATA + " | data/alternative_groups.csv"
MODEL = "data/prediction/cards.csv | data/group_pairs.csv"
COUNT = "data/survey_counts.csv | data/survey_counts_small.csv | data/candidates.csv"
RUN = "data/search_audit.csv"
TRIAL = "data/search_trials.csv"
COMPARE = TRIAL + " | data/search_runs.csv | data/search_classes.csv | " + DATA
BASE = "certificates/allocations/minimum.csv"
OTHER = "certificates/allocations/other.csv"
BOTH = BASE + " | " + OTHER
LOWER = "certificates/bounds.json"
BOUNDS = BASE + " | certificates/allocations/minimum_without35.csv | " + LOWER
CONFLICT = BOTH + " | certificates/conflict.json"
CHECK48 = "python -B followup/isolation/verify48.py . --workers 7 --full"
CODE48 = ("followup.isolation.verify48.main | followup.isolation.verify2_4.main | "
          "followup.isolation.verify4.main | followup.isolation.verify_exact5_11.verify | "
          "followup.isolation.cross5_11.main | followup.isolation.verify12_14.verify | "
          "followup.isolation.verify15.audit15")
FILES48 = " | ".join("followup/isolation/" + path for path in (
    "results48.csv", "cuts2_4.json", "witnesses_2_4.csv", "partition24.cpp", "exact4.json", "exact4.cpp",
    "bounds_exact5_11.csv", "exact5_11.json", "price_exact5_11.cpp", "cross5_11.cpp", "rejected5.json",
    "witnesses_5_11.csv", "exact12_14.json", "exact12_14.cpp",
    "search/witnesses_12_15.csv", "prices15.json", "prices.json", "intervals.csv",
    "witnesses_16_21.csv")) + " | followup/sequence/00_source/refinements.csv | certificates/bounds.json"
COLOR = "certificates/minimum_groups.json | certificates/allocations/minimum_groups.csv"
WARNING = "certificates/cliques48.json | certificates/allocations/warnings_K32.csv"
EVENTS = "certificates/rg48_events.csv | certificates/rg48_bounds.json | certificates/rg48_witnesses.csv"
RG48 = "ccn.rg48.audit | ccn.rg48_bounds.check | ccn.rg48_witnesses.check | ccn.rg48_covers.verify_prices"
RULE = "data/group_pairs.csv"
REF = "data/reference_schemes.csv"
AUX = "tests/test_edition5_analysis.py"
LOG = "tests/test_edition5_search.py"
COUNTS = {"1": 5, "2": 7, "3": 21, "4": 48, "5": 1, "가": 3, "나": 2, "다": 3, "라": 3, "마": 3}
RENUMBER = {"2.5": "2.6", "3.11": "3.15"}


def _ensure(ok, reason):
    if not ok:
        raise ValueError(reason)


def _read(path):
    return json.loads((ROOT / path).read_text(encoding="utf-8"))


def _calculators():
    """Inspect registrations without loading solvers or invoking a calculation."""
    source = (ROOT / "ccn/tables.py").read_text(encoding="utf-8-sig")
    found = {}
    for f in ast.parse(source).body:
        if isinstance(f, ast.FunctionDef):
            for d in f.decorator_list:
                if isinstance(d, ast.Call) and getattr(d.func, "id", None) == "reproduces":
                    number = ast.literal_eval(d.args[0])
                    _ensure(number not in found, "Duplicate table registration")
                    found[number] = "ccn.tables." + f.name
    return found


# Edition-five number -> inputs, evidence and scope. Blank evidence means a direct calculation.
DIRECT = {
    "1.4": (REF, "", "공개 군별 집계로 지수와 쌍 수를 재집계. 원자료의 군 소속은 제외"),
    "2.2": ("ccn/tables.py", "", "여섯 정점 예시에서 두 군으로 나누는 31가지 비교"),
    "2.6": ("ccn/tables.py", "", "다섯 예시의 간선 수와 단독·묶음 추가 칸 산정"),
    "3.3": ("data/candidates.csv", "", "근거 구분별 포함·제외 집계. 선정의 타당성은 제외"),
    "3.4": ("data/candidates.csv", "", "제외 범주와 사업장 수 합계. 사유 서술은 제외"),
    "3.5": ("data/materials.csv | data/same_cas_cards.csv", "", "연결된 카드의 그룹 집합과 자료 내 분류 집계. 동일성 재판정은 제외"),
    "3.6": (DATA + " | data/groups.csv", "", "예시의 조합별 등급과 대표 등급 대조"),
    "3.7": (ALT, COLOR, "각 판정 조건의 대상 수와 조합 수"),
    "3.9": (RULE, "", "비적합 그룹 쌍의 코드별 횟수. 한 쌍에 여러 코드 허용"),
    "3.15": (ALT, BASE + " | " + LOWER + " | certificates/price_records.json",
             "30~34군의 두 하한과 기본 배치. 27~31군 원고 135건과 공개 134건의 가중치·최댓값 대조"),
    "4.1": (DATA + " | data/groups.csv", "", "같은 그룹 구성 안의 비적합 쌍 집계"),
    "4.2": (ALT, COLOR, "개별 변경의 증감과 색수. 전체 조합에서 48·49군 구분 조건도 검사"),
    "4.3": (ALT, COLOR, "명시된 카드·그룹 변경 시나리오의 색수"),
    "4.5": (DATA, BOUNDS, "두 판정의 달성값과 증감. 하한은 별도 prove 명령"),
    "4.6": (COMPARE, BASE, "공개 최종 배치의 도달 수와 초과량 중앙값. 탐색 경로·실측 시간 제외"),
    "4.7": (DATA, BASE, "저장된 기본 배치의 군별 잔류와 관련 기록 수"),
    "4.8": (DATA, BASE + " | " + EVENTS + " | " + LOWER, "개정 본표 449·851·0. 최초 446·836·18은 이력. 전체 검산은 기존 M/A 전제 및 I* 하한 포함"),
    "4.9": (DATA, BASE + " | " + WARNING, "32군의 코드별 최솟값·최댓값과 경고 회피. 각 극값의 동시 달성은 별도"),
    "4.10": (DATA, BOTH, "고정한 두 배치에서 단독·묶음 격리 칸 수"),
    "4.11": (ALT, COLOR, "분리 조건별 클리크와 채색. 단독 분리 수 포함"),
    "4.12": (DATA, BASE, "기본 배치의 완전 격리에 드는 칸 수"),
    "4.13": (DATA, CONFLICT, "22~26군에서 48구획 조건 하한과 저장 배치의 일치"),
    "4.14": (DATA, CONFLICT, "1군과 27~48군에서 동시 달성. 2~26군에서 충돌. 1~48군의 조건부 하한과 실현 배치가 일치"),
    "4.15": (DATA, BOTH, "23군 두 배치의 추가 칸 예산별 잔류. 정수계획 결과"),
    "4.16": (DATA, BOTH, "22~26군 고정 두 배치의 우선순위 전환점"),
    "4.17": (DATA, BASE, "한 칸·한 군 추가 시 선택과 배치 변화 비교"),
    "4.18": (ALT, BOTH, "기본·48구획안의 기준 및 합집합 그래프별 구획 수"),
    "4.19": (DATA, BOTH, "두 3군 배치의 구성·등급·군별 지수"),
    "4.20": (DATA, BOTH, "3~8군의 두 배치 지수와 잔류. 3군 평균 최솟값은 추가 검산. 4~8군의 전역 최소성은 제외"),
    "4.21": (REF, "", "공개된 일곱 방식의 군별 집계값으로 지수와 순위 대조"),
    "4.22": (DATA, BASE + " | certificates/allocations/one_cell.csv", "추가 칸으로 이동한 뒤의 등급과 지수"),
    "4.24": (MODEL, "", "저장 예측의 물질·쌍 분류. 외부 평가와 재학습 제외"),
    "4.25": (MODEL, "", "오류 유형별 가상 정정 후 모의 재고 잔류"),
    "4.26": (MODEL, "", "확인 전에 고정한 순서별 잔류. 사후 최선은 비교 기준"),
    "4.27": (ALT, BASE, "기본 배치의 조합별 최악 잔류와 변화량"),
    "4.28": (ALT, BOTH + " | " + COLOR, "40군 배치의 조합별 잔류와 최선값 초과"),
    "4.29": (ALT, BASE, "여덟 기록의 변경 수·이동안별 모군 내부 잔류"),
    "4.33": (ALT, BASE, "같은 모군의 세 대안별 기준·최악 관계"),
    "4.38": (ALT + " | data/prediction/cards.csv", BOTH, "고정 사례의 단계별 비교. 해석·일반화 제외"),
    "가.1": (DATA, LOWER, "제5판 24행·6열 중 가격합·한도·벌점의 수치 43칸. 하한은 별도 증명"),
    "가.2": (DATA, LOWER, "35쌍 제외 판정의 가격합·한도 네 행. 하한은 별도 증명"),
    "가.3": (ALT, COLOR + " | certificates/conflict.json", "일부 결과와 격리 하한 계수. 증명 수준·다른 카드의 전 범위 보장은 제외"),
    "나.1": (DATA, BOUNDS, "1~49군 두 판정의 달성값과 기본 잔류. 하한은 별도 증명"),
    "나.2": (DATA, BASE, "1~49군의 기본 배치에서 격리 칸과 지수"),
    "다.1": ("data/groups.csv | data/materials.csv", "", "목록과 그룹별 빈도의 일치. 명칭의 화학적 적절성은 제외"),
    "다.2": (ALT, WARNING, "식별정보 열을 제외한 6열의 목록·차수·표시 대조. 물질 동일성 검증은 제외"),
    "다.3": (DATA + " | data/same_cas_cards.csv", COLOR, "다른 카드를 한 건씩 적용한 쌍 수 변화와 색수"),
    "라.2": (MODEL, "", "양방향 한쪽 예측과 하향 유형·단일 및 복수 그룹별 일치"),
    "라.3": (MODEL, "", "가림·예산별 모의 재고 집계. 독립 현장 자료 검증 제외"),
}

# No calculation-table counterpart. A related numerical experiment is marked separately.
OTHER_TABLES = {
    "1.1": ("연구 질문", "연구 설계"), "1.2": ("계획과 수행 범위", "계획서와의 대조"),
    "1.3": ("공간 계산 선행연구", "문헌 비교"), "1.5": ("연구 질문별 차별점", "문헌 해석"),
    "2.1": ("분리 판정 자료", "문헌 비교"), "2.3": ("그래프 개념", "용어 해설"),
    "2.4": ("담금질 인자", "인자 정의"), "2.5": ("탐색별 악화 이동 처리", "기법 설명"),
    "2.7": ("방법별 사용 위치", "문서 구성"),
    "3.1": ("실험 설계와 측정량", "설계 개요"), "3.2": ("자료 구성과 용도", "자료 계보"),
    "3.8": ("연구 용어", "정의"), "3.10": ("단계별 초기화와 반복", "초기 배치 구성 과정 제외"),
    "3.11": ("담금질 설정", "선정 사유와 내부 이동 경로 제외"),
    "3.12": ("온도와 수용 확률", "이론적 확률과 관측 수용률 구분"),
    "3.13": ("예비 실험", "예비 실행 자료 미포함"),
    "3.14": ("추가 탐색 설정", "독립 시작의 저장 결과만 검토"),
    "3.16": ("탐색 비교 조건", "고정 시도와 제한시간 조건 구별"),
    "3.17": ("평균 지수 탐색 설정", "이전 실행 경로 미포함"),
    "3.18": ("그룹 예측 설정", "원구조에서 특징 생성하는 단계 제외"),
    "3.19": ("확인 순서 실험 조건", "모의 실험의 개수와 분할 수"),
    "3.20": ("확인 전략", "계산 구현과 설계 서술 구분"),
    "3.21": ("검증 단계 구분", "증거 평가 기준"),
    "4.4": ("참조 자료 구성", "구성 설명"), "4.23": ("평가 지표별 한계", "해석"),
    "4.30": ("조회 범위", "기능 시험과 화면 설명 구분"),
    "4.31": ("단계별 기록 항목", "절차 제안"), "4.32": ("공간 조건별 대응", "절차 제안"),
    "4.34": ("잔류 재발 원인", "사례별 재발 근거 미포함"),
    "4.39": ("단계별 측정 범위", "연구 해석"), "5.1": ("제한점과 과제", "연구자 판단"),
    "라.1": ("예측 모형의 조건", "재학습은 저장 특징에서 시작"),
    "마.1": ("연구 도구 사용", "사용 이력"), "마.2": ("연구 경과", "연혁"),
    "마.3": ("연구 정정 기록", "변경 이력"),
}


PARTIAL = {
    "3.10": (RUN, ST + "_annealing", LOG, SEARCH),
    "3.11": (RUN, ST + "_annealing", LOG, SEARCH),
    "3.12": (RUN + " | " + DATA, ST + "_annealing", LOG + " | " + BASE, SEARCH),
    "3.14": (TRIAL + " | " + DATA, ST + "_independent", LOG + " | " + BASE, SEARCH),
    "3.16": (COMPARE, ST + "_comparison", LOG + " | " + BASE, SEARCH),
    "3.18": (MODEL + " | data/prediction/features.npz", "ccn.retrain.main", "ccn/retrain.py", "python -m ccn retrain"),
    "3.19": (MODEL, AT + "_information", AUX, ANALYSIS),
    "3.20": (MODEL, "ccn.inventory.one", "expected/tables.json", CHECK + " 4.26 라.3"),
    "4.30": (ALT, "webapp.build.build", "tests/test_web_warnings.py | tests/test_webapp.py", WEB),
    "라.1": (MODEL + " | data/prediction/features.npz", "ccn.retrain.main", "ccn/retrain.py", "python -m ccn retrain"),
}

# Only source numbers are linked. This map never certifies an image or a caption.
FIGURES = {
    "1.1": ("연구 질문의 위치", "", "개념도"),
    "1.2": ("연구 수행 순서", "", "절차도"),
    "1.3": ("공간 조건별 비교", "", "가상 예시의 도해"),
    "2.1": ("다섯 물질의 군 분할 예", "", "설명용 그래프"),
    "3.1": ("후보에서 분석 자료까지", "3.3", "선정 집계 일부"),
    "3.2": ("단독 격리와 묶음 격리", "", "설명용 도해"),
    "4.1": ("근거별 쌍 등급 분포", "", "전체 건수에 대한 본문 검사로 근거별 층화는 확인되지 않음"),
    "4.2": ("판정과 최소 군 수", "4.11", "표에 대응하는 조건의 색수"),
    "4.3": ("군 수와 잔류 쌍", "나.1", "군 수별 기본값"),
    "4.4": ("두 그룹의 배치 변화", "", "개별 위치·도해 대조 미포함"),
    "4.5": ("묶음 격리 구획 수", "나.2", "군 수별 구획 수"),
    "4.6": ("초기 선택과 최종 구획의 충돌", "4.13", "저장한 두 배치 사이의 차이"),
    "4.7": ("3군 배치의 구성과 지수", "4.19", "배치별 집계"),
    "4.8": ("잔류 비적합과 평균 지수", "나.2", "기본 배치 지수"),
    "4.9": ("32군 두 배치의 경고 비교", "", "일곱 경고의 합과 개별 횟수"),
    "4.10": ("모의 재고의 탐지와 잔류", "4.25", "모형별 누락·잔류 수"),
    "4.11": ("정보 확인량과 잔류", "라.3", "가림·확인 예산별 값"),
    "4.12": ("여덟 기록의 두 격리안", "4.29", "모군 내부 잔류"),
    "4.13": ("조회 화면 예시", "", "화면 자체는 미대조. 공개판 기능만 시험"),
    "4.14": ("단계별 보류 조건", "", "절차도"),
    "4.15": (PRIVATE, "", PRIVATE),
}


def _row(title, v5, table, source, function, evidence, command, scope, kind, status):
    return [title, v5, table, source, function, evidence, command, scope, kind, status]


def _omit(v5, kind, title=PRIVATE, reason=PRIVATE):
    return _row(title, v5, DASH, DASH, DASH, DASH, DASH, reason, kind, PRIVATE if title == PRIVATE else "미검증")


def _tables():
    expected = _read("expected/tables.json")
    funcs = _calculators()
    titles = {t["table"]: t["title"] for t in expected}
    mapping = {RENUMBER.get(k, k): k for k in titles}
    _ensure(len(expected) == len(mapping) == 49 and mapping.keys() == DIRECT.keys()
            and titles.keys() == funcs.keys(), "Public table IDs differ from the edition map")
    with (ROOT / "followup/manuscript/index.csv").open(encoding="utf-8-sig", newline="") as fp:
        integrated = {x["table"]: x for x in csv.DictReader(fp)}
    _ensure(set(integrated) == {f"Table 4.{n}" for n in range(40, 49)}, "Missing supplemental table")
    for chapter, count in COUNTS.items():
        for sequence in range(1, count + 1):
            n = f"{chapter}.{sequence}"
            key = "Table " + n
            if key in integrated:
                x = integrated[key]
                scope = {
                    40: "지정한 49군 출발점과 48구획 조건의 연속 경로",
                    41: "이동 최소와 격리 전 비적합 최소를 구분. 56쌍 경로의 이동량은 실현값",
                    42: "첫 48칸, 25개 폐쇄군, 잔류 23군, 묶음 단위 직접 이동에 한정",
                    43: "모군과 내부 묶음 고정. 각 예산별로 다시 선택",
                    44: "익명 카드 빈도에서 등급 재계산. 등록번호 원천 대조 제외",
                    45: "7조건 5500회. 최소 구획의 하한과 실제 배치 대조",
                    46: "동일 이동량, 격리 전 I와 C. 각 열은 개별 중앙값",
                    47: "원 실험과 사후 교환. 100장 조건의 반례 포함",
                    48: "추가 249회는 기존 표본. 75회 배치 수정은 중복",
                }[sequence]
                source = DATA if sequence <= 43 else "followup/random/population.csv | followup/random/rules.csv | followup/random/design.json"
                fn = "followup.sequence.review.main" if sequence <= 43 else "followup.random.review.main"
                yield _row(x["title"], key, DASH, source, fn + " | followup.tables.tables",
                           x["source"] + " | " + x["csv"], "python -B followup/reproduce.py",
                           scope, "표", "통합판 재현")
            elif n in ("4.35", "4.36", "4.37"):
                yield _omit(key, "표")
            elif n in DIRECT:
                k = mapping[n]
                title = titles[k] if n != "4.20" else "비적합 최소 배치와 평균 최소화안의 비교"
                source, evidence, scope = DIRECT[n]
                fn, command = funcs[k], CHECK + " " + k
                if n == "3.15":
                    fn += " | ccn.price_trace.verify"
                    command += " && python -m ccn.price_trace"
                elif n == "4.8":
                    fn, command = fn + " | " + RG48 + " | ccn.followup.event_rows", FULL
                    evidence += " | followup/events/events.csv | followup/events/witnesses.csv | followup/adjudication/table4_8.csv"
                elif n == "4.14":
                    fn, command = fn + " | " + CODE48, CHECK48
                    evidence += " | " + FILES48
                elif n in ("4.5", "가.1", "가.2", "나.1"):
                    fn += " | ccn.bounds.lower_bounds"
                    command += " && " + PROVE
                yield _row(title, key, k, source, fn, evidence or "expected/tables.json",
                           command, scope, "표", "계산판 대응")
            else:
                title, reason = OTHER_TABLES[n]
                if n in PARTIAL:
                    yield _row(title, key, DASH, *PARTIAL[n], reason + ". 원표 전체 대조 제외", "표", "관련 계산")
                else:
                    yield _omit(key, "표", title, reason + " 항목으로 계산 대조 제외")


def _figures(tables):
    related = {r[1]: r for r in tables}
    for number, (title, target, reason) in FIGURES.items():
        key = "Fig. " + number
        if target:
            link = related["Table " + target]
            meta = link[3:7]
            reason = "표 " + target + " 관련 수치만 연결. " + reason
        elif number == "4.9":
            meta = [DATA, "ccn.review_evidence._warnings", BOTH + " | " + WARNING, REVIEW]
        elif number == "4.13":
            meta = list(PARTIAL["4.30"])
        else:
            yield _omit(key, "그림", title, reason)
            continue
        yield _row(title, key, DASH, *meta, reason + ". 그림 자체 미검증", "그림", "관련 계산")


def _facts():
    # Group by the semantic keys, not JSON order. Text IDs identify the map entry.
    ranks = [f"{a}~{b}위에서 포함된 비율" for a, b in ((1, 100), (101, 300), (301, 600), (601, 1010))]
    selection = ["목록의 행", "95%를 처음 넘는 순위", "그때의 누적 합", "그 물질의 사업장 수",
                 "후보의 수", "후보의 사업장 수 합", "후보의 비율", *ranks]
    pairs = ["기록", "쌍", *[k + suffix for k in ("적합", "주의", "비적합") for suffix in (" 쌍", " 쌍의 비율")]]
    groups = ["그룹", "그룹 쌍", "적합한 그룹 쌍", "주의가 필요한 그룹 쌍", "비적합한 그룹 쌍"]
    subsets = ["공식 근거의 기록만 쓴 최소 군 수", "정의 근거의 기록만 쓴 최소 군 수", "공식 근거의 기록만 쓴 비적합 쌍"]
    simulations = ["모의 재고의 비적합 쌍", "모의 재고에서 모두 알 때 남는 쌍",
                   "모의 재고에서 문턱 조정 모형이 탐지한 쌍", "모의 재고에서 결합 모형(확장)이 탐지한 쌍"]
    sections = [
        ("3.2", selection, COUNT, "", "공개 순위와 집계로 선정 계산. 원조사 재수집 제외"),
        ("4.1", pairs, DATA, "", "고정한 기록의 모든 서로 다른 두 기록 조합"),
        ("2.3", groups, RULE, "", "자기 조합을 포함하는 그룹 쌍"),
        ("3.3", ["공식 근거"], "data/materials.csv", "", "공개된 근거 분류의 개수"),
        ("3.6", ["비적합 상대가 같은 부류"], DATA, "", "비적합 이웃이 동일한 기록 분류"),
        ("4.1", subsets, DATA, COLOR, "근거별 부분집합의 클리크와 채색"),
        ("4.1", ["정의 근거 13건의 카드를 바꿀 때의 최소 군 수"], ALT, COLOR, "저장된 양 끝 조합만 확인"),
        ("4.5", ["판정 조합"], ALT, "", "두 선택이 독립적으로 가능한 조합 수"),
        ("4.5", ["48군 배치의 최대 조합"], ALT, BASE, "48군 기본 배치에서 조합별 최대 잔류"),
        ("4.5", simulations, MODEL, "", "모의 재고에 한정한 저장 예측의 평가"),
    ]
    want = _read("expected/text.json")
    keys = [key for _, items, *_ in sections for key in items]
    _ensure(len(keys) == len(want) == 36 and set(keys) == set(want), "Text claim key mismatch")
    serial = 0
    for section, names, data, proof, scope in sections:
        for name in names:
            serial += 1
            yield _row(name, f"본문 {section} / B{serial:02d}", DASH, data, "ccn.facts.facts",
                       (proof + " | " if proof else "") + "expected/text.json", CHECK,
                       scope + ". 한국어 제목은 계산판 본문 키", "본문", "계산판 대응")


def _additional():
    claims = [
        ("4.1", "최소 군 수 증명서 전수", ALT, "ccn.minimum.minimum_groups", COLOR, REVIEW,
         "171개 명시 조건에서 클리크와 분리 배치의 크기 비교"),
        ("4.2", "두 판정의 최솟값 검산", DATA, "ccn.bounds.lower_bounds", BOUNDS, PROVE,
         "기준과 35쌍 제외의 1~49군 하한과 배치값. 전체 검사는 컴파일러 필요"),
        ("4.2", "감소 사건의 판본별 분류", DATA, RG48, BASE + " | " + EVENTS + " | " + LOWER, FULL,
         "1,300건의 하한·회피 증거. 제5판 446·836·18과 공개판 d13a043의 446·850·4는 별도 집계"),
        ("4.2", "32군 일곱 경고의 공동 하한", DATA, "ccn.review_evidence._warnings", WARNING + " | " + BOTH, REVIEW,
         "경고별 합계와 공동 최소 달성 배치를 구별"),
        ("4.3", "22~26군의 격리 목표 충돌", ALT, "ccn.review_evidence._isolation", CONFLICT + " | " + LOWER, REVIEW,
         "48구획 제약에서 초기 최소 초과량과 두 고정 배치 비교"),
        ("3.6", "모의담금질 단계와 온도", RUN + " | " + DATA, ST + "_annealing", LOG + " | " + BASE, SEARCH,
         "1,175회 시드·시작 및 종료 온도·시도 수. 저장 카운터 검산"),
        ("3.6", "교란 이동 횟수", RUN, ST + "_annealing", LOG, SEARCH,
         "4회 이동 1,133건, 미달 42건 중 0회 23건. 경로 재실행 제외"),
        ("3.6", "이론 확률과 관측 수용률", RUN + " | " + DATA, ST + "_annealing", LOG + " | " + BASE, SEARCH,
         "시작 시점의 가정별 확률과 실행 전체의 악화 수용률을 분리"),
        ("4.2", "독립 시작에서 기준값 도달", TRIAL + " | " + DATA, ST + "_independent", LOG + " | " + BASE, SEARCH,
         "43개 군 수 중 담금질 20개와 두 방법의 합집합 22개. 기록한 점수 대조"),
        ("4.2", "다섯 탐색 방법의 예산별 비교", COMPARE, ST + "_comparison", LOG + " | " + BASE, SEARCH,
         "2,400회 시작 점수와 공개 최종 배치를 채점. 실제 시간과 탐색 경로 제외"),
        ("4.5", "예측 정밀도와 한쪽 예측", MODEL, AT + "_prediction", AUX, ANALYSIS,
         "같은 평가 묶음 안에서 양쪽과 한쪽 예측의 분모를 구별"),
        ("4.5", "확장 결합과 기본 결합의 차이", MODEL, AT + "_prediction", AUX, ANALYSIS,
         "세 시드별 완전 일치와 탐지 차이. 공통 판정과 한 모형만 판정한 쌍을 구분"),
        ("4.5", "구조 묶음 재표집", MODEL, AT + "_bootstrap", AUX, ANALYSIS,
         "1,000회 분위 구간과 같은 묶음 내부 쌍의 가중 방식별 민감도"),
        ("4.5", "등급 변동 순서와 무작위 확인", MODEL, AT + "_information", AUX, ANALYSIS,
         "25개 모의 재고에서 우위·동률·열위 20·4·1과 참조 최솟값 대비 초과량 감소 95.50%"),
        ("4.5", "가림 조건별 개선과 악화", MODEL, AT + "_information", AUX, ANALYSIS,
         "12,375개 가림에서 확인 1~3건을 각각 확인 전과 비교. 독립 표본으로 세지 않음"),
        ("4.5", "동률 배치 선택의 민감도", MODEL, AT + "_information", AUX, ANALYSIS,
         "모두 가린 경우 두 전략의 첫 해와 동률 평균 비교"),
        ("4.5", "모든 기본 배치의 대안 위험 관계", ALT, AT + "_alternatives", AUX + " | " + BASE, ANALYSIS,
         "49개 배치와 8,192개 가정. 직접 경고와 전체 경고를 구별"),
        ("4.5", "여덟 기록의 방향 있는 분할", ALT, AT + "_isolation23", AUX + " | " + BASE, ANALYSIS,
         "254방향을 열거해 잔류·최악 직접 경고와 모군 및 전체에서의 무충돌 가정 수 대조"),
        ("4.6", "조회 도구의 대안 판정 보류", ALT, "webapp.build.build", "tests/test_web_warnings.py", WEB,
         "기준 및 대안 조합의 등급·직접 경고·부가 경고와 일부 표시 사례. Node.js 필요"),
        ("4.2", "표 4.8 최종 네 사건과 전체 분류", DATA, "ccn.followup.event_rows | followup.events.prove.score",
         EVENTS + " | " + BASE + " | " + LOWER + " | followup/events/events.csv | followup/events/witnesses.csv",
         "python -m ccn.followup --slow", "네 사건의 극값과 449·851·0을 검산. 기존 446건의 전제는 전체 명령"),
        ("4.3", "표 4.14 최종 48구획 조건의 최소 초기 비용", DATA,
         "followup.isolation.verify21.prove | followup.isolation.crosscheck.work | followup.isolation.verify_prices.check_price | followup.isolation.exclude.exclude",
         CONFLICT + " | followup/isolation/intervals.csv | followup/isolation/prices.json | followup/isolation/witnesses_16_21.csv",
         "python -m ccn.followup", "16~21군 195·162·135·111·92·77쌍. 초기 군을 유지하는 기준 판정에서 각 하한과 실제 배정 대조"),
        ("4.3", "정의 근거 208건과 여섯 기록의 판정 대안", ALT + " | data/same_cas_cards.csv",
         "followup.sensitivity.verify.verify", COLOR + " | " + BOTH + " | followup/sensitivity/cases.csv | followup/sensitivity/certificates.json",
         "python -m ccn.followup", "공개 근거와 카드 연결, 64가지와 두 배치의 2,944개 군별 증명. 독립 화학 판정은 제외"),
        ("4.3", "1~48군에서 모군을 유지한 완전 분리와 초기 비용", DATA, CODE48,
         CONFLICT + " | " + FILES48, CHECK48,
         "2·3군은 28,871·13,146쌍, 12~14군은 465·370·302쌍. 4~11군은 7,560·4,623·2,992·2,042·1,474·1,103·804·599쌍으로 확정"),
        ("4.8.4", "49군 고정 출발과 단계별 48구획 조건부 최적 배치의 누적 이동", DATA + " | " + BASE,
         "followup.route.verify.main | followup.route.route_data.costs | followup.route.prefix.verify.case27 | "
         "followup.route.suffix.suffix.solve | followup.route.projection.families | followup.route.temporal.verify_temporal.verify | "
         "followup.route.middle.middle.solve | followup.route.bridge.audit",
         "followup/route/results.csv | followup/route/internal.csv | followup/route/route.csv | followup/route/bridge.json | "
         "followup/route/prefix/prices.json | followup/route/prefix/prices27.json | followup/route/prefix/size_two.json | "
         "followup/route/prefix/parents23.csv | followup/route/prefix/colors23.csv | followup/route/temporal/witness_14.csv | "
         "followup/route/README_KO.md | followup/isolation/results48.csv",
         "python -B followup/route/verify.py --workers 6 --full",
         "27~48군의 22개 종료점별 최소 이동 확정. 1군까지 1,613~1,804건. 내부 칸 변경 별도"),
        ("3.3", "근거별 기록과 비적합 쌍, 두 가지 13건", DATA + " | data/same_cas_cards.csv | data/alternative_groups.csv",
         "followup.adjudication.check.inputs", COLOR + " | certificates/allocations/minimum_groups.csv",
         "python -B followup/adjudication/check.py", "판정의 검토 범위와 카드 비교. 화학적 정확도는 미측정"),
        ("4.2", "개정 Table 4.8과 사건의 판본별 변화", DATA + " | " + EVENTS, "followup.adjudication.check.current_table",
         "followup/adjudication/table4_8.csv | followup/events/events.csv",
         "python -B followup/adjudication/check.py", "사건별 상태 변화와 개정 본표. 증명 전제는 전체 검산 참조"),
        ("4.2", "5·6군 자유 하한의 원 그래프 재검산", DATA, "followup.free56.verify.main",
         "followup/free56/check.cpp | certificates/bounds.json | " + BASE,
         "python -B followup/free56/verify.py --workers 4 --test", "기존 가중치 사용. 다른 탐색으로 상한 부등식과 배치 대조"),
        ("4.4", "3군 평균 혼재위험지수의 하한과 달성 배치", DATA, "followup.mean.verify.run",
         "followup/mean/mean3.npz | " + BOTH, "python -B followup/mean/verify.py .",
         "고정 판정 3군의 평균 최솟값. 4·5군 배치는 비용만 대조"),
        ("4.8.4", "모군 축소 경로의 주의 쌍과 비교 기준", DATA + " | followup/route/route.csv",
         "followup.tradeoff.verify.routes", "followup/tradeoff/stages.csv | followup/tradeoff/comparators.csv",
         "python -B followup/tradeoff/verify.py", "격리 전후 주의 쌍과 선택된 연결의 이동. 의무 증가량은 아님"),
        ("4.9.3", "7장 모의 재고의 사후 반례", "followup/random/population.csv | followup/random/rules.csv",
         "followup.tradeoff.verify.experiment", "followup/tradeoff/README_KO.md",
         "python -B followup/tradeoff/verify.py", "기존 5,500회와 별도. 유리한 방향이 매번 보장되지 않음"),
        ("4.2", "2·3군 자유 하한 보충 검산", DATA, "followup.free24.replay.main",
         "followup/free24/check.cpp | " + BASE, "python -B followup/free24/replay.py --workers 4 --max-k 3 .",
         "복수 클리크를 이용한 재구현. 기존 프로그램과 일부 원리를 공유"),
        ("4.10", "정의 근거 208건의 독립 재분류와 판정 근거", DATA + " | followup/reclassification/ratings.csv | followup/reclassification/structures.csv | followup/reclassification/sds.csv",
         "followup.reclassification.analyze.tables", "followup/reclassification/agreement.csv | followup/reclassification/comparison.csv", "python -B followup/reclassification/verify.py", "기존표를 가린 두 AI의 일치와 보류. 화학적 정확도 미측정"),
        ("4.10", "재분류안의 등급 전이와 최소 군 수", DATA + " | followup/reclassification/ratings.csv",
         "followup.reclassification.analyze.tables", "followup/reclassification/impact.csv | followup/reclassification/proof.csv | followup/reclassification/forms_proof.csv", "python -B followup/reclassification/verify.py", "각 모형의 클리크 및 색칠. 전체 현장에 대한 보장은 아님"),
        ("4.10", "기존 배치의 보수와 경로 각 단계의 구획 하한", DATA + " | followup/route/route.csv | followup/reclassification/ratings.csv",
         "followup.reclassification.nested.evaluate | followup.reclassification.repair.work", "followup/reclassification/nested_proof.csv | followup/reclassification/repair.csv", "python -B followup/reclassification/verify.py", "고정 모군의 최소 구획 및 출발 배치별 이동. 연속 경로 재최적화 제외"),
        ("4.10", "감소 사건과 평균 지수의 고정 배치 비교", DATA + " | " + BASE + " | followup/reclassification/ratings.csv",
         "followup.reclassification.diagnostics.main", "followup/reclassification/fixed_events.csv | followup/reclassification/rescore.csv", "python -B followup/reclassification/verify.py", "배치 고정 재채점. 대안 모형의 필수·회피 가능 재증명 제외"),
        ("4.11", "두 물질의 대표 형태와 제품 SDS 대조", DATA + " | followup/robust/HISTORY_KO.md | followup/robust/sds_references.csv",
         "followup.robust.check_sds.check", "followup/robust/sds_products.csv | followup/robust/sds_review.md", "python -B followup/robust/verify.py --deep", "과거 원본은 발췌 이력이며 실제 시료의 제형은 미확정"),
        ("4.11", "Table 4.51 시나리오별 공통 최소 군 수", DATA + " | followup/robust/model.py | followup/reclassification/ratings.csv",
         "followup.robust.results.main", "followup/robust/summary.csv | followup/robust/cases.csv | followup/robust/proof.csv | followup/robust/cases_proof.json | followup/robust/alkali.csv", "python -B followup/robust/verify.py --deep", "쌍별 최악 등급의 합집합. 128개 표기 중 서로 다른 그룹표 96개"),
        ("4.11", "Table 4.52 기존 모군 고정과 구획 재배치", DATA + " | followup/route/route.csv | followup/robust/proof.csv",
         "followup.robust.nested.evaluate", "followup/robust/nested.csv | followup/robust/nested_proof.csv", "python -B followup/robust/verify.py --deep", "49개 단계별 6개 범위. 모군 사이에 구획을 공유할 수 없음"),
        ("4.11", "Table 4.52 최적 배치까지 최소 이동", DATA + " | followup/route/route.csv | followup/robust/proof.csv",
         "followup.robust.relocation.run | followup.robust.lower.verify", "followup/robust/relocation.csv | followup/robust/updated.csv | followup/robust/changes.csv | followup/robust/movement_bounds.csv", "python -B followup/robust/verify.py --deep", "두 출발점을 별도로 계산. 변경 기록 수이며 물류 비용 제외"),
        ("4.11", "Table 4.53 공통 구획을 유지한 연속 축소", DATA + " | followup/robust/proof.csv | followup/robust/route_cells.csv",
         "followup.robust.sequence.evaluate", "followup/robust/sequence.csv | followup/robust/merges.csv", "python -B followup/robust/verify.py --deep", "하한이 일치한 격리 전 쌍 수만 최적. 경로의 최소 누적 이동 미주장"),
        ("4.11", "Table 4.54 T0943 판정 정보의 가치", DATA + " | followup/robust/model.py | followup/reclassification/ratings.csv",
         "followup.robust.adaptive.run", "followup/robust/adaptive.csv | followup/robust/adaptive_proof.json", "python -B followup/robust/verify.py --deep", "8번 그룹 포함 여부를 배치 전 정확히 확인한다는 가정"),
    ]
    for j, (section, title, *meta) in enumerate(claims, 1):
        yield _row(title, f"추가 {section} / A{j:02d}", DASH, *meta, "추가", "별도 검산")


def rows():
    tables = list(_tables())
    items = [*tables, *_figures(tables), *_facts(), *_additional()]
    _ensure(len(tables) == 96 and len(FIGURES) == 21, "Edition inventory incomplete")
    _ensure(len({r[1] for r in items}) == len(items), "Duplicate edition locator")
    _ensure(all(len(r) == len(HEADER) and all(r) for r in items), "Incomplete row")
    return items


def _render(items):
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(items)
    return buf.getvalue().encode("utf-8-sig")


def check():
    """Confirm map consistency and referenced files. This does not run the listed proofs."""
    items = rows()
    if not PATH.is_file() or PATH.read_bytes().replace(b"\r\n", b"\n") != _render(items):
        raise ValueError("CLAIMS.csv differs from the public evidence map")
    for r in items:
        for column in (3, 5):
            for name in r[column].split(" | "):
                if name != DASH:
                    _ensure((ROOT / name).is_file(), "Missing source or evidence file: " + name)
    return {"tables": sum(r[8] == "표" for r in items), "figures": len(FIGURES),
            "calculation_tables": len(DIRECT), "text": sum(r[8] == "본문" for r in items),
            "additional": sum(r[8] == "추가" for r in items), "rows": len(items)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Verify or rebuild the public evidence map")
    parser.add_argument("--write", action="store_true", help="regenerate CLAIMS.csv")
    if parser.parse_args().write:
        PATH.write_bytes(_render(rows()))
    print(json.dumps(check(), sort_keys=True))
