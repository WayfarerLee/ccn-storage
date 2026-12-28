# 자료 설명

모든 CSV는 UTF-8(BOM 포함)이고 첫 줄이 열 이름입니다. 여러 값은 `;`로 나눕니다. 물질은 `T0001` 꼴의 기록 번호로 부르며, 번호는 후보 1,010건에서 사업장 수가 많은 순서입니다. 자료 확정일은 2026년 11월 16일입니다.

## 판정에 쓰는 자료

**`materials.csv`** 분석한 767건

| 열 | 뜻 |
|---|---|
| `id` | 기록 번호 |
| `name_ko` | 통계조사 목록에 적힌 이름. 여러 개이면 `;`로 나눔 |
| `name_en` | 대응하는 CAMEO 카드의 이름. 정의 근거 208건과 공식 근거 두 건은 비어 있음 |
| `groups` | 부여한 반응성 그룹 번호(기준 판정) |
| `evidence` | `official` 같은 물질의 공식 카드가 있음(559건), `definition` 그룹의 정의를 구조에 적용함(208건) |
| `evidence_level` | 정의 근거의 종류. `definition_1` 구조를 둘 이상의 출처에서 대조(99건), `definition_2` 한 출처에서 확인(76건), `definition_3` 공개 자료의 대표 구조를 쓰거나 따로 검토(33건) |
| `batch` | `matched_456` 선행 단계에서 공식 자료와 대조한 묶음, `reviewed_554` 새로 확인한 묶음 |
| `representative_form` | 판정의 대상으로 삼은 형태 |
| `cameo_cards` | 근거가 된 CAMEO 카드 번호 |

**`groups.csv`** 일반 반응성 그룹 68종의 번호와 이름. 한국어 이름은 이 연구에서 옮긴 것입니다.

**`group_pairs.csv`** 그룹 쌍 2,346개(같은 그룹끼리 포함)의 등급과 경고 코드. `compatibility`는 `Compatible`, `Caution`, `Incompatible`입니다.

**`hazards.csv`** 경고 코드의 뜻

**`definition_evidence.csv`** 정의 근거 208건에서 그룹마다의 이유, 구조(SMILES), 참고한 ChEBI 번호

**`alternative_groups.csv`** 근거 자료의 판정이 서로 달라 다른 판정이 가능한 13건

**`same_cas_cards.csv`** 기록마다 CAS 등록번호가 같은 CAMEO 카드와 그 그룹. 등록번호는 넣지 않고 짝지은 결과만 넣었습니다.

## 선정 과정

원래 목록은 화학물질안전원이 [화학물질 통계 정보공개](https://icis.mcee.go.kr/search/searchType6.do)에서 공개하는 2024년 자료입니다. 일반검색에서 연도 2024, 전체지역, 전체물질로 찾으면 4,310건이 취급 업체수가 많은 순서로 나옵니다. 2026년 12월 20일에 화면의 60건(1~10, 301~310, 751~760, 1001~1020, 2491~2500위)을 이 자료와 견주어 순위와 업체수가 모두 같음을 확인했습니다.

**`survey_counts.csv`** 1~2,549위의 순위와 취급 사업장 수. 후보가 아닌 물질의 이름은 넣지 않았습니다.

**`survey_counts_small.csv`** 사업장이 3곳 이하인 나머지 1,761건의 건수와 사업장 수의 합. 공개 화면이 이 물질들의 업체수를 표시하지 않으므로 합계만 넣었습니다. 95%를 넘는 순위는 1,000위이므로 후보를 고르는 계산에는 합계만 있으면 됩니다.

**`candidates.csv`** 후보 1,010건. `decision`은 포함 여부, `initial_evidence`는 확인을 시작할 때의 근거(`benchmark` 이미 대조함, `existing_cameo_context_review` 형태와 범위를 다시 확인, `structure_inference` 공식 자료 없음), `exclusion_reason`과 `exclusion_class`는 제외한 이유입니다.

## 비교와 탐색

**`reference_schemes.csv`** 선행연구(Lee & Park, 2026)가 비교한 분류 기법마다 군의 물질 단위, 전체 쌍, 비적합 쌍, 주의 쌍. 물질 이름은 넣지 않았습니다.

**`search_classes.csv`** 탐색 실험에서 하나로 다룬 172개 부류

**`search_runs.csv`** 탐색 실험 2,400회. `assignment`의 각 글자는 부류가 들어간 군입니다(`0`~`9`, `A`~`Z`, `a`~`l`).

## 예측 실험

**`prediction/cards.csv`** 학습 자료 3,027건

| 열 | 뜻 |
|---|---|
| `row` | 순번 |
| `cameo_card` | CAMEO 카드 번호 |
| `identity_group` | 같은 물질이거나 같은 모체 구조인 카드의 묶음 |
| `cluster` | 구조가 비슷한 물질의 덩어리 |
| `fold` | 교차검증의 묶음 0~4 |
| `groups` | 공식 그룹 |
| `rules` | 작용기 규칙의 예측 |
| `tuned` | 문턱 조정 모형의 예측 |
| `rf_base_…`, `rf_extended_…` | 랜덤 포리스트의 예측. 뒤의 숫자는 난수의 씨앗 |

논문의 "결합 모형"은 `rules`와 `rf_…`를 합친 것입니다.

**`prediction/features.npz`** 학습에 쓴 특징. `fingerprint`는 2,048칸의 0/1 지문을 묶은 것이고 `other`는 나머지 566칸입니다(규칙 68, 원자와 결합 92, 작용기 무늬 406).

## `certificates/`

| 파일 | 내용 |
|---|---|
| `allocations/minimum.csv` | 1~49군의 기본 배치 |
| `allocations/minimum_without35.csv` | 35쌍을 제외한 판정의 10~47군 배치. 나머지 군 수는 기본 배치로 충분함 |
| `allocations/other.csv` | 48구획으로 끝나는 배치와 그 칸(`final48_…`), 같은 최솟값의 다른 배치(`robust_…`), 평균 최소화안(공개 전역 증명은 3군)(`mean_…`), 40군 배치 가와 나(`planA_…`, `planB_…`) |
| `allocations/one_cell.csv` | 칸 하나를 더할 때 옮길 기록 |
| `allocations/warnings_K32.csv` | 경고마다 최소, 최대, 회피를 이루는 배치와 32건의 모든 쌍을 보이는 배치 |
| `allocations/minimum_groups.csv` | 판정마다 비적합 쌍이 없는 배치 |
| `bounds.json` | 기록에 붙인 값. `prices`의 합, 한도 `limit`, 배율 `scale`, 세 부류의 벌점 `triples` |
| `minimum_groups.json` | 판정마다 서로 모두 비적합한 집합 |
| `conflict.json` | 48구획으로 끝나는 배치의 하한에 쓴 값 |
| `cliques48.json` | 서로 모두 비적합한 48건의 집합 12벌 |

## 제5판 탐색 로그

`search_audit.csv`는 연구자가 실행한 3단계 모의담금질 1,175회의 시드, 온도, 카운터, 저장 점수이다. `search_trials.csv`는 독립 시작 86회와 비교 2,400회이다. experiment는 1 독립, 2 비교, method는 1 SA, 2 TA, 3 TS, 4 ILS, 5 GLS 순이다. budget은 0 독립, 1 제안 횟수 고정, 2 시간 제한이다. I와 C는 각각 비적합과 주의 쌍 수이고 -1은 미기록이다. 중간 경로와 실측 시간은 제공하지 않는다. [추가 증명서와 실행 절차](../EDITION5.md)를 참조한다.
