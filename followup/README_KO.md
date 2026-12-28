# 제5판 통합 검산 안내

**[4.8.4항의 연속 이동 검산](route/README_KO.md)** · [군 수별 하한과 실현값](route/results.csv). 모든 단계에서 Table 4.14의 최솟값을 유지한다. 기존 4.8.1~4.8.3항의 이동 우선 문제와 조건이 다르다.


[전체 주장 색인](../CLAIMS.csv) · [추가 표의 원자료 색인](manuscript/index.csv) · [연속 축소와 2차 격리](sequence/README_KO.md) · [무작위 모의 재고](random/README_KO.md) · [이전 판의 검산](../EDITION5.md)

## 처음 내려받은 사본에서 실행하기

저장소의 Code → Download ZIP으로 내려받아 압축을 풀거나 Git으로 복제한다. 논문과 대조할 때는 사용한 커밋을 함께 기록한다. 아래 명령은 `requirements.txt`가 있는 최상위 폴더에서, 가상 환경을 활성화한 상태로 실행한다. 확인 환경은 Windows, CPython 3.13.3이다. NumPy 2.5.2, SciPy 1.18.1, NetworkX 3.6.1을 사용한다. Python 최적화 옵션 `-O`는 사용하지 않는다.

```sh
python -m pip install -r requirements.txt
python -B followup/reproduce.py
```

설치가 끝나면 인터넷 연결 없이 실행할 수 있다. 검산기는 파일 지문과 주장 색인을 점검하고 임시 폴더에서 두 연구를 각각 재실행한다. 연속 축소의 결과 파일 26개와 모의 재고의 전체 배치·증명·집계 결과 15개가 줄바꿈을 통일한 뒤 기준과 같아야 한다. 마지막으로 [표 생성 코드](tables.py)가 제목행을 포함한 9개 표 전체를 대조한다. 본문 321칸에는 행 이름이 포함된다.

- 성공하면 마지막 줄에 `PASS both studies, 5500 trials, Tables 4.40-4.48`이 표시된다. 실행별 단계와 종료 코드는 `results/integrated.json`에 남는다.
- `python -B followup/reproduce.py --tables-only`는 저장된 집계와 표만 대조하는 빠른 검사다. 표본을 뽑거나 수리 증명을 다시 계산하지 않는다.
- `python -B followup/sequence/review.py --regenerate`는 연속 축소만 재생성한다. `python -B followup/random/review.py --output results/replay5500`는 전체 모의 재고 증인까지 지정한 새 폴더에 보존한다. 이미 존재하는 출력 폴더는 사용할 수 없다.
- 입력 변경이나 계산 차이가 있으면 실패한 단계에서 멈춘다. `SHA256SUMS.txt`를 새로 만들지 말고 깨끗한 사본과 설치 버전, 단계별 출력을 확인한다. 실행별 출력물은 `results/`에 둔다.

## 논문에서 수치까지 추적하기

|원고|다시 확인할 결과|직접 확인할 자료|
|---|---|---|
|제3장 3.11, 제4장 4.8, 부록 가.4|49군에서 23군까지 최소 누적 이동 41건. 48개 독립 구획을 유지해 23군 외에 내부 칸을 25개 더 쓴다.|[4.40](manuscript/4.40.csv) · [하한과 달성 경로](sequence/01_paths/movement_bounds.csv) · [독립 검산](sequence/01_paths/alternate_proof.py)|
|같은 이동량의 경로 비교|집중안과 분산안에서 격리 전 비적합은 각각 4,612쌍과 151쌍이다. 격리 후 두 안 모두 0쌍이다.|[4.41](manuscript/4.41.csv) · [단계별 배치 지표](sequence/01_paths/steps23.csv)|
|모군별 상한과 내부 칸 예산|151쌍의 하한은 지정한 묶음을 통째로 한 번씩 옮기는 조건에 한정된다. 56쌍은 이동을 우선하지 않은 48구획 조건의 별도 최솟값이다.|[4.42](manuscript/4.42.csv) · [4.43](manuscript/4.43.csv) · [증명과 제한 조건](sequence/01_paths/README_KO.md)|
|제4장 4.9의 표집틀과 최소 구획 수|카드 5,094장에서 출발한 일곱 조건이다. 주 조건 300장 2,500회를 포함해 모두 5,500회다.|[4.44](manuscript/4.44.csv) · [4.45](manuscript/4.45.csv) · [빈도](random/population.csv) · [판정](random/rules.csv) · [표집 설계](random/design.json)|
|도착군 선택의 효과|주 조건에서 규모 기준에 비해 격리 전 비적합은 2,500회 모두 줄고 주의는 모두 늘었다. 동일한 내부 칸 경계를 유지하면 격리 후 두 방법의 비적합은 0쌍이고 주의 수도 같다.|[4.46](manuscript/4.46.csv) · [4.47](manuscript/4.47.csv) · [회차별 자료](random/metrics.csv) · [불리한 사례](random/exceptions.csv)|
|최소 구획 수의 증명|첫 하한 일치 5,251회, 추가 일치 69회, 더 적은 구획을 배제한 180회다. 최초 배치가 최소가 아니었던 75회는 같은 표본에서 교정했다.|[4.48](manuscript/4.48.csv) · [최소성](random/minimum.csv) · [배치 교정](random/refined.jsonl) · [배제 증명](random/noncolor.jsonl)|

### 이전 결과와의 관계

원고의 **절 4.8**은 연속 축소 연구다. **Table 4.8**의 사건 분류와 구분한다. [이전 공개판](../expected/)의 446·836·18건은 당시 기준값이다. [후속 사건 검산](events/README.md)을 반영한 값은 449·851·0건이다. Table 4.14와 4.32, 4.38, 5.1 및 부록의 개정 수치는 [48구획 조건의 증명](isolation/README.md)과 대조한다. 2~26군에서 충돌한다. 1~48군 모두 조건부 최솟값이 확정되었다. 4~11군의 기존 배치를 유지하고 각 배치와 같은 값의 하한을 새로 증명했다. [전체 결과](isolation/results48.csv)는 `python -B followup/isolation/verify48.py . --workers 7 --full`로 확인한다. 이전 연구까지 검산하려면 [제5판 실행 안내](../EDITION5.md)를 함께 따른다.

### 공개로 확인할 수 있는 범위

연속 축소는 공개된 767개 기록의 기존 배치와 등급에서 시작한다. 모의 재고는 CAMEO Chemicals 3.1.0의 반응성 그룹 조합별 익명 빈도와 등급표에서 다시 뽑는다. 카드 원문에서의 그룹 지정, 식별자 정리와 제외 과정은 재검증 범위 밖이다. 두 연구에 사내 재고나 식별자 대조표가 필요하지 않다. 기록의 이동 건수는 중량이나 소요 시간을 나타내지 않는다. 독립 칸의 성능, 법규 적합성 및 현장 사고 감소 효과는 검증하지 않았다.
