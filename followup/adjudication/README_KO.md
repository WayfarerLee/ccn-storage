# 심사 후 보완 검산

논문과 비교할 때는 사용한 커밋을 먼저 기록한다. 아래 명령은 네트워크 연결이 없는 새 사본에서도 실행할 수 있다. 설치에는 Python 3.13 환경과 준비된 패키지 또는 네트워크가 필요하다. 전체 증명에는 C++17 컴파일러, 브라우저 동작 시험에는 Node.js가 필요하다. 저장소 밖에 가상환경을 만들고 루트에서 실행한다. Python의 `-O` 옵션은 검증문을 끄므로 사용하지 않는다.

## 개정한 표와 추가 증명

~~~sh
python -m pip install -r requirements-retrain.txt
python -B tools/hashes.py --check
python -B -m ccn.claims
python -B followup/adjudication/check.py
python -B followup/mean/verify.py .
python -B followup/mean/test_mean.py
python -B followup/free56/verify.py --workers 4 --test
python -B followup/free24/replay.py --workers 4 --max-k 3 .
python -B followup/tradeoff/verify.py
python -B followup/tradeoff/test_tradeoff.py
~~~

|논문 위치|확인한 내용|검증 경계|
|---|---|---|
|3.3절, 4.1절|[근거별 재집계](check.py). 공식 카드 근거 559건만 사용하면 46군, 정의 근거 208건은 12군, 합치면 48군이다.|판정을 고정했을 때의 수치다. 정의에 따른 귀속의 정확도와 실제 반응은 검증하지 않는다.|
|Table 4.8|[개정 본표](table4_8.csv)의 필수 감소 449건, 회피 가능 851건, 미확정 0건을 사건별로 대조한다.|최초 446·836·18과 중간 446·850·4를 이력으로 보존한다. 각 회피 배치는 서로 다를 수 있다.|
|Table 4.5|[5·6군의 하한](../free56/README_KO.md)을 기존 가중치로 원래 그래프에서 다시 증명한다. [2·3군](../free24/README_KO.md)도 보충 검산한다.|격리 조건이 없는 문제다. 기존 계수 또는 탐색 원리를 공유한 재구현이다.|
|Table 4.19·4.20|[3군 평균 혼재위험지수](../mean/README_KO.md)의 최솟값과 등호 조건을 510가지 최대 군 크기에 걸쳐 증명한다.|4·5군은 공개 검산기가 배치의 비용만 확인한다. 2~49군 전체의 동시 달성 불가 증명은 포함하지 않는다.|
|Table 4.26|[확인 순서](../../ccn/inventory.py)는 확인 전 정보로 한 번 계산한다. 등급 변동을 셀 때 대상 한 건만 네 모형으로 바꾼다.|확인할 때마다 나머지 순위를 다시 계산하는 정책과 다르다.|
|4.8.4항, 4.9.3항|[격리 전후의 주의 쌍, 비교 기준과 추가 반례](../tradeoff/README_KO.md)를 검산한다.|누적 군간 이동 하한은 1,613건이고 1,804건을 달성했다. 최솟값은 미확정이다. 7장 예시는 원래 5,500회에서 제외했다.|

### 같은 번호의 카드와 다른 판정

정의 근거 208건 중 182건에는 대조할 카드가 없다. 같은 CAS 번호인 카드가 있는 26건에서 정의로 부여한 그룹 구성과 일치하는 카드만 있는 기록은 13건, 일치·불일치 카드가 모두 있는 기록은 3건, 불일치 카드만 있는 기록은 10건이다. 따라서 일치 카드가 있는 16건과 다른 카드가 있는 13건은 세 건이 겹친다. 후자의 13건은 [Table 4.2의 대안 판정 13건](../../data/alternative_groups.csv)과 일곱 건만 겹친다. Table 4.2의 최초 선정 이유는 미확인이다.

100,662개 비적합 쌍을 양 끝 기록의 근거로 나누면 공식끼리 59,995쌍, 공식과 정의 사이 36,411쌍, 정의끼리 4,256쌍이다. 적어도 한쪽에 정의 근거가 있는 40,667쌍은 전체의 40.4%다. 이 비율은 해당 판정에 의존하는 범위다. 오판율로 해석할 수 없다.

## 전체 연구 재현

~~~sh
python -B -m ccn.edition5 --all --workers 6
python -B followup/reproduce.py
python -B followup/route/verify.py --workers 6 --full
python -B webapp/build.py --check
~~~

첫 명령은 최초 대조표와 판본별 사건 검증, 기준·대안 하한 98건, 기존 탐색과 재학습을 포함한다. `results/rg48_latest.csv`의 `latest` 열이 개정 Table 4.8에 대응한다. 두 번째 명령은 기존 연속 축소와 모의 재고를 재생성한다. 세 번째 명령은 48구획 조건부 최솟값 및 누적 이동의 경계를 검사한다. `results`의 같은 파일을 다시 쓸 수 있으므로 재현 로그는 저장소 밖에 단계별로 보존한다. 실험에 사용한 카드 조합 빈도와 공개 입력부터 검산하며, 원본 사내 재고나 개별 식별정보는 배포하지 않는다.
