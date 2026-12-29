# 재현 및 운영 안내

## 두 입력 루트

실제 데이터 경로는 사용자 환경에서만 지정한다. 기존 보관 위치를 읽고 바로가기 파일은 실행하지 않는다. 결과는 새 출력 폴더로 분리한다. 두 루트 중 하나만 전달하면 실행을 거부한다.

| 입력 루트 | 상대 위치 | 근거 |
|---|---|---|
| RAW | `assays.csv`, `1N8Z.cif`, `1S78.cif`, `6OGE.cif`, `5X8L.cif`, `5JDS.cif` | [출처·이용 조건](../legacy/SOURCES.md)과 [6개 해시](../legacy/checksums.txt). CSV는 표준화된 14행이다 |
| RAW | `Madsen.et.al..2023.mAbs/Raw_data/FIDA_affinity*.xlsx` | [원 논문](https://doi.org/10.1080/19420862.2023.2189432) 관련 곡선 파일 4개 |
| RAW | `Tz_her2_affinity_and_beyond/data` | [Chinery 등](https://github.com/lewis-chinery/Tz_her2_affinity_and_beyond)의 고정 분할 CSV 3개와 SPR 제출표·결과표 |
| RAW | `FLAb2/data` | [Graylab FLAb](https://github.com/Graylab/FLAb) 메타데이터와 해당 파일 전체. 개별 연구 조건을 확인한다. 로컬 스냅샷과 온라인 소개의 자료 수가 다를 수 있다 |
| RAW | `GDPa4/GDPa4.1_20260616.csv` | [Ginkgo GDPa4](https://huggingface.co/datasets/ginkgo-datapoints/GDPa4)의 접근·이용 조건을 따른다. 파일과 행별 자료를 재배포하지 않는다 |
| SHARED | `SAbDab2_v0.3.0/splits.tar.gz` | [SAbDab2 v0.3.0](https://zenodo.org/records/23343734) |
| SHARED | `zenodo_22874923` | [저자 모델 결과](https://zenodo.org/records/22874923)의 [4개 압축 파일](../legacy/results/benchmark_sources.csv) |

[등록된 스냅샷](snapshot.json)에 추가 입력 해시와 FLAb2 목록 해시를 둔다. 원본 파일을 갱신하면 불일치가 발생할 수 있다. 이 경우 버전을 확인하고 독립 검증을 거친 뒤 새 스냅샷을 등록한다. 원자료 자체는 포함하지 않는다. 과거 문서의 배포 표현은 보존된 v0.1.0 자료에만 적용된다.

## 전체 실행

[설치](../README.md) 후 셸 환경 변수 `TRIAGE_RAW`, `TRIAGE_SHARED`를 위 두 디렉터리의 절대 경로로 설정한다. PowerShell에서는 다음을 실행한다.

```powershell
uv run --no-sync python -m unittest discover -v
uv run --no-sync python -m triage --raw "$env:TRIAGE_RAW" --shared "$env:TRIAGE_SHARED" --out local/review-080 --track
```

POSIX 셸에서는 같은 명령에서 `$env:TRIAGE_RAW`와 `$env:TRIAGE_SHARED`를 `$TRIAGE_RAW`와 `$TRIAGE_SHARED`로 바꾼다. 동결 환경은 Python 3.13과 `requirements.lock`을 기준으로 한다. scikit-learn 1.10의 liblinear 지원 중단 예고가 있으므로 해석과 재현에 영향을 줄 수 있는 solver 변경은 새 버전에서 별도 평가한다.

| 산출물 | 확인하는 내용 |
|---|---|
| `report.html`, `metrics.json` | 후속 검토 요약과 근거 통계, 실행 환경 |
| `absolute_policy.csv`, `relative_policy.csv` | 포맷별 실패 사유, 비지배 여부, 점수와 선정 여부 |
| `weights.csv`, `gate_grid.csv` | 가중치와 기준 변화에 따른 순위·선정 횟수 |
| `replay/timeline.json`, `replay/ledger.sqlite`, `events.parquet` | 배치 해시와 변동 이력, 검증용 열 지향 사본 |
| `mlflow/runs.sqlite`, `mlflow/artifacts` | 선택한 경우 실행 ID, 정책, 지표, 보고서 및 파생 파일 |
| `COMPLETE.json` | 성공한 실행의 상태와 결과 체크섬. 내부 DB와 자체 파일은 해시 대상에서 제외 |

실패 시 부분 출력은 진단용으로 남는다. 완료 표식이 없는 결과는 의사결정에 사용하지 않는다. 재실행은 새 폴더에서 시작한다. `--track`은 로컬 MLflow 저장소만 사용한다. UI가 필요하면 별도 환경에 동일 버전의 전체 MLflow를 설치하고 로컬 SQLite 백엔드에 연결한다.

## 모의 입고와 데이터 관리

기존 14개 관측 행을 정해진 순서로 분할했다. 시뮬레이션 준비 단계는 전체 표를 이용하고 매 입고 판정은 그때까지 수락한 자료만 읽는다. 일괄 판정과의 대조는 구현 검증이다. 독립적인 시간 분할 성능 검증으로 해석하지 않는다.

| 회차 | 입력 | 반영 후 행 수 |
|---|---|---:|
| 1 | 부모 대조군 | 4 |
| 2 | PDL1 골격 5종 | 9 |
| 3 | CE 101%로 변형한 시연용 오류 파일 격리 | 9 |
| 4 | HER2 골격 중쇄 포맷 2종 | 11 |
| 5 | 4차 파일 중복 전송 | 11 |
| 6 | 나머지 HER2 포맷 3종 | 14 |

준비 시점에 6개 파일의 SHA-256을 원장에 고정한다. 입고 전 변조는 수락하지 않고, 의도한 오류 배치를 포함하여 모든 해시를 다시 대조한다. 동일 회차·동일 해시는 기존 결과를 반환한다. 완료된 회차의 내용 변경과 순서 위반은 중단한다. 새 회차의 잘못된 행 또는 기존 ID와 충돌하는 값은 배치 전체를 격리한다. 격리된 입력은 원래 위치와 원장 상태로 추적한다. 새 레코드와 판정은 한 SQLite 트랜잭션으로 기록한다. 제약 조건은 동일한 고정 패널과 단일 호스트를 전제로 한다. 실제 반복 측정 관리에는 별도 시료·배치·반복 키와 승인 절차가 필요하다.

## CI에서 실제로 실행한 범위

[첫 통합 워크플로](https://github.com/dhkwnr97/Bispecific-Antibody-MCDM-Triage/actions/runs/52529475380)에서 4개 작업을 각각 검증했다. 아래 스크립트는 저장소 루트의 격리된 Linux 환경에서 실행한다. Airflow와 분석 라이브러리는 별도 환경에 설치한다.

- `bash ci/check.sh python`은 합성 테스트, MLflow SQLite 기록·재조회, Polars → Parquet → DuckDB 검증을 실행한다. 로컬에 Polars가 없으면 PyArrow 경로를 이용한다.
- `bash ci/check.sh airflow`는 Airflow 3.1.5의 [DAG 테스트](https://airflow.apache.org/docs/apache-airflow/3.1.5/core-concepts/debug.html)를 6개 논리 날짜에 실행한다. 날짜가 회차를 결정해 재시도가 다음 배치를 소비하지 않는다. 입고와 검증을 순서대로 실행한다. 스케줄러 상시 가동과 실험 장비 연결은 검증하지 않았다.
- `bash ci/check.sh nextflow`는 Nextflow 25.10.2의 정책 계산 2개와 대조 1개를 실행하고 [재개](https://www.nextflow.io/docs/latest/cache-and-resume.html) 시 3개 캐시 적중을 검사한다. 실제 자료에는 검증한 패널을 `nextflow run main.nf --panel PATH --outdir local/nf`로 지정한다. 출력은 새 하위 경로인 `local/NAME`만 허용한다. 재개할 때도 새 이름을 정한다. 파생 파일과 작업 캐시는 공개하지 않는다.
- `bash ci/check.sh seaweed`는 일회용 자격 증명과 Docker의 SeaweedFS 4.27을 사용한다. 합성 타임라인을 같은 SHA-256 키에 두 번 기록하고 두 번 읽어 해시를 확인한다. [SeaweedFS](https://github.com/seaweedfs/seaweedfs) S3 단일 호스트 시험이며 복제·장애 복구·운영 보안 검증은 별도다.

전체 분석에서 객체 저장이 필요한 경우에만 boto3를 설치하고 로컬 127.0.0.1의 8333 포트에 S3 호환 저장소를 준비한다. 환경 변수 `AWS_ACCESS_KEY_ID`, `AWS_SECRET_ACCESS_KEY`, `S3_BUCKET`을 설정하고 `--seaweed`를 붙인다. 이 옵션은 파생 입고 이력 Parquet만 기록하고 읽어서 대조한다. 원본 자료와 비밀 값은 Git에 넣지 않는다.

## 면접 시연

“공개된 14개 행을 6회 도착하는 상황으로 재구성했습니다. Airflow에서 각 날짜의 작업을 실행했고 오류와 재전송이 누적 데이터나 판정을 바꾸지 않는지 검증했습니다. 두 정책의 후보가 전혀 다르다는 점을 발견했고, 외부 검증에서 순위가 맞지 않은 서열 모델은 의사결정에서 제외했습니다.”

실행 시에는 [검토표](REVIEW.md)와 `report.html`에서 각 후보를 보류할 근거를 보여 준 뒤 원장과 CI 로그를 연결한다. 신규 실험이나 실제 기업 운영 경험으로 표현하지 않는다.
