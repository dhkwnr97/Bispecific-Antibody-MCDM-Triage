# Bispecific Antibody MCDM Triage

The frozen v0.1.0 review is the regression oracle. The unit of selection is a published IgG–sdAb construct. The two-slot budget is fixed. Keep public evidence, computed estimates, alternative preferences and simulated arrivals separate.

## v0.2.0 · GER-30 · 항체 서열·CDR·에피토프 통합

기존 5개 구조와 실측표의 원본 해시를 확인한다. 구조 사슬·잔기 번호와 CDR 범위, 결측을 구별하고 접촉 기준 3개를 회귀 검증한다.

## v0.3.0 · GER-31 · 구조예측 실행과 독립 성능 검증

직접 실행 가능한 구조 모델을 검증하고 예측 범위를 명시한다. 공개 AF3·Protenix 결과는 동일 ID로 짝지어 별도 재평가한다.

## v0.4.0 · GER-32 · Trastuzumab 변이체 스크리닝

공개 HER2 데이터에서 분할 중복을 점검하고 동결된 테스트셋과 SPR 측정을 분리한다. 기준법 대비 성능 및 결측을 기록한다.

## v0.5.0 · GER-33 · FLAb2 개발가능성 분석

연구마다 측정 단위와 방향을 보존한다. 학습과 평가의 서열 중복을 통제하고 적용 가능한 개발가능성 지표를 검증한다.

## v0.6.0 · GER-34 · GDPa4 독립 이중항체 평가

외부 자료로 옮길 수 있는 지표를 선별하여 동결된 모델과 기준법을 비교한다. 공통 부모, 평가 누수, 단위와 포맷 차이를 보고한다.

## v0.7.0 · GER-35 · MCDM 기준·불확실성·배치 재현

절대 결합력과 부모 대비 기준을 분리하고 결측, Pareto, 가중치와 판정 민감도를 검증한다. 모의 입고의 재처리, 중복과 격리 이력을 확인한다.

## v0.8.0 · GER-36 · 실험 검증 요청서와 경쟁약물 분석

두 후보를 선정한 이유, 대조군, 재검토 조건과 비교 약물의 근거 범위를 명시한다. 최종 재실행·테스트·보고서와 인프라 검증 상태를 기록한다.

## Verification

Run each stage with independent input checks, then run the entire pipeline in an empty output directory. Compare frozen results, enforce leakage checks and run malformed input, retry and replay tests. Track successful and failed integrations separately. Commit code and aggregate documentation only. Keep restricted data, model artifacts and identifiers in local storage.
