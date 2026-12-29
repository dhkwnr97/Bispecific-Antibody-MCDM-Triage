# 데이터 출처 및 이용 범위

2026-12-29에 검토했다. 이 저장소는 공개 자료의 독립적인 재분석이다. GC녹십자 또는 원저자의 검증·승인을 의미하지 않는다.

- **assays.csv**. Madsen AV, Kristensen P, Buell AK, Goletz S. mAbs 2023, 15, 2189432. [원문 Table 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10038023/), [DOI](https://doi.org/10.1080/19420862.2023.2189432). 정량 사실만 선별하고 ID와 단위를 표준화했다. 본문, 그림, 전체 원표는 포함하지 않았다.
- **1N8Z, 1S78, 6OGE**. [1N8Z](https://www.rcsb.org/structure/1N8Z), [1S78](https://www.rcsb.org/structure/1S78), [6OGE](https://www.rcsb.org/structure/6OGE). 보관한 원본 PDBx/mmCIF 파일 그대로다. [wwPDB CC0 안내](https://www.rcsb.org/pages/usage-policy).
- **5X8L, 5JDS**. Oxford Protein Informatics Group, [SAbDab2 ML v0.3.0](https://zenodo.org/records/23343734), [논문](https://doi.org/10.1093/nar/gkag1091), [배포 조건](https://sabdab.opig.stats.ox.ac.uk/downloads), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). splits.tar.gz 안의 splits_final/pdb_00005x8l_G_L.cif와 splits_final/pdb_00005jds_B_+.cif를 각각 5X8L.cif와 5JDS.cif로 이름만 바꿨다. 원본 [5X8L](https://www.rcsb.org/structure/5X8L), [5JDS](https://www.rcsb.org/structure/5JDS). 파생 접촉 표는 본 실습에서 계산했다.
- **benchmark.csv**. [Beyond AlphaFold 3 연구](https://doi.org/10.1080/19420862.2026.2760737), [원본 예측](https://zenodo.org/records/22874923), [저자 분석 코드](https://gitlab.doc.ic.ac.uk/sormanni-lab/cofolding-benchmarking). 네 압축 파일에서 집계한 건수만 배포한다. 모델을 직접 실행하지 않았다.
- 입력 검증은 checksums.txt와 results/benchmark_sources.csv를 따른다. 표준화한 CSV의 해시는 원 논문의 파일 해시가 아니다. 원자료의 개정일이나 해시가 달라지면 동일 버전으로 간주하지 않는다.
- 코드 공개와 원자료·모델 가중치의 이용 조건은 분리한다. 별도의 저장소 전체 라이선스는 지정하지 않았다. 저자와 배포자가 정해진 다음 신규 코드에 적용할 라이선스를 선택한다.
