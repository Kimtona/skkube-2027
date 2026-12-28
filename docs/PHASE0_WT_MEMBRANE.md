# Phase 0 — WT Blinatumomab 막 기하학 분석 계획 (검토 초안)

## 목표 및 범위

공식 문제 [PROBLEM.pdf](PROBLEM.pdf) 분석 시나리오 3의 막이 제외된 co-folding 한계를 연구하기 위해, 중앙 linker를 변경하지 않은 WT에 대해 막 배향 및 간격의 계산 방법부터 검증한다. 목표 대조 범위는 문제에 명시된 130–150 Å이나, WT를 이에 맞추도록 막 배치를 조정하지 않는다. Phase 0의 결론은 계산적 타당성과 한계이며 실험적 기능 또는 최적 후보 판정이 아니다.

## Key questions / 검증 계획

| 단계 | 확인 내용 | 산출물 / 현재 상태 |
|---|---|---|
| 1. Reference preparation | 공식 WT 498 aa 및 제공 항원 FASTA, 정제 6AL5/1SY6의 체인/잔기 일치 및 결합부 확인 | 공식 문제 PDF 확인; 실제 데이터 매핑 미확정 |
| 2. WT ternary prediction | 승인된 모델/설정으로 WT 구조와 모든 confidence 산출물 확보; 실험 결합구조와 비교 | 실제 실행 미수행 |
| 3. Membrane placement | 막 정보가 포함된 실험 구조 검토, 표면 정의 및 바깥 방향 확인, 항원 정렬로 좌표 이전 | 계산 모듈 구현; 실제 막 참고 구조 매핑 미검증 |
| 4. Geometry | anchor 거리, 국소 투영 간격, 법선 각도, 국소 마주봄 여부, 세포외 원자 half-space 검사 | 합성 구조 및 기하학 단위 테스트 |
| 5. Reliability | 실제 구조별 신뢰도, 참고 구조/막 배치 가정별 민감도, 가능하면 다른 모델과 독립 비교 | 실제 validation 대기 |

## 참고 구조 후보 (확정된 매핑 아님)

- [6AL5](https://www.rcsb.org/structure/6AL5): CD19–B43 Fab 결합. N138Q mutant이므로 공식 제공 정제 구조 및 WT 서열과 대조 필요.
- [1SY6](https://www.rcsb.org/structure/1SY6): CD3εγ–OKT3 Fab. OKT3는 Blinatumomab의 L2K와 동일한 항체가 아니므로 정확한 WT 실험 결합구조로 간주하지 않는다.
- [7JIC](https://www.rcsb.org/structure/7JIC): CD19–CD81 complex with coltuximab Fab. 막 배치 참고 후보. CD81/다른 Fab에 따른 기하학적 차이 및 누락된 영역 확인 필요.
- [6JXR](https://www.rcsb.org/structure/6JXR): human TCR–CD3 complex. 막 배치 및 주변 수용체 맥락 참고 후보.
- [OPM/PPM](https://opm.phar.umich.edu/ppm_server): 막 배치의 계산 참고. lipid carbonyl 등 경계 정의는 대회 목표의 측정 convention과 일치하는지 검토 필요.
- [Solution structure and synaptic analyses reveal determinants of bispecific T cell engager potency (PNAS, 2025)](https://doi.org/10.1073/pnas.2425781122): 앙상블별 anchor 거리와 막 환경 검토에 대한 방법론 참고. 연구 대상은 WT Blinatumomab이 아니므로 해당 결과를 WT의 실측값으로 이용하지 않는다.

## 검증 및 중단 기준

- 수학적 테스트: 평행/비평행/같은 방향/역방향, anchor 오프셋 및 rigid coordinate invariance를 확인한다.
- 실험 reference와 예측 구조 간 원자 대응, 누락 여부, residue numbering 및 구조적 오차가 불명확하면 실제 간격을 보고하지 않는다.
- 막 평면/법선이 확인되지 않으면 단순 anchor 거리를 실제 막 간격으로 이름 붙이지 않는다.
- 신뢰도가 높은 개별 모델 하나를 사후 선택해 목표 간격을 만족시키지 않는다. 불가능한 배향과 모델 실패도 기록한다.
- 목표 범위를 생물학적 성공 판정, Cytotoxicity 예측 또는 결합 친화도 예측으로 사용하지 않는다.
- 비용이 발생하는 Curieus 작업 제출은 사전 확인을 받고, 미승인 데이터와 비밀 정보는 공개 GitHub에 올리지 않는다.

현재 단계에서 예상되는 첫 PR은 일반적인 좌표 계산 및 합성 검증만 포함한다. 별도의 실제 모형/결과 데이터 및 분석 조건 검토 이후, 모델 및 막의 출처가 기록된 manifest를 이용해 WT 분석을 진행한다. 후속 후보 설계와 free-state 분석은 Phase 0의 결과를 검토한 뒤 별도 진행한다.

## Stage 1 후속 진행

[REFERENCE AUDIT](PHASE0_REFERENCE_AUDIT.md)에서 실제 공개 OPM/RCSB 좌표를 사용해 막 경계, 6AL5 CD19 대응과 1SY6 CD3εγ 대응(6JXR author f+g)을 수치 검토했다. 이 결과는 초기 reference와 정렬 방법의 근거를 제공하지만 WT ternary complex의 생물학적 검증은 아니다. CD19 막 연결 영역의 누락과 경계 뒤 CA 진단의 한계도 확인했다.

## Stage 2 후속 진행

승인된 공식 WT 5-sample Boltz run의 모든 PDB 및 PAE 정보로 `wt_baseline`을 실제 실행했다. [WT 분석 프로토콜](PHASE0_WT_ANALYSIS.md)에 입력, 계산법, anchor 및 confidence 민감도, footprint 진단, 실제 막 거리로 간주할 수 없는 이유를 기록했다. 원본 모델 결과와 분석 수치는 별도 비공개 결과로 관리한다. 후보군 ranking은 아직 진행하지 않는다.
