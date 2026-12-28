# Phase 0 — WT membrane geometry

이 모듈은 **실제 WT 구조 분석을 실행하기에 앞서** 좌표 계산과 검증을 준비하는 초안이다. 주어진 복합체 및 막 참고 구조에서 명시적으로 대응시킨 원자들을 이용해 막 평면을 예측 좌표계로 이전한다. WT 또는 신규 항체의 기능을 예측하는 모델이 아니다. AI 모델 작업 제출, 서열 생성, 후보 선별, 자동 임계값 최적화는 하지 않는다.

## 실행 및 현재 검증 범위

Python 3.10+에서 repository root를 기준으로 실행한다.

```sh
python -m pip install -r analysis/membrane_geometry/requirements.txt
python -m unittest discover -s tests -v
python -m analysis.membrane_geometry.demo /tmp/skkube-geometry-demo
python -m analysis.membrane_geometry.evaluate /tmp/skkube-geometry-demo/manifest.json --output /tmp/skkube-geometry-demo/report.json
```

`demo`는 실제 단백질이 아닌 수학적 예제다. 두 평행면의 간격 140 Å, 평면에 평행한 anchor 오프셋 80 Å에서 anchor 거리는 약 161.25 Å, 법선 방향 간격은 140 Å가 되어야 한다. 기존 출력은 덮어쓰지 않는다. 현재 테스트는 NumPy와 PDB 입력만으로 수행되었다. mmCIF 처리는 Biopython의 auth chain/residue 번호를 사용하며 실제 co-folding 파일로 검증하기 전에는 지원이 확정된 것으로 간주하지 않는다.

## 실제 입력 데이터 계약

JSON manifest는 다음 필드를 요구한다. 위 demo가 완전한 예시 파일을 생성한다. 실제 데이터는 공식 문제 데이터와 모델 산출물로 별도 준비하고, 팀에서 검토한 매핑을 입력한다. 승인받지 않은 구조/서열/결과 파일은 공개 저장소에 커밋하지 않는다.

| 필드 | 설명 |
|---|---|
| `protocol_version` | 검토한 분석 규칙 버전 |
| `surface_convention` | 양쪽 막에 공통 적용한 표면 정의(예: lipid carbonyl boundary); 출처와 목표 거리 정의의 차이를 명시 |
| `surface_tolerance_A` | 원자 중심의 half-space 검사 수치 허용오차(Å). 예제의 값은 수치 테스트용이며 생물학적 기준 아님 |
| `samples` | 각 구조 파일의 독립 명세 배열. 동일 구조에 여러 막 가정 적용 시 별도 ID 및 provenance 사용 |
| `sample_id`, `prediction_file`, `prediction_provenance` | 고유 ID, manifest 기준 경로, 모델/버전/seed/rank 등 출처 |
| `extracellular_chains` | 실제로 전부 세포외 영역인 예측 체인 ID만 명시; 전체 막관통 체인을 넣지 말 것 |
| `b_cell`, `t_cell` | 각각 아래 막 참고 구조 명세 |

각 막 명세에는 다음이 필요하다.

- `reference_file`: 막 기준 구조 파일. 좌표계에 막 정보가 없는 ectodomain-only 구조만으로는 평면을 결정할 수 없다.
- `plane`: `point`(평면 위 xyz, Å), `outward_normal`(세포 밖 방향 xyz), `source`(좌표/경계 정의의 출처). **현재는 확인한 OPM/PPM 등 막 정보로 수동 정의**한다. 프로그램이 임의의 방향을 추정하거나 130–150 Å에 맞추지 않는다.
- `matches`: 명시적 원자 대응 배열. 각 항목은 `reference`와 `predicted` selector를 가진다. 최소 3개의 비공선 점을 요구하지만 실제 생물학적 정렬은 신뢰할 수 있는 동일 항원 구조 영역의 충분한 점을 팀에서 검토한다.
- `reference_anchor`: 참고 구조에서 검토된 막 연결 지점의 원자 selector.
- `predicted_anchor`: 동일 원자가 실제 예측 구조에 있으면 지정한다. 없으면 `null`로 두고 reference에서 이전한 좌표임을 보고한다. 마지막 잔기를 자동으로 막 연결점으로 해석하지 않는다.

원자 selector 예: `{"chain":"A","residue":101,"insertion":"","atom":"CA"}`. 예시 번호는 실제 항원 번호가 아니다. 같은 residue/atom 이름인지 검사하고 중복 대응을 거부한다. 실제 residue 번호와 대응의 생물학적 타당성은 별도 검토가 필요하다. 여러 MODEL 또는 alternate conformer는 조용히 선택하지 않고 오류로 처리한다. 필요한 경우 사전에 하나를 선택하고 선택 근거를 입력 provenance에 기록한다.

## 출력의 의미

- `alignment_rmsd_A`, `alignment_matched_atoms`: 참고 구조의 rigid alignment 적합도. 낮은 RMSD여도 막 연결부의 유연성을 검증하지 못한다.
- `anchor_distance_A`: 연결점 3D 직선 거리; 막 간격과 다르다.
- `opposing_normal_angle_deg`: 두 바깥 방향이 정반대이면 0°. 별도 생물학적 각도 cutoff는 미확정이다.
- `local_projected_gap_A`: 각 anchor를 해당 표면에 투영한 뒤, 두 반대 법선의 평균 방향으로 국소 간격을 추정한 부호 있는 값. 비평행 막에는 유일한 평면 간격이 없다.
- `parallel_plane_gap_A`: 수치상 평행한 마주 보는 평면에만 기록하는 수직 간격. 다른 경우 null.
- `local_facing`: 서로의 표면 anchor가 각 막의 바깥 영역에 있는지 보는 국소 부호 검사. 막 배향의 완전한 생리적 타당성을 증명하지 않는다.
- `local_gap_in_target_band_numeric_only`: 문제의 130–150 Å와 국소 추정값을 단순 수치 비교. 막 표면 정의가 다르면 직접 비교 불가하며, 기능 우수성 판정으로 사용하지 않는다. 비교할 수 없는 방향에는 null.
- `half_space_diagnostics`: 선택한 세포외 원자 중심이 추정 막 평면 뒤에 있는지를 기록. 원자 radius, 실제 지질, CD81/전체 TCR 접촉 및 단백질-단백질 충돌의 검증은 미구현이다.
- JSON은 원본 구조 및 manifest의 SHA-256, 좌표 변환, 매핑 점 개수, 막 정의 출처와 샘플별 수치를 보존한다. 샘플 요약은 기술 통계이며 실제 상태 확률 또는 기능 확률이 아니다.

비상대 평면에서 얻은 국소 수치는 reference anchor 및 plane 선택에 의존한다. 여러 가정을 검토할 때 동일한 구조를 반복 샘플 취급하여 독립적인 통계량으로 해석하면 안 된다. 별도 시나리오로 관리한다.

## 한계 / 다음 체크포인트

1. 공식 6AL5/1SY6 정제 복합체와 실제 막 참고 구조의 동일 항원 영역 매핑을 수동 검증한다.
2. WT Boltz-2 등의 실제 ternary complex 결과를 확보하고 (비용 작업은 팀 승인 필요), 모든 샘플과 confidence 산출물을 보관한다. 실제 파일 기반 mmCIF 처리도 검증한다.
3. PPM/OPM의 표면·법선 정의를 확인하고, 막 정보의 이전이 일관적인지 독립 검토한다.
4. 결합 geometry 보존 및 주변 수용체/단백질 입체 충돌은 별도 분석으로 다룬다. 현재 모듈은 pLDDT/PAE/ipTM이나 실제 결합 친화도·동역학·세포독성을 계산하지 않는다.
5. 실제 WT 평가 및 민감도 분석 결과가 마련되어야 후보 분석 기준을 확정한다. 목표 거리로 WT를 보정하지 않는다.

[Phase 0 프로토콜](../../docs/PHASE0_WT_MEMBRANE.md) 참조.

## 실제 공개 reference audit (별도 Stage 1)

OPM 원본 DUM 경계를 읽고, RCSB 원본과의 rigid transform 및 6AL5/1SY6 항원 결합 기준 구조와의 residue-match fit을 검토하는 `reference_audit` 모듈을 추가했다. 결과와 공개 입력 재현 명령은 [REFERENCE AUDIT](../../docs/PHASE0_REFERENCE_AUDIT.md)에 기록했다. 이는 **각 세포막의 독립적인 reference plane 검증**이며, 아직 WT ternary 공통 좌표계에서는 막 간격을 계산하지 않았다.

## Stage 2 — WT-only real-model analysis

`wt_baseline` reads all five ranked PDB samples plus confidence summary, interface scores and PAE arrays from an official C04 WT Boltz result bundle. It verifies the four official FASTA sequences, uses the audited direct OPM mapping, and reports local gap/angle, Cα half-space, reference epitope footprint, and confidence/anchor sensitivity. See [WT analysis protocol](../../docs/PHASE0_WT_ANALYSIS.md) for invocation and limitations. This is a WT-specific exploratory adapter, not a variant-ranking or function-prediction pipeline.
