# Phase 0 — 막 reference 실제 좌표 검토

검토일: 2026-12-27 (KST). **이 문서는 공개 구조에 대한 독립적인 single-sided reference audit이며 WT ternary complex의 분석 결과가 아니다.** 공식 문제의 막 방향성 검토 시나리오를 준비하기 위해 별도 막 위치 추정이 가능한 참고 구조를 검토한다.

## 1. 데이터 출처와 재현

RCSB의 원래 좌표 파일과 OPM이 막 경계를 표시한 좌표 파일을 사용했다. 원시 좌표 데이터(공개 자료 및 팀 제공 clean 구조)는 repository에 포함하지 않는다. 아래 명령은 공개 데이터만으로 재현하는 예이다.

```sh
mkdir -p /tmp/skkube-reference-audit
cd /tmp/skkube-reference-audit
for id in 7jic 6jxr 6al5 1sy6; do
    curl --fail --location "https://files.rcsb.org/download/$id.pdb" -o "$id.rcsb.pdb"
done
for id in 7jic 6jxr; do
    curl --fail --location "https://storage.googleapis.com/opm-assets/pdb/$id.pdb" -o "$id.opm.pdb"
done
# 아래는 skkube-2027 repository root에서 실행
```

```sh
python -m analysis.membrane_geometry.reference_audit \
  --cd19-opm /tmp/skkube-reference-audit/7jic.opm.pdb \
  --tcr-opm /tmp/skkube-reference-audit/6jxr.opm.pdb \
  --cd19-rcsb /tmp/skkube-reference-audit/7jic.rcsb.pdb \
  --tcr-rcsb /tmp/skkube-reference-audit/6jxr.rcsb.pdb \
  --cd19-bound /tmp/skkube-reference-audit/6al5.rcsb.pdb \
  --cd3-bound /tmp/skkube-reference-audit/1sy6.rcsb.pdb \
  --output /tmp/skkube-reference-audit/report.json
```

공개 입력의 SHA-256 (다운로드 파일 버전에 따라 달라질 수 있음):

| File | SHA-256 |
|---|---|
| 7jic.opm.pdb | `6b0e4e2f18986f640f82dad7a462e3f0bdb9a4b3a09ce8bdd61397734417ae21` |
| 6jxr.opm.pdb | `7b5147f2a923273f1bc276efb1bd220db8b18779fc43f2f18d9295196f5cf74f` |
| 7jic.rcsb.pdb | `06e761c3593f5e7663472a1988ffe7a2f8896399ba9a94d272b35707a5e8b80d` |
| 6jxr.rcsb.pdb | `61370677f14b666d4d23bec6f9f11a759f77fcde7f75661365b5b670d9dd822b` |
| 6al5.rcsb.pdb | `88e69511d994d69ff398f2d8d55fa9f187bc111c61e283a8d731bea0b7996e51` |
| 1sy6.rcsb.pdb | `c4b615b2032bd45d177a0a1e1030b07a2a293ecc4ca6fb3406efde046f888a24` |

## 2. OPM 좌표계 및 표면 확인

[OPM/PPM](https://opm.phar.umich.edu/ppm_server) 및 [OPRLM 형식 설명](https://www.oprlm.org/about)에 따르면, planar 막의 법선은 Z축이며 DUM의 N marker는 IN, O marker는 OUT 경계를 나타낸다. 이는 계산된 lipid carbonyl 수준의 경계이며 실제 세포막 바깥 표면과 반드시 같지는 않다. 실제로 다운로드한 파일의 DUM 분포와 원래 PDB의 모든 공통 Cα에 대한 rigid fit을 검토했다.

| Reference | IN z (Å) | OUT z (Å) | 경계 간격 (Å) | IN/OUT marker 수 | 원래 RCSB 좌표로의 fit RMSD (Å) |
|---|---:|---:|---:|---:|---:|
| 7JIC | -15.3 | +15.3 | 30.6 | 1933 / 1933 | 0.000501 (842 Cα) |
| 6JXR | -15.9 | +15.9 | 31.8 | 593 / 593 | 0.000497 (1073 Cα) |

계산 결과는 모두 해당 OPM 파일 좌표계의 표면 정의이다. OPM에서 RCSB 원래 좌표계로 거의 순수한 rigid transform이 가능하다는 수치적 검증이며, 막 배치 모델이 생리적으로 정확하다는 검증은 아니다. 이 경계 값은 두 세포막 사이 거리와 관계없는 **각 막 자체의 모델 두께**이다.

## 3. 공식 결합 기준 구조에 대한 항원 대응

### B-cell: CD19 (7JIC ↔ 6AL5)

- 7JIC author chain A는 CD19, B는 CD81이고, 6AL5 author chain A는 CD19이다. 7JIC는 CD81 및 coltuximab Fab과 결합한 3.8 Å cryo-EM 구조이며, 6AL5는 B43 Fab과 결합한 3.0 Å 결정 구조(N138Q mutant)이다.
- 공식 CD19 항원 관측 영역(6AL5 A 21–277)과 7JIC A에서 동일 residue 번호 및 이름의 Cα만 비교. 227개 관측 Cα 중 206개 일치, 대응된 위치에 residue identity mismatch 없음. 누락은 21개이며 전체 서열이 동일하다는 뜻이 아니다.
- 206개 Cα fit RMSD **1.1146 Å**, median residual 0.7458 Å, 95th percentile residual 1.9636 Å. 동일 항원을 정렬해 막 방향을 이전하는 후보로 사용하되, 막관통 연결부의 정확한 실제 방향을 검증한 것은 아니다.

### T-cell: CD3εγ (6JXR ↔ 1SY6)

**중요: 1SY6의 A 체인은 두 항원 도메인이 연결된 구조다. 6JXR은 두 개의 CD3ε를 포함한다.** PDB의 author numbering과 1SY6 DBREF 레코드로 다음을 확인했다.

| 1SY6 chain A 구간 | UniProt / 대상 | 6JXR author mapping |
|---|---|---|
| 1–81 | CD3γ (P09693 23–103) | `g`, source residue = target + 22 |
| 108–203 | CD3ε (P07766 23–118) | `e` 또는 `f`, source residue = target − 85 |

원래 실험 구조의 누락을 허용하되 일치하지 않는 원자 이름 또는 잔기 동일성은 오류 처리한다. 6JXR에는 CD3γ 23번 CA가 없어서 gamma matched 80개, epsilon matched 86개이다. CD3ε 단독 fit은 둘 다 비슷하므로 gamma와 함께 정렬해야 한다.

| 6JXR 후보 | γ 단독 RMSD (Å) | ε 단독 RMSD (Å) | γ+ε 결합 fit RMSD (Å) |
|---|---:|---:|---:|
| g + e | 1.0210 | 1.0623 | 15.5594 |
| g + f | 1.0210 | 1.0187 | 1.0659 |

따라서 **현재 참고 구조에서 CD3εγ는 author `f` + `g` 쌍을 사용하는 것이 구조적으로 일관적**이다. 이 결론은 목표 130–150 Å에 대한 보정이 아니라 독립 실험 복합체의 상대 도메인 배향 재현 결과에 근거한다. 자동으로 생물학적 적합성을 판정하는 임계값은 도입하지 않았다.

## 4. 단일 막 경계의 sanity check와 발견한 한계

막 평면을 각 결합 reference 좌표로 옮긴 뒤 항원 Cα 중심의 signed height를 측정했다.

- 6AL5: CD19 227 Cα 중 3개가 계산된 OPM carbonyl 평면 뒤에 있음 (A275, A276, A277; 최솟값 −3.361 Å). A276/277 좌표는 7JIC에 관측되지 않는다. 7JIC의 membrane-proximal 부근도 누락된 부분이 있다.
- 1SY6: g+f fit 기준 CD3εγ 167 Cα에서 음수 height 없음 (최솟값 12.593 Å).

이는 **막 경계 뒤에 나타난 원자 중심을 곧바로 비현실적 물리적 충돌로 해석하면 안 됨**을 보여준다. 경계 convention, 구조적 근사, stalk 차이, 누락된 잔기, 단백질의 막 연결 자체가 원인이 될 수 있다. 또한 7JIC는 연결된 CD19–CD81 construct와 다른 Fab의 맥락이 포함된 참고 구조이며, 독립적인 종양 표면 CD19의 실제 배향을 보장하지 않는다. 임의로 평면을 이동하여 음수 height를 제거하지 않고, 해당 값은 진단치로 남긴다.

## 5. 현재의 판정 및 다음 단계

- OPM DUM 경계는 실제 파일에서 확인했고, rigid transfer의 수치적 일관성과 두 공식 항원 결합 기준 구조에 대한 correspondence를 검토했다. 코드/테스트와 공개 입력의 수치 결과를 재현했다.
- 7JIC/6JXR는 초기 membrane reference로 사용할 근거가 있지만, CD19의 불확실한 연결 영역 및 서로 다른 reference 생물학적 맥락에 대한 sensitivity 검토가 필요하다.
- 두 별도의 bound reference가 공유하는 공통 좌표계를 임의로 가정하지 않는다. 아직 WT ternary complex의 공통 좌표계가 없으므로 막–막 위치 차이나 각도, 130–150 Å 충족 여부는 계산하지 않는다.
- 막이 있는 참고 구조와 WT 예측 구조 사이의 대응을 확인할 때 author/label chain, residue numbering, 실제 항원 서열 및 구조 confidence를 검토해야 한다. reference의 마지막 관측 잔기를 membrane anchor로 임의 지정하지 않는다.
- 승인된 WT ternary complex 결과를 확보한 뒤 기존 `evaluate` CLI의 실제 입력 manifest를 검토한다. PPM 표면 정의, 막 연결부 추정 및 실제 모델 파일 검증은 다음 단계로 남아 있다. GPU 작업은 팀 승인 없이 제출하지 않았다.

참고: [6AL5](https://www.rcsb.org/structure/6AL5), [1SY6](https://www.rcsb.org/structure/1SY6), [7JIC](https://www.rcsb.org/structure/7JIC), [6JXR](https://www.rcsb.org/structure/6JXR), [CD19–CD81 논문](https://doi.org/10.1126/science.abd9836), [CD19–CD81 construct 설명](https://pmc.ncbi.nlm.nih.gov/articles/PMC10026182/), [6JXR OPM](https://opm.phar.umich.edu/proteins?search=6jxr).
