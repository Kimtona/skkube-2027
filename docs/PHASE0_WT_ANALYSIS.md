# Stage 2 — official WT-only co-folding analysis

## Input / reproducibility

Use the official C04 FASTA and clean reference PDBs downloaded from the challenge dataset link in `PROBLEM.pdf` (https://tech.curieus.net/assets/files/cube2027/data/cube2027-c04-dataset.zip). Unzip the five-sample Boltz result bundle in a separate private directory. No model raw files, user job identifiers, or private result reports are committed here. See [reference audit](PHASE0_REFERENCE_AUDIT.md) for public OPM downloads.

WT parameter set: four separate protein chains in input order A WT 498 aa, B CD19 WT 257 aa, C CD3ε 96 aa, D CD3γ 81 aa. MSA ON, paired MSA OFF, template/pocket/contact constraints OFF, 5 diffusion samples, 3 recycling steps, 200 sampling steps, step scale 1.5, physical potentials ON. No seed setting exposed in the Curieus form. This is not a Boltz ensemble with thermodynamic weights.

```sh
python -m analysis.membrane_geometry.wt_baseline \
  --results /path/to/extracted/boltz-results \
  --reference /path/to/opm-reference-files \
  --dataset /path/to/unzipped/official-dataset \
  --output /path/to/new/private/wt_report.json
python -m unittest discover -s tests -v
```

Input rank ordering follows `cofolding_summary.csv`, NOT the model filename index. A result report contains every rank, raw coordinate and reference hashes, PAE block means, original interface CSV rows, exact correspondence diagnostics, three rigid-fit scenarios and anchor sensitivity diagnostics. The implementation was exercised against the five real model PDB files, PAE NPZ arrays and official inputs; structures and results are not published by this PR.

## Geometry protocol (exploratory, not a biological pass/fail rule)

- Verify PDB sequence and numbering against each official FASTA; assert WT A251–255 GGGGS. Cα direct OPM-to-prediction correspondence: 7JIC author A -> B (+20 source offset); 6JXR author f -> C (+22), g -> D (+22). Missing reference residues recorded; identity mismatches rejected. Joint epsilon/gamma fit, based on independent 1SY6 audit, not selection by target gap.
- Use the OPM OUT carbonyl boundary. Define local anchor sites using 7JIC A274 (near the model boundary; not a measured membrane anchor) and mean of 6JXR g112/f128 (near the model boundary). These coordinates are transferred from reference, then projected onto the corresponding plane. Alternatives A292, g112 alone, f128 alone are reported separately. They are sensitivity scenarios on the SAME samples, not additional independent predictions. Reference CD19 construct context and unobserved stalks limit the inferred orientation.
- Rigid fit with all shared observed Cα, then repeat with pLDDT >=70 and >=90. These are descriptive sensitivity conditions, not optimized criteria. Report all ranks, including non-facing poses. No fitting to a preselected 130–150 Å gap. Local projected gap is conditional on anchor and plane convention; non-facing value is invalid for a synapse interpretation. Nonparallel planes have no unique separation.
- Report negative Cα height by chain as half-space diagnostics. Negative location is not proof of steric clash. The public bound CD19 reference already has near-boundary negatives. The -5 Å count is descriptive and not a validated cutoff. Full membrane, glycan, full TCR/CD81, and molecular clash assessment are still absent.
- Compare antigen epitope footprints using protein heavy-atom contacts <=4.5 Å. For B43/CD19 and OKT3/CD3εγ, compare only observed reference antigen residues (using explicit numbering); predicted extra contact residues retained separately. CD3 OKT3 is a proxy, not exact WT L2K; footprint overlap does not prove antibody pose, affinity or dual engagement. Compute full residue block PAE means in both directions, not binding energy or interface-only confidence.

## Interpretation

High average pLDDT cannot establish relative scFv orientation. A reliable WT baseline needs reproducibility across models or seeds, explicit membrane geometry assumptions and further assessment of binding-site confidence. A sample that appears near the target band is not automatically functionally superior. Conversely, a lack of target-band poses in finite, membrane-free predictions is not evidence that clinically active WT cannot form a synapse. Do not optimize linker candidates against this score alone until the baseline has been reviewed. The report does not establish clinical potency or a validated population fraction.
