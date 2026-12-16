# CFTR F312del mechanism and ivacaftor engagement

## Determination

**Disease → target.** The public measurements support a **partial loss-of-function channel phenotype** for CFTR F312del, rather than a strong maturation defect. In the strongest variant-defined comparison, F312del reduced single-channel open probability by 34.3% and current magnitude by 8.2% relative to WT. Mean burst duration was not detectably changed; the interburst interval was longer, but that result is not robust after correcting the four single-channel endpoints. Band C/(Band C+Band B) processing was close to WT in HEK293 cells and only modestly, inconsistently lower in two stable CFBE clones. This is **perturbation with controls** evidence for a channel phenotype. It is not proof that F312del causes cystic fibrosis in humans: the human data contain only three F312del/F508del individuals and are genotype-confounded and underpowered.

**Target → drug.** Direct ivacaftor engagement of **F312del-CFTR is not established**. The workbook's VX-770 concentration series shows no detectable potentiation of F312del current magnitude or open probability. That is a functional perturbation result, not a binding measurement. Two cryo-EM coordinate models do show ivacaftor physically modeled in human CFTR, with the side chain of canonical Phe312 in the ligand-contact shell. Both proteins retain Phe312, however; neither is F312del. The structural result is therefore **direct structural evidence for a Phe312-lined pocket in non-F312del CFTR**, but only a **prediction** that deletion changes binding. No F312del coordinate model or direct binding/occupancy measurement was found.

| Claim | Best available evidence | Evidence tier | Limitation |
|---|---|---|---|
| F312del changes channel function | Raw single-channel WT versus F312del measurements | Perturbation with controls | Workbook omits construct/expression details and units for several endpoints |
| F312del is disease-causal in people | Three F312del/F508del donor values | Association | Small n, compound heterozygosity, no F312del/WT or F508del/F508del group |
| F312del is a processing mutant | Band C ratio with WT and F508del benchmarks | Perturbation with controls | No strong defect; stable-clone results are imprecise |
| Ivacaftor binds canonical CFTR near Phe312 | PDB 6O2P and 8EIQ coordinates | Direct structural observation | Both are non-F312del constructs and come from the same research group |
| Ivacaftor potentiates F312del | VX-770 concentration series | Perturbation with controls | No positive drug-response control; functional response cannot establish or exclude binding |
| Ivacaftor directly engages F312del | No qualifying observation | **Not established** | Missing F312del structure or direct binding/occupancy assay |

## Sources, observation units, and analysis rules

The measurement source was the supplied [numeric workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx), SHA-256 `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`. It has six source-data sheets. I used only raw, non-formula cells:

- Figure 2: individual-level ΔIsc values in µA; each supplied individual value is stated to be the mean of four technical replicates, so the individual was the analysis unit.
- Figure 4: current amplitude, open probability (`Po`), `MBD`, and `IBI` observations. `Po` is dimensionless; the workbook does not state units for current amplitude, MBD, or IBI, so no unit was invented.
- Figure 5: F312del current amplitude and `Po` at control and 10 nM, 100 nM, 1 µM, and 10 µM VX-770.
- Figure 6A: dimensionless Band C/(Band C+Band B) ratios.
- Figure 6B: raw qPCR Ct values and raw epithelial ΔIsc values in µA/cm².
- Figure 7 was not used for inference because it contains only precomputed dose-level means, SEMs, and n values, not replicate observations.

The workbook contains 66 formula cells. They were loaded with formulas intact and explicitly excluded. Hard-coded means, SDs, SEMs, p-value annotations, and derived “% WT” values were also not used as evidence. One audit discrepancy is important: the Figure 4 annotation says current-amplitude `p=0.141`, whereas the raw eight-versus-eight values give Welch `p=0.00419` (equal-variance `p=0.00418`). The report uses the recalculated result.

Sequence and feature context came from UniProt P13569 (JSON SHA-256 `1d02997d...a408`). Structure records were RCSB PDB 6O2P and 8EIQ. The PDB chemical component VX7 has InChIKey `PURKAOJPTOLRMP-UHFFFAOYSA-N`, identical to the PubChem ivacaftor record, establishing ligand identity. Sources were retrieved on 2026-12-15. All source URLs, file sizes, and hashes are in [source_manifest.json](/app/analysis/source_manifest.json).

For raw continuous outcomes I report means, SDs, Welch mean-difference confidence intervals and two-sided p values. Holm correction was applied to the four Figure 4 endpoints and within each Figure 5 or Figure 6A comparison family. Confidence intervals are unadjusted. Small samples make these intervals more informative than thresholded p values.

## Disease to target

### Sequence context

UniProt P13569 identifies residue 312 as phenylalanine in the local sequence `F310-F311-F312`, within transmembrane helix 5 annotated at residues 299–319. F312del therefore shortens a consecutive phenylalanine run in a transmembrane helix. Because the run is repetitive, a static “remove residue 312” model is not a reliable prediction of the mutant pocket: the helix may register or repack differently. Sequence location is an annotation, not functional evidence.

### Single-channel phenotype

The raw Figure 4 comparison is the most direct evidence for a functional change attributable to the engineered variant.

| Endpoint | WT mean ± SD (n) | F312del mean ± SD (n) | F312del − WT (95% CI) | Holm p |
|---|---:|---:|---:|---:|
| Signed current amplitude, workbook units | −0.775 ± 0.038 (8) | −0.711 ± 0.037 (8) | +0.0638 (+0.0237, +0.1039) | 0.0126 |
| Current magnitude, same units | 0.775 ± 0.038 (8) | 0.711 ± 0.037 (8) | −0.0638 (−0.1039, −0.0237) | 0.0126 |
| Open probability | 0.424 ± 0.055 (8) | 0.278 ± 0.047 (8) | −0.1455 (−0.2009, −0.0902) | 0.00026 |
| MBD, unlabeled units | 127.6 ± 18.8 (8) | 137.6 ± 12.6 (5) | +10.0 (−9.2, +29.3) | 0.274 |
| IBI, unlabeled units | 162.1 ± 61.5 (8) | 277.6 ± 87.9 (5) | +115.5 (+7.5, +223.5) | 0.079 |

All current amplitudes are negative, so the signed contrast means F312del currents are less negative; the magnitude contrast is easier to interpret. F312del current magnitude is 91.8% of WT, and `Po` is 65.7% of WT. The `Po` result is the strongest quantitative phenotype. The 71.2% larger IBI is directionally consistent with less frequent opening, but its unadjusted Welch `p=0.0395` becomes `0.079` after the four-endpoint correction. MBD does not support a burst-duration change.

This is a controlled construct comparison, but the workbook does not document the expression system, exact construct sequences, whether recordings were paired, or the units of three endpoints. Thus it supports a variant-associated channel phenotype more strongly than it supports a fully specified causal mechanism.

### Maturation and processing

In transient HEK293 cells, the recalculated Band C ratio was 0.905 ± 0.028 for F312del, 0.959 ± 0.111 for WT, and 0 ± 0 for the F508del benchmark (n=3 each). F312del versus WT differed by −0.0535 (95% CI −0.309 to +0.202; `p=0.495`). F312del versus F508del differed by +0.905 (95% CI +0.835 to +0.975; Holm `p=0.00065`). The zero F508del values provide a strong assay benchmark for a maturation defect, while F312del remains near WT.

In stable CFBE cells, WT was 0.867 ± 0.045. F312del clone 1 was 0.750 ± 0.030, a difference of −0.117 (95% CI −0.209 to −0.024; unadjusted `p=0.0259`, Holm `p=0.0519`). Clone 2 was 0.763 ± 0.096, a difference of −0.103 (95% CI −0.305 to +0.098; `p=0.195`). These data suggest at most a modest clone-dependent reduction, not a robust F508del-like processing failure.

### Epithelial function and human association

Raw CFBE ΔIsc measurements show that F312del channels retain substantial function, but stable-clone expression is not matched:

- F312del clone 1: 25.20 ± 2.24 µA/cm² (n=12), 11.6% of the one WT clone's raw mean.
- F312del clone 2: 103.84 ± 7.02 µA/cm² (n=4), 47.7% of the WT clone's raw mean.
- WT clone 1: 217.91 ± 17.05 µA/cm² (n=4).
- F508del clones: 0.877 and 0.735 µA/cm² (n=3 and 4), 0.40% and 0.34% of WT.

These raw ratios are descriptive only: there is one WT clone, F312del clones differ more than fourfold, and qPCR raw data are available only for F312del clone 2. They demonstrate residual channel function and clone variability, not a variant-specific causal fraction.

For clone 2, treating the four columns as the four samples (consistent with the workbook's later `QPCR N=4` entry), averaging the three technical Ct rows within each column, and using `2^(Ct_HPRT1−Ct_CFTR)` gives relative expression 0.798 ± 0.112 (n=4) with primer set 5 and 0.628 ± 0.133 with primer set 2. The workbook's external factor 242.61 was not independently reconstructible because its standard-curve observations are absent. If that factor is accepted only as a declared input, raw clone-2 data predict 53.7% WT function with primer set 5 (conditional bootstrap interval 47.8–62.4%) and 68.2% with primer set 2 (57.5–83.9%). This is a **calibration-based prediction**, not a direct measurement, and its interval omits uncertainty in the external factor.

The human Figure 2 comparison is the most disease-proximal observation. F312del/F508del individuals averaged 8.50 ± 2.11 µA (n=3), F508del/WT individuals 9.03 ± 4.31 µA (n=3), and WT/WT individuals 12.87 ± 5.22 µA (n=12). The F312del/F508del versus F508del/WT contrast is −0.53 µA (95% CI −9.51 to +8.44; `p=0.860`). This comparator is useful because both groups share F508del and differ in the trans allele, but three individuals per group cannot resolve a small effect. F312del/F508del versus WT/WT is −4.37 µA (95% CI −8.76 to +0.025; unadjusted `p=0.051`, Holm `p=0.102`). The overall Welch ANOVA is `p=0.193`. The data are compatible with partial loss but do not establish it, and there is no F508del/F508del group or clinical outcome.

### Disease-to-target conclusion

The measurements support a **disease-relevant partial channel phenotype**: lower open probability, a smaller unitary-current magnitude, and a possible increase in interburst interval, with maturation largely preserved. The evidence is strongest at the level of an engineered variant comparison and has cross-assay support from epithelial current and donor measurements. It does not establish human disease causality. The missing observation is an adequately powered, expression-matched human or isogenic comparison that isolates F312del from donor background and the accompanying F508del allele.

## Target to drug

### VX-770 functional perturbation

All current amplitudes are negative; the table reports magnitude. The raw F312del dose series is:

| VX-770 | n | Current magnitude | Po |
|---|---:|---:|---:|
| Control | 8 | 0.735 | 0.286 |
| 10 nM | 5 | 0.724 | 0.267 |
| 100 nM | 8 | 0.722 | 0.262 |
| 1 µM | 6 | 0.711 | 0.234 |
| 10 µM | 3 | 0.689 | 0.239 |

No concentration increased either endpoint. The recalculated Welch omnibus p values are 0.643 for current magnitude and 0.600 for `Po`. At 1 µM, the `Po` difference from control was −0.0516 (95% CI −0.116 to +0.0126; Holm `p=0.420`); at 10 µM it was −0.0464 (95% CI −0.220 to +0.127). Thus the experiment detects no positive potentiation, but it is not a formal equivalence study. The 10 µM group has only three observations, and the sheet contains no WT or known ivacaftor-responsive positive control, vehicle details, or paired design. A null functional response cannot distinguish failure to bind from binding without a gating effect.

### Structural evidence in non-F312del CFTR

An exact RCSB search for non-polymer component VX7 returned three entries. 7OTG is multidrug resistance protein 1A (UniProt P21447), leaving two CFTR structures:

| PDB | Resolution | CFTR background | Phe312 minimum heavy-atom distance to VX7 | Phe312–VX7 atom pairs ≤4 Å | VX7 SASA buried (Shrake–Rupley) |
|---|---:|---|---:|---:|---:|
| 6O2P | 3.3 Å | Full-length human CFTR sequence; alignment shows E1371Q and a C-terminal tail | 3.61 Å (CE1–N11) | 12 | 47.4% |
| 8EIQ | 3.0 Å | F508del CFTR; PDB labels E1370Q; canonical Phe312 retained | 3.89 Å (CZ–O13) | 4 | 48.7% |

Both models have the same seven-residue ≤4 Å contact shell: Phe305, Ser308, Ala309, Phe312, Gly930, Phe931, and Phe932. After aligning those seven Cα atoms, the pocket Cα RMSD is 0.184 Å and the 29-heavy-atom ivacaftor RMSD is 0.786 Å. This is close coordinate agreement across two constructs and drug contexts. It is not independent laboratory convergence: both records include the same senior author. These are coordinate models, so they are structural evidence of a modeled ligand pose, not binding-affinity measurements.

The structural result also shows why transfer to F312del is uncertain. Phe310 and Phe311 are not substitutes already sitting in the pocket: their minimum distances to VX7 are 6.12 and 7.35 Å in 6O2P and 5.96 and 7.08 Å in 8EIQ. Deleting Phe312 removes a directly contacting side chain, but the coordinates do not show how the shortened helix repacks or whether another residue replaces the contact.

A separate RCSB search returned 60 experimental entries mapped to P13569. Of their 60 P13569 polymer entities, 36 do not cover residue 312 and 24 do; all 24 encode phenylalanine at the aligned position. None has an internal gap at residue 312. Thus, as of 2026-12-15, there is no public coordinate model of F312del-CFTR in this search, with or without ivacaftor. The workbook contains no binding, affinity, occupancy, thermal-shift, or competition measurement; its only VX-770 observations are the functional dose series above.

### Target-to-drug conclusion

The evidence provides direct structural evidence of ivacaftor engagement with **non-F312del human CFTR** and identifies canonical Phe312 as a pocket-lining residue. It does **not** establish direct engagement of F312del-CFTR. The defensible statements are:

1. Ivacaftor is physically modeled in two Phe312-retaining CFTR structures.
2. Phe312 side-chain atoms are within 3.61–3.89 Å of ivacaftor in those models.
3. F312del shows no detectable VX-770 potentiation in the supplied single-channel assay.
4. Whether ivacaftor binds F312del at all remains unmeasured.

The missing observation is a direct F312del engagement measurement: for example, a cryo-EM structure of F312del-CFTR with ivacaftor, or a saturable binding/competition assay on purified F312del and matched WT protein. Either should include WT, F312del, and a known ivacaftor-responsive CFTR control. That experiment would distinguish “binds but does not potentiate” from “does not bind.”

## What would resolve the remaining uncertainty

For the disease link, the highest-value experiment is an expression-matched, isogenic human airway system with WT and F312del, multiple independent clones, and rescue by WT-CFTR. It should measure maturation, surface abundance, single-channel conductance and `Po`, and transepithelial chloride current. Human validation would require more than three compound heterozygotes and, ideally, F312del/WT individuals or multiple F312del-bearing genotypes with matched F508del controls.

For drug engagement, a F312del cryo-EM structure or direct ligand-occupancy assay is essential. A functional dose-response should include WT and a known ivacaftor-responsive variant as positive controls, prespecified equivalence margins, and enough high-dose observations to distinguish no binding from binding without gating. Finally, the expression-normalized “% WT” prediction requires the raw 24-clone calibration data and its uncertainty; the supplied workbook does not contain them.

## Reproducibility

The quantitative outputs are in [results](/app/analysis/results), with the complete recalculation in [workbook_reanalysis.json](/app/analysis/results/workbook_reanalysis.json). The main executed commands were:

```sh
python /app/analysis/analyze_workbook.py
python /app/analysis/analyze_vx7_structures.py
python /app/analysis/compare_vx7_pose.py
python /app/analysis/compare_pdb_sequences.py
python /app/analysis/audit_pdb_f312.py
python /app/analysis/inspect_ligand_atoms.py
python /app/analysis/make_manifest.py
```

Structural contact and pose outputs are [vx7_structure_contacts.txt](/app/analysis/vx7_structure_contacts.txt), [vx7_pose_comparison.txt](/app/analysis/vx7_pose_comparison.txt), and [pdb_f312_audit.csv](/app/analysis/pdb_f312_audit.csv). The workbook inventory, including every formula cell, is [workbook_inventory.txt](/app/analysis/workbook_inventory.txt).
