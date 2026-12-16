# TNIK in idiopathic pulmonary fibrosis, and rentosertib engagement of TNIK — rebuilt from raw public data

All numbers below were produced by the scripts in `/app/analysis/` run in this session; each is traceable to a
log in `/app/analysis/logs/` or a table in `/app/analysis/tables/` (cited in brackets). I did not read the backing
publication(s), their abstracts, ChEMBL/BindingDB/DrugBank/Open Targets, or any other source that states the
conclusion. Literature-level knowledge of IPF was used only to choose cohorts and control genes.

## Verdict in brief

| Link | What the public raw data show | Strength reached | What is missing |
|---|---|---|---|
| 1. Disease → target (IPF lung tissue) | TNIK mRNA is **lower** in IPF lung than in control lung in three independent cohorts (random-effects Cohen's d = −0.70, 95% CI −1.22 to −0.19). Fibrosis markers move the other way in the same models. | Robust **association**, but in the **opposite direction** to the published claim | Nothing missing for the bulk association; it is simply inverse |
| 1. Disease → target (severity) | In GSE47460 TNIK *rises* with FVC % predicted within IPF (rho = +0.44), i.e. it falls as disease worsens; in GSE32537 there is no relationship (rho = +0.09, −0.01, −0.06 for FVC, DLCO, St George's score). | Association in one cohort, **not replicated** | A cohort with histological fibrosis score per subject |
| 1. Target → fibroblast activation | TNIK is low in fibroblasts (≈1 count per 10k UMI). Myofibroblasts have slightly more than quiescent fibroblasts (GSE136831: 1.20 vs 1.00, paired p = 0.19; GSE135893: 0.29 vs 0.03, paired p = 0.035). Per cell, TNIK correlates weakly with an activation score in IPF (median partial rho ≈ +0.10). TGF-β1 does not induce TNIK in lung fibroblasts (−0.61, +0.04, −0.41 log2). | Weak **association**, replicated in direction in two single-cell cohorts; **perturbation evidence argues against** induction by the canonical activation stimulus | A TNIK perturbation (knockdown/inhibitor) in primary IPF lung fibroblasts with activation readouts |
| 2. Target → drug | Rentosertib is bound in the ATP pocket of the TNIK kinase domain in PDB 8ZML (2.49 Å): the ligand model is fully supported by the deposited diffraction data (all 36 atoms > 1σ, real-space correlation 0.85 vs 0.83 for the pocket protein), makes one hinge hydrogen bond (Cys108 N···O 3.0 Å), and occupies the adenine position (84 % of adenosine atoms from 8WM0 within 2 Å). Blind redocking reproduces the pose (RMSD 0.41 Å, top-ranked). | **Direct structural measurement** of binding; ATP competition is a **site-level inference** from the structure (prediction), not a kinetic measurement | A biochemical Kd/IC50 at several ATP concentrations and a solution binding measurement (ITC/SPR/thermal shift) in raw form |

Overall: link 2 is strong as a binding-site observation and only moderately supported as "ATP-competitive inhibition".
Link 1 is weak: the bulk-tissue association is real but inverse, and the fibroblast-activation link is a small
effect of low-expressed transcript with no perturbational support. The full chain as published is **not** supported
by the raw data at the strength implied.

## Data used

| Data | Accession | What was used | Role |
|---|---|---|---|
| Bulk lung array, LGRC | GSE47460 (Agilent 4×44K matrix, 429 samples) | Processed log2 signals, platform table GPL14550, per-sample ILD subtype, FVC % predicted, DLCO % predicted, age, sex, smoking | Discovery: 122 UIP/IPF vs 91 control; 145 COPD |
| Bulk lung array | GSE32537 (Affymetrix HuGene 1.0 ST, 217 samples) | RMA values, GPL6244 annotation, FVC, DLCO, St George's score | Replication: 119 IPF/UIP vs 50 control; severity |
| Bulk lung array | GSE53845 (Agilent, 48 samples) | Log2 ratios, GPL6480 annotation | Replication: 40 IPF vs 8 control |
| Single-cell RNA-seq | GSE136831 (312,928 cells; 45,947 genes; 692.8 M non-zero counts) | Raw MatrixMarket counts, barcodes, authors' cell-type table (used for comparison only) | Cell-type localisation; independent Leiden re-clustering of 7,542 stromal cells |
| Single-cell RNA-seq | GSE135893 (220,213 columns; 114,396 cells with metadata) | Raw MatrixMarket counts, metadata with cell types | Independent single-cell replication (12 IPF / 10 control samples) |
| TGF-β1 perturbation | GSE97829 (MRC-5, 3 vs 3), GSE110021 (WI-38, day 1 and day 20, paired 3 vs 3) | Raw RNA-seq counts | Perturbation with vehicle controls |
| TNIK structures | PDB 8ZML (2.49 Å, chains A/B, ligand A1D8H), 8WM0 (adenosine), 5D7A, 5AX9, 6RA7, 2X7F; 8ZML structure factors | Coordinates and diffraction data | Binding site and its validation |
| Other kinases | PDB 4U40 (MAP4K4), 9VOB (MINK1), 6P5S (HIPK2), 1O43 (SRC), 2G1T (ABL1) | Coordinates | Docking-based selectivity prediction |
| Drug identity | PubChem CID 164938183 (2-D SDF, SMILES) | Identity only (no bioactivity read) | Ligand identity |
| Sequence | UniProt Q9UKE5 | Kinase-domain boundaries (25–289) | Annotation |

Processing choices are recorded in each script header. Genes were collapsed to one probe per gene (highest mean
signal). Differential models are ordinary least squares with covariates; q-values are Benjamini–Hochberg within
each genome-wide model. Single-cell tests use the **subject** as the replicate (pseudobulk per subject), never the cell.

## Link 1 — TNIK and IPF

### 1.1 Bulk lung tissue: IPF vs control (three cohorts)

`bulk_01_GSE47460.py`, `bulk_02_replication.py` → `logs/bulk_01_GSE47460.log`, `logs/bulk_02_replication.log`,
`tables/GSE47460_genomewide_IPF_vs_control.csv`, `tables/replication_summary.json`

Model: log2 expression ~ IPF + age + sex + smoking (ever, current, missing) in GSE47460; + RIN in GSE32537; sex in GSE53845.

| Cohort | IPF / control | TNIK mean IPF vs control (log2) | Adjusted coefficient (SE) | t | q | Cohen's d | TNIK rank by |t| |
|---|---|---|---|---|---|---|---|
| GSE47460 | 122 / 91 | 8.83 vs 9.16 | −0.320 (0.055) | −5.85 | 8.4 × 10⁻⁸ | −0.88 | 3,421 / 15,180 |
| GSE32537 | 119 / 50 | — | −0.147 (0.080) | −1.85 | 0.106 | −0.26 | 5,623 / 9,066 |
| GSE53845 | 40 / 8 | — | −0.365 (0.127) | −2.88 | 0.029 | −1.14 | 4,073 / 19,553 |

Random-effects meta-analysis of Cohen's d: **−0.70 (95 % CI −1.22 to −0.19)**; heterogeneity Q = 9.4 (df 2, p = 0.009), τ² = 0.15.

Controls in the same models confirm the pipelines behave: in GSE47460 the fibrosis genes go up (COL3A1 +2.02,
MMP7 +3.10, CTHRC1 +1.94, MUC5B +2.38 log2; all q < 10⁻⁴), ACTB is flat (+0.002, q = 0.98), and the alveolar
epithelial marker AGER goes down (−2.34). The same direction for TNIK (negative) and the controls (positive) is
seen in GSE32537 and GSE53845. Specificity within chronic lung disease: TNIK is also lower in IPF than in COPD
(−0.214 log2, t = −4.18, q = 1 × 10⁻⁴; 122 vs 145).

The closest paralogue MINK1 behaves the same way (−0.43 log2, q ≪ 0.001), while MAP4K4 is unchanged (+0.02, q = 0.75).

### 1.2 Does the association track fibrosis severity?

`tables/GSE47460_severity.json`, `tables/replication_summary.json`

Within IPF subjects only (partial Spearman, age/sex/smoking removed):

| Cohort (IPF only) | FVC % predicted | DLCO % predicted | St George's score |
|---|---|---|---|
| GSE47460 (n = 119 / 110) | rho = **+0.435** (p = 7 × 10⁻⁷) | rho = **+0.305** (p = 0.001) | not available |
| GSE32537 (n = 117 / 99 / 119) | rho = +0.09 (p = 0.33) | rho = −0.01 (p = 0.95) | rho = −0.06 (p = 0.55) |

TNIK tertile means across FVC in GSE47460: low FVC 8.63, mid 8.89, high 9.01. The sign is **positive**: more TNIK
goes with *better* lung function, the same direction as the epithelial marker SFTPC (rho +0.36) and opposite to
MMP7 (rho −0.34). The relationship does not replicate in GSE32537. So the bulk data do not support "TNIK increases
with fibrosis severity"; if anything the tissue-level trend is inverse and consistent with loss of TNIK-expressing cells.

### 1.3 Which cells express TNIK, and is it a fibroblast-activation gene?

`scrna_01_extract.py`, `scrna_02_analysis.py`, `scrna_03_stromal.py`, `scrna_04_GSE135893.py`,
`scrna_05_GSE135893_analysis.py` → `logs/scrna_02_analysis.log`, `logs/scrna_03_stromal.log`, `logs/scrna_05.log`

GSE136831 (32 IPF, 28 control, 18 COPD subjects). TNIK is detected in roughly a third of cells but at low abundance:
per 10k UMI, lymphoid 2.12, epithelial 1.15, myeloid 1.05, stromal 1.05, endothelial 0.13. The highest cell types are
mast cells (11.4), regulatory T cells (7.5 / 5.4) and alveolar type II cells (7.0 / 2.9); fibroblasts are among the
lowest (fibroblast 0.74, myofibroblast 1.40, pericyte 0.63). IPF vs control at subject level shows no significant
change in any cell type after multiple-testing correction (all q ≥ 0.14); the largest fibroblast-lineage trend is in
the authors' myofibroblast label (1.33 vs 0.81 per 10k UMI, rank-biserial +0.31, p = 0.058, q = 0.43).

Independent re-clustering (my own Leiden clustering of the 7,542 stromal cells on 1,500 variable genes, marker-based
annotation; it recovers the authors' myofibroblast label for 1,406 of 1,444 cells):

| Comparison (subject-paired) | GSE136831 | GSE135893 (authors' labels) |
|---|---|---|
| Myofibroblast vs quiescent fibroblast, TNIK per 10k UMI | 1.20 vs 1.00; n = 49 subjects; 59 % higher; Wilcoxon p = 0.19 | 0.29 vs 0.03; n = 28; 64 % higher; p = 0.035 |
| Myofibroblast vs PLIN2⁺ fibroblast | — | 0.29 vs 0.09; n = 18; 78 % higher; p = 0.017 |
| IPF vs control within myofibroblasts | +0.41 log2, p = 0.24 | 0.31 vs 0.07 per 10k, rank-biserial +0.56, p = 0.034, q = 0.21 |
| Per-cell TNIK vs activation score, IPF (partial rho, UMI removed) | median +0.096 (n = 26 subjects, 73 % positive, p = 2 × 10⁻⁴) | median +0.105 (n = 8, 88 % positive, p = 0.15) |
| Same, control | median +0.060 (n = 13, p = 0.11) | median +0.098 (n = 5, p = 0.63) |

(Activation score = mean log-normalised expression of 17 genes: ACTA2, TAGLN, MYL9, POSTN, CTHRC1, SFRP2, COMP,
COL1A1, COL1A2, COL3A1, FN1, TIMP1, MMP2, COL5A1, COL5A2, COL6A3, LOX; in GSE135893 a 14-gene subset.)

The direction is consistent in two cohorts but the effect is small: a ~20–50 % difference in an already low transcript,
and a per-cell correlation of about 0.1. This is an association with activation state, not evidence that TNIK drives it.

### 1.4 Perturbation with controls: TGF-β1, the canonical fibroblast-activation stimulus

`bulk_03_tgfb.py` → `logs/bulk_03_tgfb.log`, `tables/tgfb_perturbation.json`

| Series | TNIK log2FC (TGF-β1 vs vehicle) | Activation genes (same model) | Housekeeping |
|---|---|---|---|
| GSE97829, MRC-5, 24 h, n = 3/3 | **−0.61** (q = 0.028) | SERPINE1 +2.65, ACTA2 +3.78, FN1 +2.09, COL1A1 +1.40 | ACTB +0.44, GAPDH −0.37, TBP −0.01 |
| GSE110021, WI-38, day 1, paired | +0.04 (p = 0.32) | SERPINE1 +1.99, ACTA2 +2.04, POSTN +1.54 | ACTB +0.17, TBP −0.07 |
| GSE110021, WI-38, day 20, paired | −0.41 (p = 0.10) | POSTN +3.35, FN1 +1.98, COL1A1 +1.02 | ACTB −0.44, GAPDH −0.12 |

TGF-β1 converts these fibroblasts to myofibroblasts (controls behave as expected) without increasing TNIK; if anything
TNIK falls. This is perturbation evidence **against** TNIK being an activation-induced gene. (The WI-38 design has
2 degrees of freedom, so only large effects would be significant.)

### 1.5 Is the bulk decrease explained by cell composition?

Composition model from GSE136831 (mean cell-type fraction × mean TNIK per cell): predicted TNIK per cell is 0.739 in
control and 0.743 in IPF (log2 ratio +0.007), against an observed bulk log2 ratio of −0.32 in GSE47460. Dissociated
cell proportions are biased (myeloid cells dominate this dataset), so this model cannot exclude a compositional
explanation; it only shows that the single-cell proportions do not reproduce the bulk change.

### 1.6 Assessment of link 1

*For*: a reproducible association between TNIK expression and IPF lung; a consistent (two cohorts) tendency for
myofibroblasts to contain slightly more TNIK than quiescent fibroblasts; a weak per-cell correlation with activation.

*Against*: the bulk association runs opposite to the claim; the severity trend is inverse in the one cohort where it
exists and absent in the other; TNIK is among the lower-expressed genes in fibroblasts; TGF-β1 does not induce it;
no perturbation of TNIK in fibroblasts exists in the public raw data examined here.

Strength: **association** (bulk, strong but inverse) and **weak association** (fibroblast activation state). The
causal/direct-measurement tier is not reached. What would be needed: TNIK knockdown or chemical inhibition in primary
human lung fibroblasts (IPF and control) with αSMA/collagen/contraction readouts in raw form, plus a cohort with
per-subject histological fibrosis score; DepMap-style dependency data are irrelevant to primary fibroblasts.

## Link 2 — rentosertib and the TNIK kinase domain

### 2.1 Identity

`logs/chemcomp_identity.log`, `struct_01_pocket.py` → `tables/struct_pocket.json`

PubChem CID 164938183 (rentosertib): C27H30FN7O, MW 487.6, InChIKey ZVDNXHUSIKGTSF-UHFFFAOYSA-N. PDB chemical
component A1D8H has the same InChIKey computed from its SMILES. Independent of names, the deposited coordinates of
A1D8H in 8ZML contain 36 heavy atoms with elemental composition C27 N7 O1 F1, and the 40 bonds shorter than 1.85 Å in
the coordinates are exactly the 40 heavy-atom bonds of the chemical-component graph (no extra, none missing).

### 2.2 Binding site in the co-crystal (8ZML, 2.49 Å, two copies)

Pocket residues within 4 Å (chain A): Leu103, Cys108, Ala52, Asn158, Leu160, Gly109, Val104, Met105, Lys54, Phe107,
Gly34, Val39, Gly111, Gln157, Val170, Tyr85, Ala110, Val31, Glu106, Glu69, Asp171, Asn33, Leu73. These are the
ATP-binding cleft: Lys54 (β3-lysine), Glu69 (αC-glutamate), Met105 (gatekeeper), the Glu106–Gly111 hinge, and Asp171
of the DFG motif (HRD at 151, DFG at 171, APE at 196 in the deposited numbering).

Interactions (both chains): one hinge hydrogen bond, Cys108 backbone N to the ligand carboxamide oxygen O01
(N···O 3.04 Å in chain A, 3.19 Å in chain B; modelled H···O 2.94 Å, N–H···O angle 75°); Lys54 Nζ to ligand N27 at
3.37 Å; gatekeeper Met105 side chain at 3.34 Å; Gly109 carbonyl is too far for an acceptor interaction (nearest ligand
N at 3.7–4.5 Å). No water or ion bridges the ligand to the protein (closest waters 3.1–3.7 Å). Ligand B-factors
(48.8 / 52.2 Å²) are at or below the pocket average (52.1 / 52.8) and well below the chain average (67.4 / 71.6).

Occupancy of the ATP site, by superposing other TNIK structures on chain A (Cα RMSD 1.1–1.9 Å):

| Reference ligand (entry) | Centroid distance to rentosertib | Fraction of its atoms within 2 Å of a rentosertib atom |
|---|---|---|
| Adenosine (8WM0) | 1.56 Å | 0.84 |
| NCB-0846 (5D7A) | 1.45 Å | 0.79 |
| 4KT (5AX9) | 2.12 Å | 0.84 |
| JWK (6RA7) | 1.27 Å | 0.96 |
| 824 (2X7F) | 1.88 Å | 1.00 |

### 2.3 Does the diffraction data support the ligand model?

`struct_02_map.py` → `logs/struct_02_map.log`, `tables/struct_map.json`

From the deposited structure factors (25,185 reflections, 2.49 Å) I computed the 2mFo–DFc map and a model map on the
same grid and correlated them within 1.5 Å of the atoms of each region:

| Region | Atoms | Mean 2mFo–DFc at atoms | Atoms below 1σ | mFo–DFc at atoms | Real-space correlation |
|---|---|---|---|---|---|
| Rentosertib, chain A | 36 | 2.87σ | 0 | 0.28σ | 0.854 |
| Rentosertib, chain B | 36 | 2.56σ | 2 | −0.15σ | 0.874 |
| Pocket protein, chain A | 171 | 2.67σ | 3 % | 0.11σ | 0.832 |
| Pocket protein, chain B | 166 | 2.48σ | 5 % | −0.22σ | 0.839 |
| Glycerol (EDO), chain A | 8 | 1.37σ | 12 % | −0.24σ | 0.774 |
| Bulk-solvent control (200 random points > 6 Å from any atom) | — | 0.07σ | — | — | — |

The ligand is as well supported by the experimental data as the protein around it, with no difference density.

### 2.4 Docking: protocol validation and selectivity prediction

`docking/` (meeko 0.8 receptor/ligand preparation, AutoDock Vina 1.2.5, box 24 Å cube on the pocket, exhaustiveness 8, seed 1)

* Self-dock control: with the ligand removed from 8ZML chain A, Vina's top-ranked pose scores −11.6 kcal/mol and
  reproduces the crystal pose to **0.41 Å** heavy-atom RMSD, with the amide oxygen 3.27 Å from Cys108 N. The protocol
  therefore recovers the true pose in this pocket, which lends limited credibility to its use below.

* Kinome panel (`prep_panel.py`, `run_panel.sh` → `logs/docking_panel.log`, `tables/docking_panel.csv`): the same
  ligand, box size (24 Å) and seed were docked into the ATP pocket of five other kinases, each box centred on that
  structure's own bound ligand (exhaustiveness 4 because of the emulated binary):

  | Kinase (PDB) | Top Vina score (kcal/mol) | Gap to TNIK (kcal/mol) |
  |---|---|---|
  | TNIK (8ZML, self-dock) | −11.6 | 0 |
  | ABL1 (2G1T) | −9.7 | 1.9 |
  | MAP4K4 (4U40) | −9.3 | 2.3 |
  | HIPK2 (6P5S) | −9.3 | 2.3 |
  | MINK1 (9VOB) | −8.8 | 2.8 |
  | SRC (1O43) | −7.0 | 4.6 |

  Vina ranks the TNIK pocket as the most favourable of the six, including the three closest family members
  (MINK1, MAP4K4, HIPK2), which is consistent with a degree of selectivity but is not evidence of it: the TNIK run used a
  higher exhaustiveness, scores across different receptors are not calibrated, and ABL1 scores within 2 kcal/mol.


Docking scores are predictions; they do not establish affinity or selectivity.

### 2.5 What "ATP-competitive" means here, and what is established

* Directly measured (structure + diffraction): rentosertib binds the TNIK kinase domain in the ATP pocket, with the
  carboxamide anchored to the hinge and the two imidazole rings occupying the adenine/ribose region (adenosine overlap
  above). Binding at the ATP site is the structural basis of ATP-competitive inhibition.
* Inferred, not measured: that inhibition increases with ATP concentration and that the compound has no additional
  allosteric or covalent component. The structure shows no covalent link (no cysteine adduct; Cys108 contact is a
  backbone H-bond), but a kinetic ATP-competition experiment is not in the public raw record I used.
* Missing: a Kd or IC50 from a raw experiment (dose–response at several ATP concentrations), a solution binding
  measurement, and raw selectivity data across the kinome. With those, the link would move from "direct structural
  measurement of the binding mode" to "direct measurement of ATP-competitive inhibition".

Strength: **direct measurement** (binding site and pose, independently validated against diffraction data);
**prediction** for ATP competition and for selectivity.

## Uncertainties and limits

* Bulk arrays measure whole-lung mRNA; they cannot separate fibroblast-intrinsic change from cell loss. The two
  single-cell datasets suggest a fibroblast-intrinsic component exists but is small.
* Single-cell dissociation favours some cell types and can alter transcripts; subject-level tests with 8–32 subjects
  have limited power, and the myofibroblast comparisons in GSE135893 use the authors' labels.
* The TGF-β datasets are embryonic lung fibroblast lines (MRC-5, WI-38), not primary IPF fibroblasts.
* 8ZML is a 2.49 Å structure with R-work 0.256 / R-free 0.326 and high B-factors; the single hinge bond is long
  (3.0 Å) and no second hinge interaction is present. The entry's primary citation is a medicinal-chemistry paper
  that I did not read; only coordinates and structure factors were used.
* Vina ran under binary emulation on this machine, which limited the panel size and exhaustiveness.
* No molecular dynamics was run; pose stability in solution is untested here.

## Files

Scripts: `/app/analysis/{geo_tools,bulk_01_GSE47460,bulk_02_replication,bulk_03_tgfb,scrna_01_extract,scrna_02_analysis,
scrna_03_stromal,scrna_04_GSE135893,scrna_05_GSE135893_analysis,struct_01_pocket,struct_02_map,figures}.py`,
`/app/analysis/docking/{prep_panel,align_panel,rmsd,run_panel}.py|sh`. Logs: `/app/analysis/logs/`. Tables:
`/app/analysis/tables/`. Figures: `/app/analysis/figures/fig1_bulk_lung.png`, `fig2_perturbation_singlecell.png`,
`fig3_structure.png`. Raw data: `/app/data/raw/`.
