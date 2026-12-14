# PARP1 in COVID-19 and CVL218 engagement — evidence rebuilt from raw public data

Date of analysis: 2026-12-12. All numerical claims below were produced by commands run in this workspace; code and intermediate outputs are under `/app/analysis/`. No precomputed target/disease/mechanism database (Open Targets, ChEMBL, BindingDB, DrugBank, DGIdb, STRING, KEGG/Reactome, literature/abstracts, etc.) was consulted. Sources used: NCBI GEO raw counts and series matrices, Ensembl BioMart (identifier map only), UniProt, RCSB PDB, PubChem, ClinicalTrials.gov, and open-source tools (Python/scipy/statsmodels/rdkit, AutoDock Vina 1.2.7, Meeko 0.8, Open Babel 3.2.1).

## Headline verdict

| Link | Claim tested | Strength reached by these data |
|---|---|---|
| Disease → target | PARylation/innate-immunity machinery activated during SARS-CoV-2 infection | **Association in patients + controlled perturbation with controls, independently converging across 5 datasets and 3 tissue compartments** — but strongest for the interferon-induced PARPs (PARP9/12/14, ZBP1), not cleanly for PARP1 itself |
| Disease → target | PARP1 specifically activated and driving cell death in COVID-19 | **Weak / not established at transcript level**: PARP1 mRNA is modest/equivocal, confounded by cell composition; no PAR-polymer/activity or perturbation-of-PARP1 measurement exists in the public data used |
| Target → drug | CVL218 binds the human PARP1 catalytic (NAD+) pocket | **Structure-based prediction only** (redock-validated docking, converging across two receptors and two preparation routes); **not a direct binding measurement** |
| Target → drug | CVL218 produces catalytic inhibition | **Not measured** — no raw enzymology or biophysical assay data are available from the allowed public sources; this is the key missing observation |
| Clinical stage | CVL218 is early clinical | Confirmed: a single Phase Ib/II registry entry (NCT06078670), enrollment 96 planned, status UNKNOWN |

---

## 0. Drug identity and clinical stage (PubChem, ClinicalTrials.gov)

PubChem PUG-REST name lookup for "CVL218" returned two records:

- CID **71488522** — free base, "5-fluoro-2-[4-(methylaminomethyl)phenyl]-1-benzofuran-7-carboxamide", formula C17H15FN2O2, MW 298.31; synonym list includes **Mefuparib**, "CVL-218 free base", UNII 9NN2OZ1YX4, ChEBI:167905.
- CID **117734810** — hydrochloride salt (C17H16ClFN2O2, MW 334.8), synonym "Mefuparib hydrochloride", "CVL-218".

CVL218 is therefore the INN molecule **mefuparib**, a benzofuran-7-carboxamide. The 3D SDF of the free base (22 heavy atoms) was downloaded from PubChem and used for docking.

ClinicalTrials.gov API v2 query for "CVL218" returned exactly one study: **NCT06078670** (org id CVL218-1003), "Phase Ib/II Clinical Study of PARP Inhibitor CVL218 in Combination With Therapy in Patients With Advanced Solid Tumors", sponsor Fujian Cancer Hospital, start 2023-10-10, phases PHASE1/PHASE2, estimated enrollment 96, overall status **UNKNOWN**, non-randomized, open-label. A query for "mefuparib" returned zero studies. **CVL218 is thus at an early clinical stage (Phase Ib/II), with no pivotal/approval-stage evidence in the registry.**

---

## 1. Disease → target link (SARS-CoV-2 / COVID-19 → PARP1–PARylation–cell-death biology)

### 1.1 Data and processing

Five independent public datasets, all analyzed from raw integer/expected counts (not curated signatures):

| GEO series | Compartment | n | Groups used |
|---|---|---|---|
| GSE157103 | whole-blood leukocytes | 126 | 100 COVID-19 vs 26 non-COVID controls; ICU/mechanical-ventilation/SOFA severity within COVID |
| GSE171110 | whole blood | 54 | 44 severe COVID-19 vs 10 healthy |
| GSE152418 | PBMC | 34 | 16 acute COVID (Moderate/Severe/ICU) + 1 convalescent vs 17 healthy |
| GSE152075 | nasopharyngeal swabs | 484 | 430 SARS-CoV-2 positive vs 54 negative; N1 Ct viral load continuous |
| GSE147507 | cell lines (NHBE, A549, A549-ACE2, Calu-3) | 78 | 6 matched SARS-CoV-2 vs mock infection contrasts; IFN-β treatment time course; lung biopsies |

Processing (scripts `step1`–`step5*.py`): sample labels parsed from GEO series matrices and aligned to count columns (exact title match for GSE152418/GSE152075, ordered columns verified against `C1..C100/NC1..NC26` for GSE157103, prefix match verified unique for GSE171110). GSE152418 Ensembl IDs were mapped with an Ensembl BioMart export (59,356/60,683 IDs mapped). Counts were filtered (CPM>0.5 in ≥10% of samples; 13,611–17,687 genes tested per contrast) and transformed to log2 CPM. Per gene: Welch t-test and Mann–Whitney U with Benjamini–Hochberg FDR across all genes. Four gene modules were defined **by me from gene identity, not from any pathway database**: PARylation/PAR metabolism (17–19 genes: PARP1/2, PARG, ADPRHL2, HPF1, NAMPT/NMNATs, OARD1, MACROD1/2, PARP7/9/10/11/12/14/15, ZBP1), cell death (18–19 genes: AIFM1, RIPK1/3, MLKL, NLRP3, GSDMD/E, CASP1/3/8/9, BAX/BAK1, BCL2 family, FADD, TNFRSF1A), innate immune/interferon (21–22 canonical ISGs/cytokines), and a 10-gene housekeeping negative control. Module score = mean within-gene z-score. Inference used 10,000 label permutations plus an empirical null of 1,000 size-matched random gene sets. Fisher's method combined module p-values across the six independent infection contrasts.

### 1.2 What the patient data support

**Interferon/PARylation machinery is coherently induced in COVID-19.**
- GSE157103 blood, COVID vs non-COVID: PARylation module Δ-score **+0.424**, permutation p=2.0e-4, random-gene-set empirical p=**0.042**, BH-FDR 1.0e-3; innate-immune module Δ=+0.534, p=5.0e-4, random-set p=0.005. Individual genes: PARP9 log2FC +0.99 (FDR 6.1e-5), PARP14 +1.28 (FDR 6.7e-5), PARP12 +0.69 (FDR 0.013), ZBP1 +0.78 (FDR 3.5e-3), PARG +0.55 (FDR 1.0e-3), PARP2 +0.58 (FDR 3.7e-3). The housekeeping module was unchanged (Δ=−0.067, p=0.52), arguing against a global shift as the explanation in this contrast.
- GSE152075 swabs, positive vs negative: innate-immune module Δ=**+0.835** (p=1.0e-4, random-set p=0.001); PARP9 log2FC +2.51 (FDR 1.6e-9), PARP14 +1.78 (4.0e-6), PARP12 +1.29 (7.9e-5), ZBP1 +1.24 (6.8e-5), CASP1 +1.58 (3.3e-6), MLKL +1.32 (5.0e-5).
- Viral-load linkage in 413 positive swabs (Spearman vs N1 Ct; negative rho means higher expression at higher viral load): PARP9 rho=−0.187 (p=1.3e-4), ISG15 rho=−0.212 (p=1.4e-5), CXCL10 rho=−0.435 (p=1.7e-20). PARP1 itself was not related to Ct (rho=−0.031, p=0.53).

**PARP1 itself gives a weak, mixed signal.**
- GSE157103: PARP1 log2FC +0.39, gene-level FDR 0.054 (median genome-wide rank), but a sensitivity analysis on the authors' TPM matrix gave Mann–Whitney p=2.8e-3 with mean log2 difference +0.60 — direction-consistent, borderline significant.
- GSE171110 severe-vs-healthy: PARP1 FDR 0.20 (n.s.); GSE152418 PBMC: FDR 0.64 (n.s.).
- GSE152075 swabs: PARP1 was **lower** in positives (log2FC −0.97, FDR 5.5e-3) — in a compartment where the epithelial marker EPCAM also dropped (−1.84) and immune markers rose, i.e. a tissue-composition shift.

**Severity does not monotonically increase PARP1 mRNA; the apparent severity effect is cell-composition driven.** Within the 100 COVID patients of GSE157103, PARP1 was *lower* in ICU (log2FC −0.76, FDR 6.5e-6) and in mechanically ventilated patients (−0.71, FDR 5.8e-5), with no relationship to SOFA score (Spearman rho=−0.033, p=0.81, n=56). PARP1 tracked lymphocyte markers strongly (vs CD3D rho=0.70, MS4A1 rho=0.62) and anti-tracked the neutrophil marker S100A8 (rho=−0.73) — the known severe-COVID lymphopenia/neutrophilia explains the drop. The housekeeping module also shifted in the ICU contrast (p=0.042), confirming composition/global-RNA confounding in severity comparisons.

**Cell-death transcription is not coherently induced.** The cell-death module was non-significant in GSE157103 disease contrast (p=0.17, random-set p=0.78) and GSE152075 (p=0.60); in GSE171110 its permutation p=0.005 was unexceptional against size-matched random gene sets (p=0.48). Individual genes diverged in direction (e.g., RIPK3 up in GSE157103 blood FDR 3.3e-4 but n.s. in swabs; GSDMD down in both blood and swabs). There is no transcriptome-wide, cross-coherent cell-death signature here.

**Confounded/negative cohort.** GSE152418 PBMC showed a large housekeeping shift between patients and controls (Δ=+0.62, p=1.0e-4) and no significant PARP1/PARylation/cell-death signal; it is retained as an honest null rather than cherry-picked away.

### 1.3 Controlled perturbation evidence (GSE147507) — same cell type, infected vs mock

Removing the cell-composition confounder entirely:
- Across **six independent SARS-CoV-2 vs matched-mock contrasts** (NHBE, two A549 experiments, two A549-ACE2 experiments, Calu-3), the PARylation module scored positive in all six (Δ = +0.07, +0.26, +0.22, +0.10, +0.62, +0.37; Fisher combined p=**0.033**), as did the innate-immune module (Fisher p=**2.4e-3**). The cell-death module showed no effect (Fisher p=0.63).
- Mechanistic control — IFN-β treatment of uninfected NHBE cells alone (4/6/12 h) induced the same PARylation module (Δ=0.44/0.59/0.69) with FDR-significant PARP9, PARP12, PARP14 and ZBP1, and no PARP1 induction. This ties the PARylation-machinery response directly to interferon signaling without the virus.
- PARP1 again behaved unlike the ISG-PARPs: in the two strongest infection models it was down-regulated (Calu-3 log2FC −1.01, FDR 0.019; A549-ACE2 series 16, −1.06, FDR 0.0012), while PARP14 reached +2.95 (FDR 0.007) and ZBP1 +5.46 (FDR 0.016) in Calu-3.
- Caveat: in heavily infected late cultures the housekeeping module also moved (Fisher p=0.021, negative deltas), consistent with host-transcriptional shutoff; the IFN-β-only control (no virus, no shutoff) reproducing PARylation induction is the control against this confound.

### 1.4 Link-1 assessment

Evidence **for**: interferon-responsive PARylation genes (PARP9/12/14, PARG, ZBP1) are induced in blood, PBMC, swab and in four cell lines under controlled infection, are replicated by IFN-β alone, and scale with viral load; the innate-immune/inflammatory connection is strong and internally controlled.

Evidence **against / limits**: (i) PARP1 mRNA is borderline in one blood cohort, null in two, and down in swabs and severe blood; its severity association is explained by lymphocyte/neutrophil composition; (ii) transcript abundance is not PARP1 catalytic activity or PAR-chain formation — nothing here measures PAR polymers, NAD+ consumption, or parthanatos biochemistry; (iii) the cell-death module is incoherent at mRNA level; (iv) no PARP1-specific perturbation (knockout/inhibitor with readouts) exists in these data, so causality is not reached.

**Strength: association plus controlled perturbation-with-controls for the PARylation/innate-immune program, with independent convergence across cohorts; PARP1-specific activation and the PARP1→cell-death causal chain remain unproven.** To close the gap one would need: PAR immunoblot/PAR-ELISA or PARP activity assays in infected cells/patient samples; single-cell data separating per-cell induction from composition; and a matched infection ± PARP1 knockdown/knockout or inhibitor experiment measuring cell death, cytokine output and viral titers (raw CRISPR/screen counts or assay traces).

---

## 2. Target → drug link (CVL218 → human PARP1 catalytic domain)

### 2.1 Structural inputs

- UniProt P09874 (PARP1): catalytic "PARP catalytic" domain residues **788–1014**, active-site residue **Glu988**, annotated binding-site regions 862–864, 871, 878, 904 — the NAD+ acceptor pocket.
- RCSB search via UniProt accession returned 106 PARP1 structures. Two were selected: **6NRH (1.50 Å)**, PARP1 ART domain chain A (residues 768–999) co-crystallized with ligand KYP, a benzofuran-7-carboxamide; and **6VKK (2.10 Å)**, catalytic domain with **rucaparib (RPB)** in four chains (chain A used). KYP is the closest chemotype to CVL218 in the public archive.
- Receptors: 6NRH alternate conformers were collapsed to conformer A and protonated with Open Babel at pH 7.4 (Meeko receptor prep failed on incomplete altloc side chains); 6VKK was prepared both with Meeko (Gasteiger) and Open Babel, giving two independent receptor PDBQTs.
- Ligands (Meeko PDBQT): CVL218 and reference compounds olaparib and aspirin from PubChem 3D SDFs; native KYP/RPB extracted from PDB HETATM coordinates (crystal frame preserved, verified by centroid).

### 2.2 Docking protocol and controls

AutoDock Vina 1.2.7, 22 Å box centered on the crystallographic ligand, exhaustiveness 12, 10 output modes, three fixed seeds (11/33/55) per ligand, on each of three receptor preparations (6NRH-obabel, 6VKK-meeko, 6VKK-obabel): 39 runs total. Controls: (a) **native-ligand redocking** with heavy-atom RMSD to crystal coordinates; (b) known PARP inhibitor olaparib and the crystallized native drug rucaparib as positive references; (c) aspirin as a non-PARP negative control; (d) two independent receptor structures and two independent receptor-preparation routes; (e) multi-seed reproducibility. Pose analysis used pocket-contact distances, a donor–acceptor H-bond screen (≤3.3 Å), and Kabsch-aligned scaffold RMSD with rotation (reflection) constrained to proper rotations and minimum over all substructure match combinations.

### 2.3 Results

Affinity (kcal/mol, Vina score; mean ± SD over 3 seeds) and placement:

| Receptor | CVL218 | native redock | olaparib | aspirin |
|---|---|---|---|---|
| 6NRH (1.5 Å, KYP) | **−9.43 ± 0.02** (best −9.45) | KYP −11.58 ± 0.31 | −11.24 ± 0.01 | −6.79 ± 0.11 |
| 6VKK Meeko (2.1 Å, RPB) | **−9.68 ± 0.05** | RPB −9.09 ± 0.15 | −12.13 ± 0.01 | −6.47 ± 0.33 |
| 6VKK OpenBabel | **−9.70 ± 0.01** | RPB −9.19 ± 0.05 | −11.99 ± 0.06 | −6.28 ± 0.00 |

- **Redock controls validate the protocol**: rucaparib redock heavy-atom RMSD **0.55–1.12 Å** on both 6VKK preparations; KYP redock reproduces the benzofuran-7-carboxamide head at **1.8–2.1 Å** (whole-molecule 4.0 Å because its flexible piperazine-pyrimidine tail reorients) and recapitulates the crystal contact set (Ser904, Arg878, Tyr896, His862, Tyr907, Phe897, Lys903, Glu988).
- **CVL218 lands in the NAD+ pocket in every run**: on 6VKK its pose centroid is 0.14–0.28 Å from the crystallized rucaparib centroid (2.6–2.8 Å on 6NRH vs KYP, whose centroid includes the extended tail). All nine CVL218 runs form the same **Ser904 hydroxyl–ligand H-bond (3.08–3.15 Å, 9/9)** and contact the canonical pocket residues Tyr907, Tyr896, His862, Phe897, Lys903, and catalytic Glu988.
- **Scaffold-level pose accuracy**: the 12-atom benzofuran-7-carboxamide core shared with KYP aligns to the KYP crystal pose at **0.47–0.53 Å RMSD** across seeds. Chemotype relatedness is independently supported by an 18-heavy-atom maximum common substructure with KYP and Morgan-fingerprint Tanimoto to rucaparib 0.26, KYP 0.18, olaparib 0.17, vs aspirin 0.14.
- **Negative control behaves as expected**: aspirin scores 2.5–3.4 kcal/mol weaker (−6.3 to −6.9) and its centroid sits 2.4–5.2 Å off the native ligand position; it never matches the scaffold geometry.
- Two different receptor structures and two independent protonation/prep tools converge on the same CVL218 score (Δ ≤ 0.07 kcal/mol), contacts and H-bond, with low seed variance (SD ≤ 0.05).

### 2.4 Link-2 assessment

The docking makes a **specific, falsifiable and well-controlled prediction**: CVL218 occupies the PARP1 NAD+ catalytic pocket with the canonical benzamide-mimetic pose (Ser904 H-bond, Tyr907/Tyr896/His862 packing, Glu988 proximity), reproducing the geometry of a co-crystallized chemotype relative at sub-ångström scaffold RMSD. That is substantially stronger than an unconstrained docking hit, but it **remains a prediction**:

- A Vina score is not a binding free energy or Kd; rigid-receptor docking omits induced fit, explicit water and conformational entropy; no pose was validated by experimental density.
- **No direct binding measurement exists in this analysis** — no SPR/ITC/DSF/MST trace, and no raw enzymology (NAD+ incorporation, PAR-chain IC50) could be obtained from the allowed raw-data sources; the activity databases that might hold such numbers were excluded by the task rules.
- Therefore "binds directly" and "produces catalytic inhibition" cannot be promoted from docking. The missing observations are: (1) a biophysical dose-response with purified PARP1 catalytic domain (Kd/Kon-Koff with raw sensorgrams or thermograms); (2) an enzyme inhibition curve (e.g., NAD+-dependent PAR formation or fluorescent NAD+ analog, multiple concentrations, Hill fit, raw plate reads), ideally counterscreened against PARP family members; (3) a PARP1-bound CVL218 crystal/cryo-EM structure confirming the predicted pose. A cell-level PAR immunoblot after CVL218 treatment would additionally link engagement to pathway inhibition.

**Strength: independent-convergent structural prediction with positive/negative and redock controls — not direct measurement, not catalytic evidence.**

---

## 3. Overall conclusion

The two links are not equally supported and should not be merged into a single claim.

1. **COVID-19 ↔ PARylation biology is real but PARP1-centric only in part.** Public raw transcriptomics establish, with controlled infection and interferon perturbations and cross-cohort convergence, that the PARylation *system* — especially the antiviral ISG-PARPs 9/12/14 and ZBP1 — is induced by SARS-CoV-2 and linked to interferon inflammation and viral load. PARP1 mRNA is a modest, composition-confounded signal, cell-death transcription is incoherent, and no activity/PAR-polymer measurement exists. This is association plus controlled perturbation for the pathway; causal PARP1 involvement is not established by these data.
2. **CVL218 ↔ PARP1 is a high-quality docking prediction, not a measured interaction.** A redock-validated, two-receptor, two-prep, multi-seed pipeline places CVL218 in the catalytic NAD+ pocket with the canonical pose at sub-ångström scaffold agreement with a co-crystallized chemotype; aspirin is clearly discriminated. Direct binding and catalytic inhibition remain unmeasured and are the precise experiments needed next.
3. **CVL218 (mefuparib) is an early-clinical-stage molecule**, represented by a single Phase Ib/II trial entry (NCT06078670, status UNKNOWN).

A weak link stays weak here: docking is reported as prediction, correlation and module induction as association/perturbation evidence, and no observation has been promoted beyond what the executed analyses support.

## 4. Reproducibility inventory

- Transcriptomics: `/app/analysis/step1_parse_meta.py`, `step2_idmap.py`, `step3_de_analysis.py`, `step4_gene_detail.py`, `step5b_infection_perturb.py`; raw data under `/app/analysis/geo/`; tables under `/app/analysis/out/` (per-contrast DE `de_*.csv`, `module_summary.csv`, `panel_gene_detail.csv`, `infection_perturb_modules.csv`, metadata).
- Structural: inputs and prepared receptors/ligands under `/app/analysis/struct/`; docking driver `drive2.sh`, 39 Vina runs in `dock_run2/`, pose analysis `analyze_poses.py`, scaffold/redock alignment `final_rmsd.py` (rotation-constrained proper-rotation Kabsch; supersedes exploratory `core_rmsd2.py`), results `out_docking_summary.csv`, `out_docking_raw.csv`, `out_scaffold_rmsd.csv`; clinical-trial extract `/app/analysis/out/clinicaltrials_CVL218.json`.
- Fixed random seed 42 for permutations; Vina seeds 11/33/55; software versions in `/app/analysis/struct/versions.txt` (Vina 1.2.7, Open Babel 3.2.1, Meeko 0.8.0).
