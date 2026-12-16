# SGLT2 (SLC5A2) in HFrEF, and dapagliflozin engagement of human SGLT2

**Scope.** Two links are assessed separately and independently of each other:

1. **Disease–target:** does the public evidence show that SLC5A2 (SGLT2) is *involved* in heart failure with reduced ejection fraction (HFrEF)?
2. **Target–drug:** does dapagliflozin directly engage human SGLT2, where does it bind, in which conformation, and how selective is it over SGLT1 (SLC5A1)?

Everything below was rebuilt from primary data (GTEx v8 expression, GEO transcriptomes, GWAS summary statistics, GTEx/eQTL-Catalogue eQTLs, gnomAD, ClinVar, PDB/EMDB structures, PubChem, DailyMed/FDA review documents, ClinicalTrials.gov). No curated target–disease or drug–target databases (Open Targets, ChEMBL, BindingDB, DrugBank, DGIdb, STRING, KEGG/Reactome, Wikipedia, PubMed abstracts) were used to obtain any conclusion; the GWAS Catalog was used only to locate summary-statistics files. Numbers quoted below were produced by the commands recorded in this trajectory; intermediate outputs are in `/app/analysis/out/`.

---

## 0. Verdict (short form)

| Link | Strength of support | Evidence level reached |
|---|---|---|
| **SLC5A2 → HFrEF (disease–target)** | **Weak / not supported.** The target is kidney-restricted, essentially absent from the failing heart, has no HFrEF association signal in four HFrEF/HF GWAS, has no usable cis-eQTL in kidney cortex, and loss of function in humans causes renal glucosuria with no cardiac phenotype. | Association (expression) + negative human genetic tests + negative perturbation-in-heart. **No causal human genetic evidence.** |
| **Dapagliflozin → SGLT2 (target–drug)** | **Strong.** A cryo-EM structure of human SGLT2 with dapagliflozin bound (PDB 8HEZ, 2.8 Å) is a direct measurement of engagement; the ligand identity is verified from the deposited coordinates; functional potency/selectivity is documented in the FDA pharmacology review; human target engagement (urinary glucose excretion) is documented in the label. | **Direct measurement** (structure) + reported functional measurement (in vitro EC50, FDA review) + human pharmacodynamics. Selectivity over SGLT1 is *measured* pharmacologically but is **not explained** by the structures. |

The two links point in different directions, and this is the central result of the analysis: **the drug is a well-documented, directly-engaging SGLT2 inhibitor, but SGLT2 itself is not genetically or transcriptionally implicated in HFrEF.** The clinical benefit of dapagliflozin in HFrEF is therefore evidence for a *drug effect*, not evidence that SGLT2 is a disease gene.


### Figures

* `/app/analysis/figures/fig1_gtex_expression.png` — GTEx v8 median TPM for SLC5A2 across all 54 tissues, and SLC5A2 vs SLC5A1 in the top tissues.
* `/app/analysis/figures/fig2_gwas_locus.png` — HFrEF cis-window association plot at SLC5A2 (GCST90475983) and the empirical null of the window minimum p-value for GCST90475983 (28 random 1 Mb windows) and GCST90654628 (all 2,699 1 Mb windows).
* `/app/analysis/figures/fig3_structure.png` — inter-residue distance PCA of the 12 human SGLT2 structures (state assignment) and the residue-level contact distances in 8HEZ.

---

## 1. Data and processing (what was used)

| Data | Source | How processed |
|---|---|---|
| Tissue expression | GTEx v8 `gene_median_tpm.gct.gz` (54 tissues) and `gene_tpm.gct.gz` (17,382 samples), sample annotation `SampleAttributesDS` | Streamed; per-tissue median/mean/max and detection fractions for SLC5A2, SLC5A1, NPPA, MYH7; tissue-specificity index τ |
| HFrEF heart transcriptomes | GEO **GSE116250** (RNA-seq, 64 LV biopsies: 14 non-failing, 37 DCM, 13 ICM; RPKM matrix) and **GSE26887** (Affymetrix HuGene-1.0-st, 24 LV biopsies: 19 HF, 5 control) | log2(RPKM+1), linear model `expression ~ group + age + sex`, Benjamini–Hochberg FDR over all tested genes; Welch t-test for the array cohort |
| GWAS summary statistics | GWAS Catalog files (located via the Catalog API, downloaded from EBI FTP): **GCST90475983** (HFrEF, PheCode 428.3, 31,220 EUR cases / 407,213 controls), **GCST90480182** (multi-ancestry HFrEF meta-analysis), **GCST90654628** (HFrEF, 19,495 EUR + 4,254 EAS cases, N=473,280), **GCST009541** (HERMES, all heart failure, 47,309 cases) | Cis-window extraction (TSS ± 500 kb) by tabix for the index files and by streaming for the others; genome-wide λ_GC, number of p<5×10⁻⁸ variants, and an empirical null of the minimum p-value per 1 Mb window |
| eQTL | GTEx v8 `Kidney_Cortex.v8.egenes.txt.gz` + `signif_variant_gene_pairs.txt.gz` (extracted from the GTEx tar archive by HTTP range requests); eQTL-Catalogue **QTD000261** (GTEx kidney cortex, n=73, tabix) | Cis-window query for ENSG00000140675; eGene q-value; nominal association distribution |
| Genetic constraint / clinical variants | gnomAD v4 API (GRCh38); ClinVar (NCBI E-utilities) | LoF observed/expected, LOEUF, pLI; 446 ClinVar records classified by germline classification and trait |
| Structures | RCSB: **8HEZ** (SGLT2 + dapagliflozin), 8HG7 (sotagliflozin), 8HDH (canagliflozin), 7VSI (empagliflozin), 8HB0 (TA1887), 8HIN (phlorizin), 9KKQ/9KMN (5-fluoro-glucose), 7YNJ (methyl-glucoside), 7YNK/9KKW/9KL0 (apo), 7YNI/7WMV/7SL8/7SLA (SGLT1), 4PYP (GLUT1 control) | Contacts (≤4 Å), superposition, distance-matrix PCA, solvent accessibility, projection along the membrane normal, pose transfer between structures |
| Drug identity | PubChem CID **9887712** (2D/3D SDF, InChIKey); wwPDB CCD `LE6` | InChIKey recomputed from the *deposited 3D coordinates* with RDKit and compared with PubChem |
| Functional potency / selectivity | FDA pharmacology review of NDA 202293 (Farxiga), 200 pp. | Text extraction of the reviewer's and sponsor's statements (values quoted verbatim from the document) |
| Human pharmacodynamics | DailyMed FARXIGA label (AstraZeneca, SPL setid 72ad22ae…) | Sections 12.1/12.2 text extraction |
| Drug clinical effect | ClinicalTrials.gov **NCT03036124** (DAPA-HF) posted results | Outcome counts, denominators, and posted HR/CI/p recomputed into crude rates and rate ratios |

Processing code is in `/app/analysis/code/` (e.g. `gtex_expr.py`, `gtex_persample.py`, `hf_expr.py`, `gse26887.py`, `gwas_locus.py`, `gwas_window2.py`, `gwas_window3.py`, `state_analysis.py`, `pca_state.py`, `sasa_state.py`, `pose_transfer2.py`, `dock_prep.py`, `dock_final.py`).

---

## 2. Link 1 — Disease–target: is SLC5A2 involved in HFrEF?

### 2.1 Tissue specificity: the target is in the kidney, not the heart

GTEx v8 median TPM across 54 tissues (own computation):

| Tissue | SLC5A2 (SGLT2) | SLC5A1 (SGLT1) |
|---|---|---|
| Kidney – Cortex | **36.005** | 0.209 |
| Kidney – Medulla | 25.330 | 0.450 |
| Testis | 16.033 | 6.143 |
| Brain – Cerebellar Hemisphere | 1.074 | 0.062 |
| Heart – Left Ventricle | **0.023** | **45.423** |
| Heart – Atrial Appendage | 0.040 | 24.010 |
| Artery – Aorta | 0.322 | 0.035 |
| Whole blood | 0.142 | 0.016 |
| Liver | 0.094 | 1.043 |

Only 4 of 54 tissues have a median SLC5A2 TPM ≥ 1; the tissue-specificity index τ = 0.907 (log2(TPM+1) scale). Per-sample GTEx v8 data confirm the same picture and add the detection limit:

* Kidney cortex (n=85): median 36.01 TPM, mean 54.99, max 221.9; 100 % of samples > 0 TPM, 96.5 % > 1 TPM.
* Heart left ventricle (n=432): median 0.023 TPM, mean 0.034, **max 0.302**; 67.8 % have a non-zero value, 6.7 % > 0.1 TPM, **0 % > 1 TPM**.
* Heart atrial appendage (n=429): median 0.040 TPM, max 0.394; 0 % > 1 TPM.
* The kidney-cortex / heart-LV median ratio is **≈1,570-fold**.

A separate, independent line of evidence comes from the GTEx eQTL pipeline: SLC5A2 has **no entry at all in `Heart_Left_Ventricle.v8.egenes.txt.gz`**, i.e. it did not even pass the expression filter used for eQTL testing in the heart, while it is present in `Kidney_Cortex.v8.egenes.txt.gz`.

**Interpretation.** The target is a renal proximal-tubule transporter. The heart's SGLT-family transporter is SGLT1 (median 45 TPM in LV), not SGLT2. Any HFrEF mechanism that requires SGLT2 in cardiomyocytes, endothelium or fibroblasts is unsupported by the largest human tissue resource.

### 2.2 The target is not expressed — and not regulated — in the failing heart

**Cohort 1 — GSE116250** (RNA-seq, 64 LV biopsies; 37 DCM + 13 ICM = HFrEF vs 14 non-failing; linear model adjusted for age and sex; FDR across 34,614 expressed genes):

| Gene | mean log2(RPKM+1) NF / DCM / ICM | HFrEF vs NF log2FC | p | FDR |
|---|---|---|---|---|
| **SLC5A2** | 0.01 / 0.11 / 0.11 | +0.090 | 0.034 | 0.0996 |
| SLC5A1 | 6.77 / 6.09 / 6.22 | −0.634 | 0.034 | 0.101 |
| NPPA (positive control) | 6.52 / 10.55 / 10.09 | +3.819 | 1.5×10⁻⁶ | 2.7×10⁻⁵ |
| ANKRD1 | 11.77 / 12.68 / 12.71 | +0.905 | 1.3×10⁻⁵ | 1.7×10⁻⁴ |
| COL1A1 | 5.91 / 6.73 / 7.17 | +0.909 | 0.0048 | 0.021 |
| TNNT2 | 17.10 / 14.44 / 14.25 | −2.644 | 4.5×10⁻⁴ | 0.0031 |

9,643 of 34,614 genes reach FDR < 0.05, so the cohort is well powered and the HF phenotype is captured (NPPA up ≈ 14-fold). SLC5A2 is at the noise floor: **raw RPKM maximum 0.581, mean 0.070, and 0 of 64 samples exceed 1 RPKM**. The nominal p = 0.034 reflects a detection-frequency difference (4/14 NF vs 23/37 DCM samples have any reads), not a meaningful change in abundance (log2FC +0.09 on a background of ~0.1 RPKM); it does not survive FDR control (0.0996).

**Cohort 2 — GSE26887** (Affymetrix HuGene-1.0-st, 19 HF vs 5 control LV biopsies; 32,321 probes; Welch t-test + BH FDR):

* SLC5A2 probe 7995222: mean signal 5.43 (HF) vs 5.55 (control), difference −0.11, p = 0.269, FDR = 0.543 — i.e. at array background (cardiac genes such as MYH7 sit at 12.7).
* NPPA probe 7912515: +3.29, p = 4.5×10⁻¹³, FDR = 1.5×10⁻⁸ (cohort validity).

**Interpretation.** In two independent human LV cohorts, SLC5A2 is not expressed in the HFrEF heart and is not differentially expressed. There is no cardiac "target presence" to explain a cardiac drug effect.

### 2.3 Human genetic support: none found (and the tools to test it are missing)

**GWAS (own analysis of the summary statistics).** The SLC5A2 cis-window (TSS ± 500 kb, chr16:30,983,002–31,983,002, GRCh38) was extracted from four heart-failure datasets:

| Study (trait) | Cases / controls | Variants in window | min p in window | variants p<10⁻⁵ | variants p<5×10⁻⁸ | Context |
|---|---|---|---|---|---|---|
| GCST90475983 (HFrEF, PheCode 428.3) | 31,220 / 407,213 | 4,694 | 1.6×10⁻⁴ (rs62057089, chr16:31,103,583, OR 0.880 [0.818,0.945], EAF 0.024) | 0 | 0 | 340 variants p<0.05 vs 235 expected |
| GCST90480182 (HFrEF, multi-ancestry meta) | 43,187 / 579,600 | 7,112 | 1.4×10⁻³ (rs564718541, EAF 0.001) | 0 | 0 | 367 p<0.05 vs 356 expected |
| GCST90654628 (HFrEF) | 19,495 EUR + 4,254 EAS / 456,520 | 879 | 5.7×10⁻³ (rs150981497) | 0 | 0 | genome-wide: 800 variants p<5×10⁻⁸, λ_GC 1.147 |
| GCST009541 HERMES (all HF) | 47,309 / 930,014 | 1,798 | 1.2×10⁻³ (rs11574640, chr16:31,363,913) | 0 | 0 | genome-wide: 293 variants p<5×10⁻⁸, λ_GC 1.113 |

In every dataset the window contains **no variant with p < 10⁻⁵**, i.e. nothing approaching the window-level Bonferroni threshold (e.g. 0.05/879 = 5.7×10⁻⁵ in GCST90654628) or the genome-wide threshold. The gene body itself (chr16:31,483,002–31,490,860) has 4 variants in GCST90654628 (min p = 0.29), 8 in HERMES (min p = 0.068) and a minimum p of 0.023 in GCST90475983.

**Empirical calibration (control for the window test).** Because the minimum p in a window depends on variant density, I compared the SLC5A2 window against random 1 Mb windows drawn from the same files:

* GCST90654628: 2,699 windows genome-wide; 76.5 % have a min p ≤ the SLC5A2 window's 5.7×10⁻³ (the SLC5A2 window is *less* extreme than the median window).
* GCST90475983: 28 random windows, median min p = 7.1×10⁻⁵; 67.9 % have a min p ≤ the SLC5A2 window's 1.6×10⁻⁴.

**Positive control for the window method.** The identical procedure applied to the top locus of the same GWAS (chr6:36.68 Mb, GCST90654628) returns min p = 1.24×10⁻³⁰ (rs4151702) with 40 genome-wide-significant variants in the window — i.e. the method detects a real HFrEF locus when one is present.

**The comparator locus SLC5A1** (the heart-expressed SGLT) is also null: min p = 5.5×10⁻³ (GCST90654628, 1,532 variants) and 7.8×10⁻³ (HERMES, 4,043 variants).

**eQTL — the missing instrument.** Human genetic support for a target usually comes from cis-eQTL colocalisation or MR. Here that route is closed:

* GTEx v8 kidney cortex eGene table: SLC5A2 has **q = 0.501 (not an eGene)**; the best variant is a rare indel (rs201060689, 2 minor-allele samples, nominal p = 1.5×10⁻³, log2 aFC 2.08), and `Kidney_Cortex.v8.signif_variant_gene_pairs.txt.gz` contains **no** SLC5A2 row.
* eQTL Catalogue QTD000261 (GTEx kidney cortex, n=73): 1,808 nominal associations for SLC5A2 in ±500 kb, minimum p = 2.5×10⁻⁴, 0 variants with p < 10⁻⁵, 186 with p < 0.05 (90 expected) — i.e. no credible cis-eQTL.

Because there is no cis-eQTL instrument, **colocalisation and Mendelian randomisation cannot be performed**; this is a missing observation, not a negative result, and I do not claim "no colocalisation".

**How to read the negative GWAS result.** It is a statement about *common genetic variation at this locus*: no common variant within 500 kb of SLC5A2 is associated with HFrEF in datasets of 31,220–47,309 cases. Because the same locus also has no cis-eQTL, common variants here appear not to modulate SGLT2 at all, so the GWAS is an *uninformative* test of the target's involvement as much as a negative one. What it does rule out is the hypothesis that SLC5A2 is a common-variant HFrEF susceptibility gene.

**Constraint (gnomAD v4, GRCh38).** SLC5A2 observed/expected loss-of-function = 67/69.0 (oe 0.971, LOEUF 1.19, pLI 1.4×10⁻²²): the gene is **completely tolerant of loss of function**. For comparison: SLC5A1 42/73.5 (LOEUF 0.739), TNNT2 34/62.4 (LOEUF 0.725), NPPA 10/12.2 (LOEUF 1.385).

**ClinVar.** 446 records map to SLC5A2: 20 pathogenic + 40 likely pathogenic + 6 P/LP, 314 VUS, 29 conflicting, 29 benign/likely benign. The traits attached to these records are **familial renal glucosuria (278)**, inborn genetic diseases (114), "SLC5A2-related disorder" (37), and "not provided" (75). **No cardiac trait appears in the trait list of any SLC5A2 record.** The human loss-of-function phenotype is renal glucosuria — a benign condition — with no heart-failure signal.

### 2.4 Mechanistic plausibility across organs

* **Kidney (supported by data above):** SGLT2 is expressed at 36 TPM in the cortex and is the dominant filtered-glucose reabsorption pathway. The drug label and the FDA review describe the canonical cascade: SGLT2 inhibition → reduced glucose *and* sodium reabsorption → increased distal sodium delivery → restored tubuloglomerular feedback → lower intraglomerular pressure, natriuresis/osmotic diuresis, reduced preload and afterload, and reduced sympathetic drive. The FDA review also documents the **genetic perturbation control**: SGLT2-knockout mice are glucosuric, and dapagliflozin at 0.05× and 0.5× the maximum recommended human dose did **not** further increase glucosuria in the knockouts (i.e. the low-dose drug effect requires the target), whereas at ≥1 mg/kg (≈5× MRHD) an SGLT2-independent glucosuric effect appeared, attributed to SGLT1. This is the cleanest "perturbation with control" evidence in the whole chain, and it is a renal phenotype.
* **Heart (not supported):** SLC5A2 is 0.023 TPM in LV and absent from the GTEx heart eQTL-tested gene set; in two HFrEF cohorts it is at background and unchanged. Any direct cardiac action of an SGLT2-selective drug would have to be SGLT2-independent (or mediated by a circulating metabolite).
* **Vasculature / liver / muscle / blood (not supported):** artery 0.32, liver 0.09, skeletal muscle 0.03, whole blood 0.14 TPM — all far below kidney, and no HF-relevant signal was testable there.
* **Testis (unexpected):** 16.0 TPM median (n=361). This is a real expression signal in GTEx and is worth flagging, but it has no known HFrEF relevance.

### 2.5 Separating "drug effect" from "target involvement"

The posted results of DAPA-HF (NCT03036124; 4,744 randomised, LVEF ≤ 40 %, NYHA II–IV, eGFR ≥ 30; follow-up up to 27.8 months) establish the **drug's** clinical effect in HFrEF:

| Outcome | Dapagliflozin 10 mg | Placebo | Posted HR (95 % CI), p |
|---|---|---|---|
| Primary: worsening HF or CV death | 386 / 2,373 (16.3 %) | 502 / 2,371 (21.2 %) | 0.74 (0.65–0.85), p<0.0001 |
| CV death or HF hospitalisation | 382 / 2,373 | 495 / 2,371 | CI 0.65–0.85, p<0.0001 |
| Recurrent HF hospitalisations + CV death (events) | 567 | 742 | CI 0.65–0.88, p=0.0002 |
| All-cause mortality | 276 / 2,373 (11.6 %) | 329 / 2,371 (13.9 %) | CI 0.71–0.97, p=0.0217 |
| Renal composite (≥50 % eGFR decline, ESRD, renal death) | 28 | 39 | CI 0.44–1.16, p=0.168 |

My own computation from the posted counts: crude primary-event rates 16.27 % vs 21.17 %, crude risk ratio 0.769, crude NNT ≈ 20 over the trial follow-up. These are *trial* results: they demonstrate that the drug changes outcomes in HFrEF. They do **not** demonstrate that SLC5A2 is involved in HFrEF — the effect is achieved in a disease whose myocardium shows no detectable SLC5A2 transcript in any public dataset I analysed, which argues for a renal/systemic mechanism (or an off-target one) rather than cardiac target engagement. (The trial itself did not measure cardiac SGLT2.)

### 2.6 Conclusion for link 1

**SLC5A2 is not supported as an HFrEF disease target by the public evidence.** The tissue data are unambiguous (kidney-restricted, absent from heart), the heart transcriptomes are negative, four HF/HFrEF GWAS show no signal in the locus, the gene has no cis-eQTL to instrument, and human loss-of-function is benign and renal. The remaining support is *mechanistic plausibility* (renal haemodynamic/natriuretic cascade) plus the drug's clinical effect — a chain that does not require the target to be dysregulated in the disease. What is missing: (i) a genetic instrument for SLC5A2 in the kidney (no cis-eQTL in GTEx kidney cortex, n=73–85); (ii) any human dataset demonstrating that cardiac SGLT2 exists at a level that could matter; (iii) a perturbation experiment in human cardiac tissue.

---

## 3. Link 2 — Target–drug: does dapagliflozin directly engage human SGLT2?

### 3.1 Direct structural evidence (PDB 8HEZ)

**The structure.** 8HEZ is a cryo-EM structure (2.8 Å, 197,695 particles) of human SGLT2 (chain A, residues 21–672, 582 modelled) in complex with MAP17/PDZK1IP1 (chain B, residues 28–56), an N-linked NAG, a Na⁺ ion, 4 waters, and the ligand **LE6**.

**Ligand identity — verified, not assumed.** I rebuilt the ligand from the deposited heavy-atom coordinates, assigned bond orders from the wwPDB chemical component dictionary, assigned stereochemistry **from the deposited 3D coordinates**, and computed the InChIKey: `JVHXJTBJCFBINQ-ADAARDCZSA-N`. This is identical to PubChem CID 9887712 (dapagliflozin, C21H25ClO6, MW 408.9, XLogP 2.3). The CCD synonym field also reads "Dapagliflozin". The deposited ligand is therefore dapagliflozin, not an analogue.

**Binding pocket (residue-level contacts, ≤4.0 Å, own computation).** 20 protein residues contact the ligand:

| Residue | min distance (Å) | atom pair | atom pairs ≤4 Å |
|---|---|---|---|
| Gln457 | 2.64 | OE1–O6 (sugar) | 15 |
| Ser287 | 2.68 | OG–O4 (sugar) | 4 |
| Asn75 | 2.80 | ND2–O5 (sugar) | 4 |
| His80 | 2.87 | NE2–O5 (sugar) | 18 |
| Glu99 | 3.05 | OE2–O5 (sugar) | 6 |
| Lys321 | 3.14 | NZ–O5 (sugar) | 3 |
| Trp291 | 3.24 | NE1–O4 (sugar) | 6 |
| Gly79 | 3.29 | O–Cl1 (aglycone Cl) | 3 |
| Phe98 | 3.31 | O–O3 (sugar) | 9 |
| Val286 | 3.43 | CG1–O6 | 2 |
| Asp454 | 3.43 | OD1–C14 | 1 |
| Thr87 | 3.45 | OG1–O1 | 2 |
| Val157 | 3.50 | CG2–Cl1 (aglycone Cl) | 1 |
| Ala102 | 3.51 | CB–O3 | 1 |
| Phe453 | 3.52 | CB–C12 | 8 |
| Gly83 | 3.59 | C–C13 | 5 |
| Tyr526 | 3.66 | OH–C15 | 2 |
| Leu84 | 3.67 | CG–C9 | 6 |
| Tyr290 | 3.82 | CD2–C17 | 2 |
| Val95 | 3.90 | CG1–C15 | 2 |

The glucose ring is held by the canonical sugar-site polar network (Asn75, His80, Glu99, Lys321, Gln457, Ser287, Trp291, Phe98) and the aglycone (4-ethoxyphenyl with the *ortho*-Cl) sits in a hydrophobic pocket lined by Phe453, Phe98, Val95, Val157, Leu84, Tyr290, Tyr526 and Gly79 (the backbone O contacts the Cl). One water (HOH902) bridges the ligand O6 to Ser460 (2.49 Å / 2.65 Å). The Na⁺ site (Ala73 O 2.14 Å, Ile76 O 2.21 Å, Ser392 OG 2.46 Å, Ser393 OG 2.40 Å, Ala389 O 2.41 Å) is **9.95 Å from the ligand**, so the inhibitor binds the sugar site, not the ion site.

**Quality of the ligand model.** The ligand is at least as well ordered as the protein (mean B-factor 60.4 vs 81.4 for the protein; occupancy 1.0), and it is 99.2 % buried (SASA 616.7 Å² free → 4.8 Å² in the complex).

**A conserved gliflozin mode.** The five inhibitor complexes are essentially identical: Cα-RMSD of the rigid core 0.15–0.47 Å and ligand centroid displacement 0.24–0.82 Å across 8HEZ (dapagliflozin), 8HG7 (sotagliflozin), 8HDH (canagliflozin), 7VSI (empagliflozin) and 8HB0 (TA1887); 18 contact residues are shared by all four gliflozins. This is a single, reproducible binding mode.

### 3.2 Conformational state of the drug-bound complex (determined here, not taken from a title)

The PDB entry does not annotate a state for 8HEZ, so I derived it:

1. **Distance-matrix PCA over all 12 human SGLT2 structures** (487 residues common to all). PC1 explains 76.3 % of the variance and separates three groups: all five gliflozin/TA1887 complexes (PC1 −321 to −371), the substrate-occluded structures (7YNJ +37, 9KKQ +82), and the inward-facing structures (7YNK +234, 9KMN +323, 9KKW +328, 9KL0 +358, 8HIN phlorizin +341). The gliflozin state is therefore a distinct conformation, not a variant of the occluded state.
2. **Which side opens.** Taking the 500 residue pairs whose Cα distance increases most in 8HEZ relative to the occluded 9KKQ: **408/500 (81.6 %) involve an extracellular-loop residue** versus a background of 49.9 % (Fisher OR 4.48, p = 2.9×10⁻⁴⁹), and only 7/500 (1.4 %) involve a cytoplasmic-loop residue (background 17.6 %, OR 0.07, p = 3.7×10⁻³²). The mirror-image test — pairs that open in the inward-facing 9KKW relative to 8HEZ — gives 0/500 extracellular and 363/500 cytoplasmic. The gliflozin-bound state is **outward-facing**: the extracellular gate opens and the cytoplasmic gate closes.
3. **Where the ligand sits.** Projecting the ligand onto the membrane normal (oriented with UniProt topology; + = extracellular): the dapagliflozin atoms span **+1.3 to +10.3 Å (mean +4.9)** above the TM centre, whereas the substrate in the occluded 9KKQ spans −2.6 to +3.4 Å (mean +0.1). The sugar ring occupies the substrate site and the aglycone extends into the extracellular vestibule.
4. **Contrast:** phlorizin (8HIN) is bound in a completely different state and location — an inward-facing conformation with the ligand at −17.1 to −1.8 Å (cytoplasmic half), only 78 % buried, and its contact residues are the Na⁺-site region (70–77, 393) rather than the sugar site.

**Conclusion:** dapagliflozin binds the outward-facing/occluded-from-the-cytoplasm state of human SGLT2, with the glucose ring in the substrate site and the aglycone in the extracellular hydrophobic vestibule, and it is 99 % buried.

### 3.3 Selectivity over SGLT1 (SLC5A1)

**Sequence and pocket comparison (own analysis).** Human SGLT1 and SGLT2 are 59.2 % identical over 661 aligned positions. Of the 20 dapagliflozin-contact residues, **16 are identical** in SGLT1; the four differences are:

| SGLT2 | SGLT1 | Chemistry |
|---|---|---|
| Val95 | Ile98 | both hydrophobic (larger in SGLT1) |
| Val157 | Ala160 | both hydrophobic (smaller in SGLT1) |
| Val286 | Leu286 | both hydrophobic (larger in SGLT1) |
| Ser287 | Thr287 | both polar (β-branched in SGLT1) |

**Pose transfer (own analysis).** I superposed the 18 shared pocket residues (RMSD 0.73–1.42 Å) and transplanted the crystallographic dapagliflozin pose into each SGLT1 structure:

| Structure | state | severe clashes (<2.5 Å) | contacts (<4 Å) |
|---|---|---|---|
| SGLT2 8HEZ (native) | outward, drug-bound | **0** | 100 |
| SGLT1 7WMV (LX2761-bound) | inhibitor-bound | **2** (Asn78, His83, **Ile98**, Leu87, **Thr287**) | 84 |
| SGLT1 7YNI (4FDG, occluded) | occluded | 41 | 243 |
| SGLT1 7SL8 / 7SLA (apo) | apo | 38 / 34 | 226 / 164 |

So the dapagliflozin pose **fits the SGLT1 pocket in the inhibitor-bound conformation almost as well as it fits SGLT2**, with residual clashes involving exactly two of the four differing residues (Ile98, Thr287). The first-shell pocket is therefore *not* sufficient to explain a ~1,000-fold selectivity; the structures are consistent with the drug binding both transporters when both are in the outward state, with a modest steric penalty in SGLT1.

**Docking (prediction, with controls).** AutoDock Vina 1.2.5 (run under x86 emulation on this aarch64 host; exhaustiveness 2; 22 Å box centred on the crystallographic ligand in SGLT2, on the position obtained by superposing the 18 shared pocket residues for SGLT1, and on the bound glucoside for GLUT1) was used only as a *prediction*, never as evidence of binding.

*Protocol validation (re-docking).* Dapagliflozin re-docked into the ligand-free SGLT2 receptor reproduces the crystallographic pose with a **symmetry-corrected heavy-atom RMSD of 0.49 Å** (centroid shift 0.00 Å): the box and scoring function place the drug where the cryo-EM map does.

*Scores (Vina affinity, kcal/mol, best mode).* The SGLT1 receptor is 7WMV (inhibitor-bound), because the substrate-occluded SGLT1 structure 7YNI is sterically incompatible with the drug pose (41 clashes <2.5 Å, §3.3) and gives meaningless scores (−4.1 kcal/mol for dapagliflozin in 7YNI).

| Ligand | SGLT2 (8HEZ) | SGLT1 (7WMV) | GLUT1 (4PYP) |
|---|---|---|---|
| dapagliflozin | **−11.73** | −10.13 | −9.06 |
| sotagliflozin | −11.68 | −9.86 | — |
| canagliflozin | −11.60 | — | — |
| empagliflozin | −11.12 | — | — |
| phlorizin | −10.96 | — | — |
| 5-fluoro-glucose (substrate, control) | −6.56 | −6.56 | — |
| celecoxib (drug-like decoy, control) | −10.53 | — | — |

*Reading the table.* (i) Dapagliflozin is predicted to prefer SGLT2 over SGLT1 by 1.6 kcal/mol — the right sign but far short of the ~4.2 kcal/mol that a 1,242–1,600-fold selectivity implies. (ii) The substrate control scores identically in both transporters (−6.56/−6.56), as it should if the two sugar sites are equivalent. (iii) The decoy control is the important caveat: celecoxib, chosen as a property-matched drug-like decoy with no known SGLT2 activity, scores −10.53 in the SGLT2 pocket — better than the predicted dapagliflozin pose in SGLT1 and comparable to phlorizin. Vina scores therefore discriminate *pose quality within a pocket*, not target engagement, and I do not use them as evidence of binding. (iv) Sotagliflozin — whose label states "Sotagliflozin is an inhibitor of SGLT2 and SGLT1" (DailyMed, INPEFA) — is also predicted by the docking to prefer SGLT2 (−11.68 vs −9.86), so the method does not reproduce the dual-inhibitor profile either.

**Reported functional selectivity (FDA pharmacology review of NDA 202293 — primary regulatory document, quoted from the document).**

* Human: "dapagliflozin was a potent and selective inhibitor of human (h) SGLT2 relative to the closely related hSGLT1 with a selectivity of **1242–1600-fold**."
* Mouse: EC50 mSGLT1 299 nM vs mSGLT2 2.3 nM (130-fold). Dog: dSGLT1 698 nM vs dSGLT2 1.6 nM (436-fold). Rat: 207-fold.
* Parent EC50 1.2 nM vs the 3-O-glucuronide metabolite 2.9 µM (2,400-fold); the glucuronide did not inhibit hSGLT1.
* Counter-screens: no inhibition of human/mouse adipocyte GLUT1 or GLUT4 at 20 µM (Cmax ≈ 0.27–1 µM); hOAT3 IC50 33 µM; no hOAT1/hOCT2 inhibition; hERG 3.7 % / 15 % at 10 / 30 µM; CYP450 IC50 > 40 µM.
* In vivo target specificity: in SGLT2-knockout mice, dapagliflozin at 0.05× and 0.5× MRHD did not enhance glucosuria (the effect requires the target); at ≥1 mg/kg (≈5× MRHD) an SGLT2-independent glucosuric effect appeared (attributed to renal SGLT1, whose mouse EC50 is 299 nM).

**Interpretation of the selectivity evidence.** The *measurement* of selectivity is strong and comes from the sponsor's own radiotracer-uptake assays as reviewed by the FDA (CHO cells expressing each ortholog, [¹⁴C]-AMG uptake, phlorizin as comparator). The *structural explanation* is weak: the pockets differ at only four of 20 contact residues and the pose transfers with only two severe clashes. The selectivity therefore most likely arises from a combination of the Ile98/Thr287 (and Leu286/Ala160) substitutions and differences in the energetic cost of opening the two transporters — a hypothesis that the available structures cannot test.

### 3.4 Human target engagement

The FARXIGA label (DailyMed) reports the pharmacodynamic signature of SGLT2 inhibition in humans: "Dapagliflozin doses of 5 or 10 mg per day in patients with type 2 diabetes mellitus for 12 weeks resulted in excretion of approximately **70 grams of glucose in the urine per day** at Week 12. A near maximum glucose excretion was observed at the dapagliflozin daily dosage of 20 mg… After discontinuation… the elevation in urinary glucose excretion approaches baseline by about 3 days for the 10 mg dosage." This is a direct, dose-dependent, reversible human readout of renal SGLT2 inhibition, and it is the same mechanism described in the label's mechanism-of-action section (reduced glucose and sodium reabsorption, increased distal sodium delivery, tubuloglomerular feedback, lower intraglomerular pressure, lower preload/afterload).

### 3.5 Conclusion for link 2

**Dapagliflozin directly engages human SGLT2, and this is established at the level of direct measurement.** The 2.8 Å cryo-EM structure of the human transporter with the drug bound (identity verified by InChIKey from the deposited coordinates), a conserved gliflozin binding mode across five independent structures, a defined outward-facing state, a residue-level contact map, FDA-reviewed functional potency (1.2 nM) and selectivity (1,242–1,600-fold over hSGLT1), and a human pharmacodynamic readout all converge. What the structures do **not** explain is the magnitude of the SGLT2/SGLT1 selectivity; and no independent re-measurement of the functional potency exists in the public raw data I could access (the in vitro values are those reported in the regulatory review).

---

## 4. Evidence grading

| Claim | Evidence class | Strength |
|---|---|---|
| SLC5A2 is kidney-restricted (36 TPM cortex vs 0.023 TPM heart LV) | Direct measurement (GTEx v8, 54 tissues, 17,382 samples) | **Strong** |
| SLC5A2 is not expressed/regulated in the HFrEF heart | Direct measurement (2 GEO cohorts, own DE analysis with FDR) | **Strong (negative)** |
| SLC5A2 locus is not associated with HFrEF | Association (4 GWAS, own cis-window analysis with empirical null) | **Strong (negative)** |
| SLC5A2 has no usable cis-eQTL in kidney cortex | Direct measurement (GTEx eGene q=0.50; eQTL Catalogue min p 2.5×10⁻⁴) | **Strong (negative)** |
| SLC5A2 loss of function is tolerated in humans | Direct measurement (gnomAD oe 0.97, LOEUF 1.19) + ClinVar (renal glucosuria, 278 records) | **Strong** |
| Renal mechanism (TGF/natriuresis) | Mechanistic plausibility + label/review text + KO-mouse perturbation | **Moderate** |
| Dapagliflozin binds human SGLT2 | **Direct measurement** (cryo-EM 8HEZ; ligand identity verified) | **Strong** |
| Binding pocket/residue contacts and state | Direct measurement (own contact, superposition, PCA and topology analyses) | **Strong** |
| 1,242–1,600-fold selectivity over hSGLT1 | Reported functional measurement (FDA pharmacology review; not re-derived) | **Moderate–strong, single source** |
| Structural basis of selectivity | Prediction (pose transfer, docking) — **not** a measurement | **Weak/inconclusive** |
| Dapagliflozin reduces HFrEF events | Reported randomised-trial results (ClinicalTrials.gov posted results) | **Strong for the drug effect, not for target involvement** |

---

## 5. What remains uncertain / what is missing

1. **No genetic instrument for SLC5A2.** GTEx kidney cortex (n=73–85) shows no eGene; without a cis-eQTL, colocalisation and MR are impossible. A larger kidney eQTL resource (or a SGLT2 protein/activity QTL) is the missing observation.
2. **No human cardiac SGLT2 at a functional level.** Bulk GTEx and two HFrEF cohorts agree that the transcript is ~0.02–0.6 TPM; single-cell data were not analysed here, and protein-level data (e.g. a cardiac proteome) were not available to me.
3. **Selectivity is measured but unexplained.** The structures show a nearly identical first-shell pocket; the residue differences (Ile98/Thr287/Leu286/Ala160) and the state-dependence of pocket opening are hypotheses. A direct SGLT1-dapagliflozin structure, or a functional assay on the four point substitutions, would settle it.
4. **Docking is low-powered here.** The Vina binary runs under x86 emulation on this host; runs used exhaustiveness 2, so scores are indicative only. Docking cannot distinguish binding from non-binding, and I have not used it as evidence of binding.
5. **The drug's clinical effect is not a target-involvement measurement.** DAPA-HF shows the drug works; it does not show that SGLT2 is dysregulated in HFrEF, and the trial's own renal composite endpoint was not significant (28 vs 39 events, p=0.168).
6. **Off-target contribution is not excluded.** The FDA review documents SGLT2-independent glucosuria at high dose (SGLT1) and weak hOAT3 inhibition; whether any non-SGLT2 action contributes to the HFrEF benefit is untestable with the public data I used.

---

## 6. Reproducibility

All scripts are in `/app/analysis/code/`; intermediates in `/app/analysis/out/` and `/app/analysis/data/`. Key commands: `gtex_expr.py`, `gtex_persample.py` (GTEx), `hf_expr.py`, `gse26887.py` (GEO), `gwas_locus.py`, `gwas_window2.py`, `gwas_window3.py`, `gwas_random_windows.py` (GWAS), `state_analysis.py`, `pca_state.py`, `sasa_state.py`, `pose_transfer2.py` (structures), `dock_prep.py`, `dock_final.py` (docking), `struct_tools.py` (helpers). The container has no system DNS; `net.py` provides a resolver and `proxy.py` a local CONNECT proxy so that pip and tabix/htslib can reach the network.

---

## 7. Controls used (consolidated)

| Control | Purpose | Result |
|---|---|---|
| **NPPA, ANKRD1, COL1A1, TNNT2** in both heart cohorts | verify that the cohorts capture the HF phenotype and that the DE pipeline is powered | NPPA +3.8 log2FC (FDR 2.7×10⁻⁵) and +3.29 (FDR 1.5×10⁻⁸); 9,643/34,614 genes FDR<0.05 |
| **SLC5A1 (SGLT1) as an expression comparator** | distinguish "not expressed" from "not detected" | 45 TPM in heart LV vs 0.02 TPM for SLC5A2 |
| **Top locus of the same GWAS (chr6:36.68 Mb)** | verify the cis-window procedure detects a real signal | min p 1.24×10⁻³⁰, 40 genome-wide-significant variants |
| **Random 1 Mb windows (2,699 and 28)** | empirical null for the window minimum p | SLC5A2 window is at the 68th–77th percentile of windows (i.e. not extreme) |
| **SLC5A1 locus in the same GWAS** | comparator for a second SGLT-family gene | also null (min p 5.5×10⁻³ / 7.8×10⁻³) |
| **TNNT2, SLC5A1, NPPA in gnomAD** | calibrate the constraint metric | TNNT2 and SLC5A1 constrained (LOEUF 0.73/0.74), SLC5A2 not (1.19) |
| **Substrate-bound (9KKQ, 7YNJ) and apo (9KKW, 9KL0, 7YNK) SGLT2 structures** | anchors for the state assignment | PCA separates gliflozin / occluded / inward states |
| **Extracellular vs cytoplasmic topology** | orient the state | opening pairs are 81.6 % extracellular (OR 4.5, p = 3×10⁻⁴⁹) |
| **Phlorizin-bound SGLT2 (8HIN)** | test whether all inhibitors share one state | no — phlorizin binds an inward-facing state in the cytoplasmic half |
| **SGLT1 structures in three states (7WMV, 7YNI, 7SL8/7SLA)** | separate sequence effects from state effects in the pose-transfer analysis | pose fits 7WMV (2 clashes) but not 7YNI/7SL8/7SLA (34–41 clashes) |
| **Re-docking of dapagliflozin into the ligand-free SGLT2 receptor** | validate the docking box and scoring | RMSD 0.49 Å to the crystallographic pose |
| **5-fluoro-glucose as a substrate control in docking** | test whether the two pockets are equivalent for the sugar | identical score (−6.56/−6.56) in SGLT2 and SGLT1 |
| **Celecoxib as a drug-like decoy in docking** | test whether Vina scores can distinguish binders from non-binders | −10.53 in SGLT2, i.e. as good as phlorizin — the docking is not a binding assay |
| **GLUT1 (4PYP) as a non-target receptor** | negative control for the docking | dapagliflozin −9.06 (vs −11.73 in SGLT2) |
| **Phlorizin as a comparator drug in the FDA-reviewed assays** | positive control for the uptake assays | mouse SGLT1/SGLT2 364/60 nM (6-fold), as expected for a non-selective inhibitor |
| **SGLT2-knockout mice** | genetic control for the drug's renal effect | no extra glucosuria at 0.05×/0.5× MRHD in KO mice; off-target (SGLT1) effect only at ≈5× MRHD |
| **Dapagliflozin 3-O-glucuronide** | metabolite control | 2.9 µM vs parent 1.2 nM; no hSGLT1 inhibition |
