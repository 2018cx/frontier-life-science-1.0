# Assessment: GLS in Alzheimer's disease, and crizotinib engagement of GLS

**Scope.** Two independent links were rebuilt from public raw data and my own analysis:

1. **Disease → target.** Is *GLS* (glutaminase 1, kidney-type) up-regulated with pathological stage in AD brain, and is that up-regulation linked to glutamate excitotoxicity and astrocyte reactivity?
2. **Target → drug.** Does crizotinib directly engage the human GLS catalytic domain, or is the evidence limited to indirect modulation / signature reversal?

**Bottom line (details, numbers and caveats below).**

* **Link 1 is not supported by the public data I could analyse.** Across four independent post-mortem cohorts spanning Braak 0–VI (n = 213, 77, 60, 18 samples) *GLS* mRNA does **not** increase with neuropathological stage; where a significant trend exists it is **negative** (GSE106241, Spearman ρ = −0.29, p = 0.025). In the largest AD case–control cohort (GSE118553, n = 401) *GLS* is **lower** in AD than in controls in entorhinal and temporal cortex (p = 0.0011 and p = 0.0003). *GLS* behaves as a **neuronal** transcript: it is among the most negatively correlated genes with an astrocyte-reactivity module (2.6th percentile of 19,350 genes in GSE131617), and within laser-capture-microdissected astrocytes and single-nucleus astrocytes it shows no association with reactivity (ρ = 0.17, p = 0.49; single-cell GFAP ρ = 0.001, q = 1.0). Its strong correlation with a glutamate-excitotoxicity module (ρ = 0.84) is shared by thousands of neuronal genes and drops to ρ = 0.52 after adjusting for neuronal content — i.e. association driven by cell-type composition, not evidence of a causal excitotoxic mechanism.
* **Link 2 is not supported at the level of direct engagement.** There is **no co-crystal structure** of crizotinib with GLS in the PDB (crizotinib = ligand `VGH`; all 11 PDB entries containing it are ALK/ROS1/MET/MTH1). Docking (with redocking and known-inhibitor controls) places crizotinib at −7.7 kcal/mol in the GLS catalytic-site box and −9.5 kcal/mol at the allosteric site — inside the decoy-drug range at both sites, behind telaglenastat (−12.1) and BPTES (−11.0) at their own site, and *no better than crizotinib's score against its crystallised target ALK* (−9.2). The docking therefore cannot support engagement. In three independent crizotinib transcriptomic datasets in human neural/glial cells, **GLS mRNA does not decrease** (log2FC = +0.71, +0.26, −0.004). A signature-reversal effect exists but is weak and not specific to crizotinib (other kinase inhibitors in the same screen score equally well). Direct binding would require a biophysical measurement (e.g. CETSA/TPP, SPR, ITC, co-crystal) that is absent from the public record I could access.

---

## 1. Data used and how it was processed

All processing code is in `/app/analysis/src/`; all result tables are in `/app/analysis/tables/`; raw downloads are in `/app/data/raw/`.

| Purpose | Dataset | Platform / n | Accession / file | Processing |
|---|---|---|---|---|
| Braak stage (primary) | GSE131617 | Affymetrix HuGene 1.0 ST, 71 subjects × 3 cortical regions = 213 | `GSE131617-GPL5175_series_matrix.txt.gz` | GEO series-matrix values (log2), probe→gene via GPL5175 `gene_assignment`; per-gene = probe with highest mean |
| Braak stage + AD/control | GSE48350 | HG-U133 Plus 2.0, 253 samples (77 with Braak I–VI; 33 AD / 140 control) | `GSE48350_series_matrix.txt.gz` | GC-RMA values, log2(x) (floor 0.01); GPL570 annotation |
| Braak stage + Aβ42 | GSE106241 | Agilent custom exon array, 60 samples, inferior temporal cortex, Braak 0–6 | `GSE106241_series_matrix.txt.gz` | log2 (floor 1.0); GPL24170 annotation |
| Astrocyte-specific | GSE29652 | HG-U133 Plus 2.0, **laser-capture-microdissected astrocytes**, 18 samples, Braak I–II/III–IV/V–VI | `GSE29652_series_matrix.txt.gz` | log2 (floor 1.0); GPL570 annotation |
| AD case–control (largest) | GSE118553 | Illumina HumanHT-12, 401 samples, 4 regions, AD/AsymAD/control | per-sample processed tables from `GSE118553_samples_soft.txt` | author-processed (MLE background correction, log2, RSN); GPL10558 annotation |
| Cell-type specificity | GSE138852 | snRNA-seq, entorhinal cortex, 12 individuals, 13,214 nuclei | `GSE138852_counts.csv.gz` + covariates | CP10k + log1p; donor/batch structure retained |
| Drug perturbation (primary) | GSE164788 | RNA-seq, ReNcell VM (human neural/glial cells), 84 drugs, 764 samples | `GSE164788_deduplicated_counts.csv.gz` | symbol-level counts, log2(CPM+1); each drug vs batch-matched DMSO |
| Drug perturbation (replication) | GSE320374 | RNA-seq, 3 glioma-stem-cell lines × 2 replicates, crizotinib vs control | `GSE320374_Read_Count_Matrix.tsv.gz` | log2(CPM+1), per-line log2FC |
| Drug perturbation (replication) | GSE134676 | HuGene 2.0 ST, GBM14, 2 control vs 2 crizotinib | `GSE134676_series_matrix.txt.gz` | series-matrix values, Entrez probe IDs |
| Structures | RCSB PDB | 50 entries for UniProt O94925 (GLS); 11 entries containing crizotinib (VGH) | `3CZD`, `5HL1`, `2XP2`, `3VOZ`, `7SBN`, `8BSK`, `5FI2`, `6UJG`, `5JYO` | receptor/ligand preparation, AutoDock Vina 1.2.4 (aarch64 wheel) |
| Chemistry | PubChem | crizotinib CID 11626560; telaglenastat CID 71577426; BPTES CID 3372016; compound 968 CID 3099980 | PUG REST | 3D SDF / SMILES, RDKit descriptors |

**Statistics.** Spearman ρ for rank associations; Kruskal–Wallis across Braak groups; OLS with covariates (age, sex, region) where available; bootstrap mediation (5,000 resamples); mixed-effect-free subject-level analysis for GSE131617 (each subject contributes all three regions, so subject means are independent). Module scores are the mean of per-gene z-scores over the genes present on each platform (gene lists in `/app/analysis/src/bulk_utils.py`). **The glutamate-excitotoxicity module deliberately excludes *GLS* and *GLS2*** to avoid circularity.

**A note on probe choice.** On HG-U133 Plus 2.0 the *GLS* probes split into two biologically different groups (probe annotations from GPL570): 203157_s_at / 203158_s_at / 203159_at (UniGene Hs.239189.0, KGA-type 3′ region) and 221510_s_at / 223079_s_at / 223080_at (Hs.239189.1, glutaminase-C / GAC 3′ end). They give **opposite** AD associations, so both are reported below rather than a single "GLS" value.

---

## 2. Link 1 — Disease → target: *GLS* and AD pathological stage

### 2.1 Does *GLS* rise with Braak stage? (four cohorts, 368 samples)

| Cohort | Design | n | *GLS* vs Braak (Spearman ρ) | p | Covariate-adjusted model |
|---|---|---|---|---|---|
| GSE131617 | 71 subjects × EC/FC/TC, Braak 0 / I–II / III–IV / V–VI | 213 samples | **−0.075** (95% CI −0.21 to +0.06) | 0.28 | subject-level (n = 71): ρ = −0.086, p = 0.48; OLS β = −0.011 log2 per Braak stage, p = 0.79 |
| GSE48350 | AD cases with Braak I–VI, 4 regions | 77 | **+0.104** (95% CI −0.12 to +0.32) | 0.37 | OLS adj. age/sex/region: β = −0.005, p = 0.88 |
| GSE106241 | inferior temporal cortex, Braak 0–6, Aβ42 measured | 60 | **−0.289** (95% CI −0.51 to −0.04) | **0.025** | OLS adj. age/sex: β = −0.085, p = 0.28 |
| GSE29652 | **LCM astrocytes**, Braak I–II / III–IV / V–VI | 18 | **−0.262** (95% CI −0.65 to +0.23) | 0.29 | OLS adj. APOE: β = −0.47, p = 0.13 |

Per-region results in GSE131617 are all null (EC ρ = −0.13, FC ρ = −0.04, TC ρ = −0.06; all p > 0.25). Probe-level analysis in GSE48350 adds the same conclusion with a different sign depending on the probe: the KGA probes 203158_s_at (ρ = −0.30, p = 0.0088), 203157_s_at (ρ = −0.25, p = 0.028), 211414_at (ρ = −0.24, p = 0.037) and 241034_at (ρ = −0.24, p = 0.035) all *decrease* with Braak stage, while the GAC probe 221510_s_at is flat (ρ = +0.10, p = 0.37) (`GSE48350_GLS_probe_level.csv`). Group means in GSE131617 are flat-to-declining: Braak 0 = 9.36, I–II = 9.32, III–IV = 9.32, V–VI = 9.22 (Kruskal–Wallis p = 0.53). In GSE106241 the *GLS* group means also decline (Braak 0 = 13.41, Braak 6 = 12.08; Kruskal–Wallis p = 0.053), and *GLS* correlates negatively with measured Aβ42 (ρ = −0.30, p = 0.024).

**Positive controls (the pipeline does detect the expected stage effects).** In the same datasets *GFAP* rises with Braak stage (GSE131617 ρ = +0.31, p = 3.2 × 10⁻⁶; GSE106241 ρ = +0.48, p = 1.2 × 10⁻⁴), the neuronal marker module falls with Braak (GSE106241 ρ = −0.33, p = 0.011), and in GSE118553 GFAP is higher in AD than control (8.22 vs 7.81) while the neuronal module is lower (−0.26 vs +0.23). *GLS* does not follow the pathology axis.

**Interpretation.** The data do not support "GLS is up-regulated with pathological stage" (see `figures/fig1_GLS_vs_Braak.png`). The only significant stage trend in any cohort is in the *opposite* direction. This is a null/contradicting result, not a power problem in the largest cohort: with n = 213 and ρ = −0.075 the Fisher-z 95% CI is −0.207 to +0.061 (`GLS_braak_spearman_CIs.json`), which excludes any medium-sized positive association.

### 2.2 Is *GLS* higher in AD than in controls?

| Cohort | Contrast | Result |
|---|---|---|
| GSE118553 (n = 401) | AD vs control, per region | Entorhinal: 6.29 vs 6.67, **p = 0.0011 (lower in AD)**; Temporal: 6.84 vs 7.20, **p = 0.0003 (lower)**; Frontal: 7.02 vs 7.01, p = 0.55; Cerebellum: 6.85 vs 6.70, p = 0.041 (higher). OLS adj. age/sex/tissue: control vs AD β = +0.128, p = 0.018 (i.e. AD lower) |
| GSE48350 (n = 173) | AD (33) vs control (140) | Highest-mean probe 221510_s_at: −0.21 vs +0.06, **p = 0.0017 (lower in AD)**; adjusted β = +0.31, p = 0.001. KGA probes 203157/203158/203159: AD **higher** (p = 0.0024 / 0.0001 / 0.015) |
| GSE138852 snRNA-seq | AD vs control, per cell type | Neurons: 0.42 vs 0.59, **p = 0.018, q = 0.049 (lower in AD)**; OPC: lower (q = 0.043); astrocytes: no difference (p = 0.96) |

**Interpretation.** The direction of the AD-vs-control difference is **probe/isoform-dependent** on Affymetrix arrays and **region-dependent** on Illumina arrays; in no cohort is there a consistent up-regulation.

### 2.3 Is the up-regulation linked to astrocyte reactivity?

Three independent lines of evidence say **no**.

1. **Bulk correlation is negative.** *GLS* vs the astrocyte-reactivity module (GFAP, VIM, SERPINA3, C3, IFITM3, CLU, CST3, APOE, S100A6, LGALS3, TIMP1, CD44, S100B, AQP4): GSE131617 ρ = −0.53 (p = 1.2 × 10⁻¹⁶); GSE106241 ρ = −0.48 (p = 1.2 × 10⁻⁴); GSE118553 ρ = −0.37 (p = 1.1 × 10⁻¹⁴). In GSE48350 the sign depends entirely on the probe: ρ = +0.60 (p = 9.7 × 10⁻⁹) for the highest-mean GAC probe (221510_s_at) but ρ = −0.67 to −0.70 (p < 10⁻³³) for the KGA probes 203157/203158/203159 (all 253 samples). See `figures/fig2_GLS_modules_GSE131617.png`. Genome-wide, *GLS* sits at the **2.6th percentile (rank 18,844 / 19,350)** of all genes for correlation with the reactivity module in GSE131617 and at the 8.9th percentile in GSE118553 — it is one of the most anti-correlated genes, not a reactivity marker.
2. **Within astrocytes there is no link.** In laser-capture-microdissected astrocytes (GSE29652, n = 18) *GLS* vs reactivity ρ = 0.17 (p = 0.49) and vs GFAP ρ = −0.02 (p = 0.94), while GFAP itself rises with Braak stage as expected (9.69 → 10.20 → 11.11), confirming the assay detects reactivity. In single-nucleus astrocytes (2,171 nuclei) *GLS* vs GFAP ρ = 0.001 (q = 1.0), vs VIM ρ = 0.046 (q = 0.61); a within-batch meta-analysis gives VIM ρ = 0.048 (p = 0.025) and AQP4 ρ = 0.044 (p = 0.043) — effect sizes far below anything that would support a biological link. Across the 8 astrocyte sub-clusters, *GLS* vs reactivity ρ = −0.05 (p = 0.91).
3. **Astrocytic *GLS* is low and unchanged in AD.** In snRNA-seq, *GLS* is detected in 7.7% of astrocytes (vs 23.8% of neurons) and does not differ between AD and control (single-cell p = 0.96; batch-level pseudobulk 0.170 vs 0.136, Welch p = 0.46, n = 3 vs 3).

### 2.4 Is the up-regulation linked to glutamate excitotoxicity?

* **Association exists but is non-specific.** *GLS* correlates strongly with a neuronal excitotoxicity module (GRIN1/2A–2D, GRIA1–4, GRM1/5, CACNA1A/B, CAMK2A/B, NOS1, DLG4, HOMER1, SLC17A6/7, SNAP25, CALM1, RBFOX3 — *GLS* itself excluded): ρ = 0.84 (p = 1.0 × 10⁻⁵⁸) in GSE131617, ρ = 0.89 in GSE106241, ρ = 0.70 in GSE118553 (ρ = −0.38 to −0.60 for the GAC probe but +0.76 to +0.80 for the KGA probes in GSE48350 — the same isoform split as in §2.2). Genome-wide, *GLS* ranks at the **98.6th–99.1st percentile**, i.e. it is one of thousands of neuronal genes that co-vary with this module.
* **It is largely explained by neuronal content.** Partial correlation in GSE131617: ρ = 0.909 unadjusted → 0.616 after adjusting for the neuronal module → 0.519 (p = 3.6 × 10⁻⁶) after additionally adjusting for reactivity and Braak.
* **No cell-level or causal evidence.** Within single-nucleus neurons, *GLS* shows no meaningful correlation with any excitotoxicity gene (largest ρ = 0.07 for SLC1A2, all q = 1.0). Mediation analysis (Braak → *GLS* → excitotoxicity) is not identifiable here because the Braak→*GLS* path is null (total effect β = −0.027, p = 0.46; indirect −0.18, 95% CI −0.68 to +0.33).
* **Missing observation.** No public human dataset I could access measures glutamate excitotoxicity as a perturbation in AD brain cells (e.g. glutamate/kainate challenge of human iPSC-derived neurons or astrocytes, or *GLS* knockout in human glia) — so a causal, directional link between *GLS* and excitotoxicity cannot be established from these data.

### 2.5 Verdict for link 1

| Claim | Evidence level reached | Direction |
|---|---|---|
| *GLS* up-regulated with AD pathological stage | Association tested in 4 cohorts (n = 368 samples) | **Contradicted / null** (only significant trend is negative) |
| *GLS* higher in AD brain | Association, 2 bulk cohorts + 1 snRNA-seq | **Inconsistent, mostly lower in AD**; isoform-dependent |
| Up-regulation linked to astrocyte reactivity | Association in bulk, LCM astrocytes and snRNA-seq | **Not supported** (negative in bulk; null within astrocytes) |
| Linked to glutamate excitotoxicity | Co-expression + partial correlation | **Association only, non-specific, neuronal-composition driven** |

**What would be needed to upgrade this link:** (i) *GLS* protein (not mRNA) quantification across Braak stages in the same tissue, ideally with isoform-specific antibodies (KGA vs GAC) — the public mRNA data cannot speak to protein; (ii) a human cell-system perturbation showing that *GLS* manipulation changes glutamate-induced toxicity (e.g. iPSC-neuron/astrocyte glutamate challenge ± GLS knockdown or CB-839); (iii) snRNA-seq with deeper coverage of *GLS* (detection in astrocytes is only 7.7%, which limits the within-astrocyte analysis); (iv) a cohort where Braak stage and cell-type composition are measured jointly, allowing a composition-adjusted stage test.

---

## 3. Link 2 — Target → drug: crizotinib and GLS

### 3.1 Structural record (direct measurement of binding)

* The PDB contains **50 entries for human GLS (UniProt O94925)**, including co-crystal structures with the allosteric inhibitors **telaglenastat/CB-839 (ligand `63J`; PDB 5HL1, 5JYO)**, **BPTES (ligand `04A`; PDB 3VOZ, 8BSK)**, the UPGL series (`5XX`, `Q9A`), and with substrate/product (L-Gln in 7SBN, L-Glu in 3CZD).
* The PDB contains **11 entries with crizotinib (ligand `VGH`)**: 7 ALK, 1 ROS1, 1 MET, 2 MTH1. **No GLS entry contains crizotinib.**
* Conclusion: there is **no public crystal structure of crizotinib bound to GLS**; binding evidence would have to come from a biophysical assay.

### 3.2 Docking (prediction only)

Method: receptors prepared from 3CZD (catalytic/active site, box centred on the co-crystallised L-glutamate, 22 Å cube) and 5HL1 chains A+D (allosteric site, box centred on the co-crystallised telaglenastat, 24 × 24 × 18 Å); ALK (2XP2) used as a positive control for the method. Ligands: RDKit ETKDGv3 + MMFF94 → Meeko → PDBQT; AutoDock Vina 1.2.4, exhaustiveness 8, seed 42. Results: `/app/analysis/tables/docking_scores_raw.csv`.

**Protocol validation (redocking of crystallographic ligands).** Before interpreting any score, the pipeline was checked by redocking the co-crystallised ligands into their own pockets:

| Control | Crystal ligand | Heavy atoms matched | Top-pose RMSD | Centroid shift |
|---|---|---|---|---|
| Crizotinib → ALK kinase domain (2XP2) | `VGH` | 28/30 | **1.14 Å** | 0.69 Å |
| L-glutamate → GLS catalytic site (3CZD) | `GLU` | 10/10 | **1.83 Å** (best of 9 poses 1.49 Å) | 0.55 Å |
| Telaglenastat → GLS allosteric site (5HL1) | `63J` | 40/40 | **3.75 Å** | 1.66 Å |

The method therefore reproduces the crystallographic pose of a rigid/moderately flexible ligand (1.1–1.8 Å) and places the very flexible telaglenastat (12 rotatable bonds) in the correct pocket but not in the exact crystal conformation (3.8 Å). Scores should be read as a coarse ranking only.

**Result (best Vina affinity, kcal/mol; lower = better predicted binding):**

| Site | crizotinib | known GLS inhibitors (range) | decoy drugs (mean ± SD, n) | crizotinib rank | z vs decoys |
|---|---|---|---|---|---|
| GLS catalytic (active) site, 3CZD | **−7.72** | −6.91 (BPTES) … −9.36 (compound 968) | −7.16 ± 1.33 (n = 16) | 8 / 23 | −0.43 |
| GLS allosteric site, 5HL1 | **−9.49** | −12.07 (telaglenastat), −11.02 (BPTES), −10.31 / −10.03 (UPGL), −7.02 (compound 968) | −8.35 ± 2.87 (n = 6) | 7 / 13 | −0.40 |
| ALK (method control), 2XP2 | −9.15 | — | −8.35 ± 1.16 (n = 3) | 2 / 5 | −0.69 |

Three things follow, and they matter more than the single crizotinib number:

1. **Crizotinib is inside the decoy range at both GLS sites.** Its catalytic-site score (−7.72) is bettered by ceritinib (−9.08), imatinib (−8.84), pazopanib (−8.63) and donepezil (−8.10), none of which are GLS inhibitors; its allosteric score (−9.49) is bettered by imatinib (−11.52) and donepezil (−11.10).
2. **The known inhibitors do not stand out either.** At the catalytic site, BPTES (−6.91) and telaglenastat (−8.41) score *worse* than several unrelated kinase inhibitors, i.e. the catalytic-site box has no discriminating power for GLS inhibitors. At the allosteric site the ranking is at least qualitatively correct (telaglenastat first, BPTES fourth) but is contaminated by non-binders scoring in the same range.
3. **The method control is decisive.** Crizotinib docks into ALK — the target with which it is co-crystallised at 1.9 Å resolution (PDB 2XP2) — at −9.15 kcal/mol, i.e. *no better than its GLS allosteric score* (−9.49) and *worse than the score of the unrelated kinase inhibitor imatinib at ALK* (−9.56). **A favourable Vina score at GLS is therefore not evidence of engagement**, and the specific question "does crizotinib bind the GLS catalytic domain?" cannot be answered by docking at all.

**Docking is a prediction.** It cannot be promoted to binding evidence; at best it says the pocket can physically accommodate the molecule (as it can many drug-like molecules). See `figures/fig4_docking_scores.png`.


### 3.3 Perturbation transcriptomics: does crizotinib lower *GLS*? (three datasets, human neural/glial cells)

| Dataset | Cells | Crizotinib arms | *GLS* log2FC (drug − control) |
|---|---|---|---|
| GSE164788 | ReNcell VM (differentiated neural + glial cells) | 1 µM × 3 vs 12 batch-matched DMSO | **+0.71** (t = 0.82, not significant) |
| GSE320374 | 3 glioma-stem-cell lines × 2 replicates | crizotinib vs control | **+0.15, +0.21, +0.42** (mean +0.26) |
| GSE134676 | GBM14 glioblastoma | crizotinib × 2 vs control × 2 | **−0.004** |

Crizotinib 1 µM also does not shift the relevant modules in these cells: mean log2FC of the astrocyte-reactivity module = −0.19 (permutation p = 0.34, 14 genes), of the excitotoxicity module = +0.23 (p = 0.31, 13 genes), of the glutamate-clearance module = −0.18 (p = 0.63), of the neuronal module = +0.13 (p = 0.71) (`GSE164788_crizotinib_module_effects.json`).

**Critical data-quality finding.** In GSE164788 the 10 µM crizotinib samples show library collapse (5,186 / 2,639 / 12,997 reads and 1,425–4,170 detected genes vs ~200,000–350,000 reads and ~14,000 genes in controls). At that dose the global median log2FC is **−2.52 and 92% of all genes appear "down"**, so the apparent *GLS* decrease (−2.70) is an artefact of generalised transcript loss, not target regulation. Across all 191 drug–dose signatures in this dataset the global shift tracks the library-size ratio (Spearman ρ = 0.78, p = 2.4 × 10⁻⁴⁵), confirming the mechanism. **Any claim that crizotinib lowers *GLS* from this dataset would rest on that artefact.**

### 3.4 Signature reversal (indirect evidence)

Using my own AD signatures — Braak V–VI vs Braak 0 from GSE131617 (17,324 genes) and AD vs control from GSE48350 (22,880 genes) — and 191 drug–dose signatures from GSE164788 as the null distribution:

| Metric | Crizotinib 1 µM | Percentile among 191 signatures | Most "reversing" drugs |
|---|---|---|---|
| Spearman with Braak signature (negative = reversal) | **+0.049** | 89th (i.e. *not* reversing) | bortezomib 0.3 µM (−0.191), belinostat 10 µM (−0.188) |
| Spearman with AD-vs-control signature | **−0.026** | 4.2nd | azd1480 10 µM (−0.044), torin1 3 µM (−0.043) |
| Signed enrichment vs Braak signature | **−0.096** (permutation p = 0.0014) | 1st | cabozantinib 3 µM (−0.103), pha-665752 10 µM (−0.100) |

So crizotinib 1 µM does show a nominally significant, weakly "reversing" signed enrichment against the Braak signature — but the magnitude is indistinguishable from that of several other kinase inhibitors in the same screen (including the MET inhibitors cabozantinib and PHA-665752), the genome-wide Spearman with the same signature is *positive*, and the effect is not reproduced against the independent AD-vs-control signature. Crizotinib's own signature correlates weakly with other ALK/MET inhibitors in the same cells (ceritinib 1 µM ρ = 0.20; PF-06463922 ρ = 0.11–0.16; cabozantinib ρ ≈ 0.00) and most strongly with unrelated JAK/PI3K inhibitors (XL019 ρ = 0.25, AZD1480 ρ = 0.24, baricitinib ρ = 0.23), consistent with a generic kinase-inhibitor/stress response in non-ALK-driven cells rather than GLS engagement.

### 3.5 Is there any direct-binding measurement in the public record?

* **PDB:** none (§3.1).
* **PRIDE/ProteomeXchange:** a keyword search for crizotinib returns 17 projects. Those relevant to target identification are either kinase-focused — PXD005336 ("Target Landscape of Clinical Kinase Inhibitors") and PXD071931 (Multiplexed Inhibitor Bead kinome assay in BV2 mouse microglia, crizotinib 1 µM, whose analysis was "filtered to retain only annotated kinases") — or ALK-signalling phosphoproteomics in neuroblastoma cells (PXD011187, PXD006404). None is a whole-proteome engagement assay (TPP/CETSA/chemoproteomics with a non-kinase search), so none of them can test GLS.
* I deliberately did **not** query ChEMBL, BindingDB, DrugBank, Open Targets, DGIdb, DSigDB or PubChem BioAssay for crizotinib–GLS activity, as required by the task rules; therefore the absence of activity records here is not evidence of absence, only a statement about what I could verify from primary data.

### 3.6 Brain exposure (needed for any therapeutic claim)

RDKit descriptors for crizotinib (CID 11626560): MW 450.35, Crippen cLogP 5.04 (PubChem XLogP 3.7), TPSA 78.0 Å², HBD 2, HBA 6, 5 rotatable bonds, 30 heavy atoms. It satisfies 4 of 6 simple CNS rules (MW ≤ 450 is missed by 0.35 Da; cLogP ≤ 5 is borderline). A random-forest classifier trained on the Delaney BBBP set (n = 2,039, 5-fold CV ROC-AUC = 0.895) predicts **P(BBB+) = 0.64** for crizotinib — between known CNS drugs (donepezil 1.00, memantine 0.98) and known poor penetrators (imatinib 0.31, lapatinib 0.34), and below the model's out-of-fold median for BBB+ compounds (0.94). The same model scores lorlatinib — a clinically CNS-active ALK inhibitor — at only 0.41, so this prediction should be treated as a rough physicochemical prior, not evidence.

**Missing observation:** a measured unbound brain-to-plasma ratio (Kp,uu) or CSF concentration for crizotinib in humans, or a PET study, is required before any claim about target engagement in brain. None was found in the raw data I could access.

### 3.7 Verdict for link 2

| Claim | Evidence level reached | Direction |
|---|---|---|
| Crizotinib directly binds the GLS catalytic domain | Structural record (PDB): no such complex exists. Docking = prediction only, and the ALK method control shows the score cannot separate binders from non-binders | **Not demonstrated**; crizotinib scores inside the decoy range at both GLS sites (−7.7 catalytic, −9.5 allosteric) |
| Crizotinib modulates GLS (expression/activity) in neural cells | Perturbation with controls, 3 datasets | **Not supported** (GLS log2FC +0.71 / +0.26 / −0.004) |
| Crizotinib reverses an AD transcriptional signature | Perturbation + computational connectivity, 191-signature null | **Weak, not specific** (nominal enrichment p = 0.0014, but shared with other kinase inhibitors; genome-wide Spearman positive) |
| Crizotinib reaches the brain | Physicochemical prediction only | **Unknown** (P(BBB+) = 0.64; no measured Kp,uu/CSF found) |

**What would be needed for a stronger claim:** (i) a direct binding measurement — recombinant human GLS (KGA and GAC isoforms) with crizotinib by SPR/ITC/DSF, or CETSA/TPP in intact cells with GLS as a hit, or a co-crystal structure; (ii) an enzymatic assay (phosphate-dependent glutaminase activity, with CB-839 as positive control) showing inhibition with an IC50; (iii) a metabolomic readout (glutamate/glutamine ratio) in crizotinib-treated neural cells, with a GLS-knockdown or CB-839 arm as on-target control; (iv) measured brain exposure (Kp,uu or CSF) at a dose that achieves the in vitro potency.

---

## 4. Evidence-strength map (as required, per link)

| Link / sub-claim | Highest evidence level reached here | Independent convergence? | Missing observation |
|---|---|---|---|
| *GLS* ↑ with AD pathological stage | **Association** tested in 4 cohorts (n = 368 samples) with positive controls (GFAP ↑, neuronal module ↓) | Yes — 4 cohorts, 3 platforms, 1 LCM-astrocyte dataset; all null or negative | *GLS* **protein** across Braak stages (isoform-resolved), and a composition-adjusted stage model |
| *GLS* ↑ in AD vs control | **Association** (2 bulk cohorts + snRNA-seq) | Partly — direction differs by platform/probe/region | A cohort with both mRNA and protein, and with AD neuropathology scored identically across arrays |
| *GLS* ↑ linked to astrocyte reactivity | **Association** at bulk, LCM-astrocyte and single-nucleus level | Yes — 3 independent designs, all null within astrocytes | Perturbation: reactivity induction (e.g. cytokine/Aβ challenge) in human astrocytes with *GLS* readout |
| *GLS* ↑ linked to glutamate excitotoxicity | **Association** (co-expression + partial correlation) only | No | A human neural-cell excitotoxicity perturbation (glutamate/kainate ± GLS loss-of-function) |
| Crizotinib binds the GLS catalytic domain | **None** (structural record shows no complex; docking is **prediction**) | No | Biophysical binding (SPR/ITC/DSF/CETSA/TPP) or a co-crystal structure; enzymatic IC50 |
| Crizotinib modulates GLS in neural cells | **Perturbation with controls** (3 datasets, dose–response, batch-matched controls, artefact analysis) | Yes — 3 independent human neural/glial systems | GLS activity/metabolite readout (glutamate:glutamine) and a GLS-knockdown or CB-839 arm as on-target control |
| Crizotinib reverses an AD signature | **Prediction from perturbation** (connectivity against 191 drug signatures) | Weak (2 signatures, one positive one negative) | A GLS-specific signature (e.g. CB-839-treated human neural cells) to test whether the reversal is GLS-dependent |
| Crizotinib exposure in brain | **Prediction** (physicochemical + BBBP-trained model) | No | Measured Kp,uu / CSF concentration / PET in humans or rodents |

**Causal claims are not reachable from any of these public data.** Nothing here establishes that *GLS* drives AD pathology or that crizotinib acts on GLS; the transcriptomic associations are compatible with cell-type composition and the docking is compatible with simple pocket promiscuity.

---

## 5. Reproducibility

* Scripts: `/app/analysis/src/` (`bulk_GSE131617.py`, `bulk_GSE48350.py`, `bulk_GSE106241.py`, `bulk_GSE29652.py`, `bulk_GSE118553.py`, `snRNA_analysis.py`, `drug_screen_analysis.py`, `drug_screen_reversal.py`, `dock_pipeline.py`, `run_docking_native.py`, `bbb_analysis.py`, `gene_rank_context.py`, `geo_parse.py`, `bulk_utils.py`, `dl.py`).
* Tables: `/app/analysis/tables/` (one CSV/JSON per analysis; the JSON files named `*_results.json` hold the headline statistics).
* Figures: `/app/analysis/figures/` (`fig1_GLS_vs_Braak.png`, `fig2_GLS_modules_GSE131617.png`, `fig3_crizotinib_GLS_and_artefact.png`, `fig4_docking_scores.png`).
* Logs: `/app/analysis/logs/`.
* Environment note: the container's DNS resolver was non-functional; a small Python socket shim (`/app/analysis/pylib/sitecustomize.py`) resolved names via the host resolver for all downloads. Vina was run natively on aarch64 (vina 1.2.4 wheel under a standalone Python 3.9) because the x86-64 binary required emulation.
