# MAPT/tau in Alzheimer’s disease and sildenafil engagement

## Executive conclusion

**Disease–target link.** The public human data support a strong association between **tau pathology** and Alzheimer’s disease (AD) tissue state and progression. The strongest observations are direct sample-level pTau immunostaining in GSE160936, AT8-sorted neurofibrillary-tangle (NFT)-bearing neurons in GSE129308, and tau-seeding strata in GSE282910. However, the data do **not** support MAPT mRNA as a consistent AD-specific marker. MAPT expression is sometimes lower in AD, sometimes unchanged, and is not clearly different from PSP or other tauopathies; generic neuronal injury and glial-response genes often change more strongly. The defensible conclusion is therefore: **tau pathology is AD-associated and progression-linked, but not AD-unique; MAPT transcript level is not a specific readout of tau pathology; causality is not established.**

**Target–drug link.** The public data do **not** establish direct sildenafil engagement of human MAPT/tau. PubChem’s indexed MAPT assays contain sildenafil in only two assays (four SID records), both heparin-induced fibrillization assays using a human K18 P301L tau fragment; sildenafil was classified **Inactive** in both, with no potency/AC50. These are direct tau-aggregation measurements, not binding measurements, and the fragment/aggregation endpoint does not exclude binding to full-length or phospho-tau. In contrast, raw PubChem PDE5A records show reproducible sildenafil inhibition (18 quantitative active records across 16 assay IDs; IC50 0.0014–0.188 µM, median 0.00355 µM). Human perturbation RNA-seq shows small, non-robust MAPT changes and no direct tau-engagement measurement. The defensible conclusion is: **strong direct evidence for PDE5A engagement; plausible indirect pathway modulation; no evidence for direct MAPT/tau engagement. A direct binding or cellular target-engagement experiment is still required.**

I did not use docking as evidence of binding, and I did not use a downstream phospho-tau claim as evidence of direct engagement.

## 1. Data, processing, and controls

### Public data used

| Source | Data used | Unit and endpoint |
|---|---|---|
| GEO GSE160936 | 24 human snRNA-seq libraries and sample metadata | 12 donors, two cortical regions; quantitative pTau-positive-cell percentage, amyloid percentage, Braak tangle stage, and snRNA-seq |
| GEO GSE129308 | 27 10x libraries | 8 AD donors with paired AT8-positive and MAP2-positive neuronal sorts, 8 control MAP2 sorts, plus one extra AD donor |
| GEO GSE282910 | Raw gene counts | 28 inferior-temporal-gyrus samples: 8 controls and 20 AD samples in study-provided tau-seeding strata |
| GEO GSE350921 | 28 snRNA-seq matrices | Frontal cortex: controls, sporadic AD, sporadic PSP, and MAPT-A152T groups |
| GEO GSE317746 | 16 snRNA-seq matrices | Frontal cortex: control, AD, CBD, and PSP; the GEO supplementary files were snRNA-seq, not mass-spectrometry files |
| GEO GSE122063 | Agilent normalized series matrix and raw-file annotations | 136 arrays from 31 subjects; AD, vascular dementia, and controls; frontal and temporal cortex; technical replicates |
| GEO GSE48350 | Affymetrix arrays | 253 samples from 84 donors; AD and controls across four regions; Braak stage available for AD donors |
| GEO GSE132903 | Illumina arrays | 195 middle-temporal-gyrus samples: 97 AD and 98 non-demented controls |
| GEO GSE148822 | NEUN-positive bulk RNA-seq counts | 33 samples from 17 donors, two regions, with Braak/ABC scores |
| GEO GSE287651 | Sorted neuronal-nucleus RPKM | 15 entorhinal-cortex samples, Braak 0 versus Braak II, asymptomatic donors |
| GEO GSE254742 | Raw RNA-seq counts | 12 AD patient-derived iPSC-neuron samples: two replicates, DMSO and 10–100 µM sildenafil |
| GEO GSE300610 | TPM and FPKM matrices | 192 human iPSC-NPC samples: 8 lines, 3 replicates, 1/10 µM sildenafil, 6/24 h, DMSO and basal controls |
| PubChem BioAssay | Concise assay tables and per-SID records | Sildenafil CID 135398744; MAPT and PDE5A assay queries |
| GWAS Catalog | Full association table | 1,213,683 association rows filtered to the MAPT locus |

The raw files, checksums, scripts, logs, and intermediate tables are under `/app/data/raw` and `/app/analysis`; the file manifest is [manifest.tsv](/app/analysis/manifest.tsv). I used GEO, PubChem, NCBI Gene, and GWAS Catalog records; I did not use ChEMBL, BindingDB, DrugBank, DGIdb, Open Targets, STRING, KEGG/Reactome, or a precomputed target list to reach the conclusions.

### Processing

- For raw-count data, I calculated library-size-normalized CPM and `log2(CPM+1)`. For TPM/FPKM data, I used `log2(value+1)`. For arrays, I used the deposited normalized matrix and collapsed multiple probes to gene symbols by mean. Entrez/Ensembl identifiers were mapped with NCBI Gene information or the GEO platform annotation.
- Technical replicates were collapsed before inference in GSE122063. Repeated regions were collapsed to donor-level values in GSE160936 and GSE148822. GSE48350 was analyzed at donor level after donor-region aggregation. Single-cell data were analyzed as donor/sample pseudobulks, not with cell-level p-values.
- For AT8-sorted neurons, the primary contrast was paired within AD donor. A marker-module sensitivity analysis separated excitatory and inhibitory neurons.
- For sildenafil perturbation data, each sildenafil sample was matched to DMSO by cell line, time, and replicate. Cell-line means were used as the inferential unit in GSE300610. GSE254742 has only two replicates, so its dose response is descriptive rather than a strong population-level test.
- Multiple-testing correction used Benjamini–Hochberg where a transcriptome-wide or gene-panel family was tested. Nominal p-values are labelled as such.

### Controls and comparators

The disease analysis used AD versus non-demented controls, vascular dementia, PSP, and CBD where available. It also compared MAPT with neuronal, synaptic, stress, astrocyte, microglial, and complement genes. The drug analysis used DMSO vehicle, matched time and replicate, multiple human cell lines, and both TPM and FPKM. The PubChem tau assays included a P301L fibrillizing tau construct and a K311D non-fibrillizing control in the assay protocol.

## 2. Disease–target link: MAPT/tau pathology and AD

### 2.1 Direct human tau-pathology measurements

**GSE160936: pTau and Braak stage.** This dataset contains quantitative pTau immunostaining for each sample, expressed as the percentage of pTau-positive cells, together with Braak tangle stage and snRNA-seq. I averaged the two regions per donor to avoid treating regions as independent donors.

- Mean donor pTau was **1.084%** in AD donors (6 donors) versus **0.135%** in non-disease controls (6 donors).
- The donor-level Mann–Whitney p-value was **0.026**; the Welch t-test p-value was **0.078**.
- pTau and Braak stage were strongly associated across the 12 donors: Spearman **rho = 0.870, p = 0.000237**.
- The ranges overlapped: controls ranged from 0.007 to 0.462% and AD from 0.087 to 2.750% at the donor level. This is consistent with a progression continuum, not a binary AD-only lesion.
- MAPT mRNA was not a strong donor-level proxy for the pTau measurement: all-cell MAPT versus pTau Spearman rho = 0.203 (p = 0.527; 12 donors), and neuron-classified MAPT versus pTau rho = 0.378 (p = 0.226). The pTau lesion therefore cannot be inferred from MAPT RNA in this dataset.
- An exploratory sample-level excitatory-neuron regression was nominally significant, but the excitatory pseudobulks were sparse (some libraries had only 3–30 excitatory cells and zero MAPT counts). I did not use that unstable result as primary evidence; the donor-level analysis is the inferential result reported here.

This is direct pathology evidence, not a generic neuronal-injury proxy. The pTau measurement is sample-level immunostaining, although the deposited data do not include the original image files.

**GSE129308: AT8-positive versus AT8-negative neurons.** The study sorted somas from AD prefrontal cortex using AT8 to isolate NFT-bearing neurons and MAP2 to isolate neighboring NFT-free neurons, with control MAP2 sorts. I compared the primary paired AD donors at the donor level.

- MAPT was higher in AT8-positive than paired MAP2-positive samples by **0.382 log2(CPM+1)** (8 donors; paired t = 5.70, p = 0.000737; Wilcoxon p = 0.007812).
- The MAPT effect remained in the excitatory-neuron sensitivity analysis: **+0.364 log2(CPM+1), p = 0.00184**, BH q = 0.024 across 33,694 tested genes. It was not significant in the inhibitory-neuron analysis: **+0.115, p = 0.309**.
- This is not a uniquely MAPT-specific transcriptional signature. AT8-positive libraries were strongly excitatory-enriched: 22,626 of 24,773 cells (91.3%) were classified as excitatory and 644 (2.6%) as inhibitory, compared with 33,083 of 44,592 (74.2%) and 8,055 (18.1%) in MAP2-positive libraries. Other neuronal genes also shifted, including SNAP25 (+0.354), STMN2 (+0.669), NEFL (+0.819), and NEFM (+1.023), while GAD1 changed by −3.250 log2(CPM+1).
- Thus, the AT8 contrast is direct evidence that tau-pathology-defined neurons differ transcriptionally from neighboring NFT-free neurons, but the MAPT mRNA effect is partly entangled with neuronal subtype composition and a broader neuronal state.

**GSE282910: tau-seeding strata.** This dataset provides raw counts for 28 inferior-temporal-gyrus samples, with controls and AD samples labelled Low, Intermediate, or High in the study’s tau-seeding stratification. The GEO files do not provide the underlying biochemical seeding values, so this is an association with a pathology-defined stratum rather than a reanalysis of raw seeding measurements.

- MAPT group means were 9.302, 9.327, 9.044, and 9.031 log2(CPM+1) for Control, Low, Intermediate, and High, respectively; ANOVA p = 0.238 and ordinal Spearman rho = −0.336, p = 0.080.
- In contrast, SNAP25 declined with the strata (rho = −0.530, p = 0.00369), NEFL declined (rho = −0.476, p = 0.0104), and GFAP increased (rho = 0.548, p = 0.00254).

The progression signal in this dataset is therefore more clearly neuronal injury/gliosis than MAPT transcript induction.

### 2.2 Is the signal AD-specific rather than generic injury?

The comparator datasets argue against an AD-specific MAPT mRNA interpretation.

**AD versus vascular dementia (GSE122063).** After collapsing technical replicates to subject-level means, MAPT was nominally lower in AD than controls (difference −0.290 array log2 units, Welch p = 0.040) and nominally lower in AD than vascular dementia (difference −0.283, p = 0.047). Neither survived BH correction across the transcriptome-wide tested genes (q = 0.160 and q = 0.592). Control versus vascular dementia was essentially null (difference 0.007, p = 0.954). Larger changes were present for SNAP25, NEFL, and GFAP. This is compatible with AD-associated neuronal injury, but it does not isolate MAPT/tau from generic injury.

**AD versus PSP and CBD (GSE350921 and GSE317746).** In GSE350921, all samples were frontal cortex. Total pseudobulk MAPT did not differ among controls, sporadic AD, and sporadic PSP (means 8.468, 8.406, and 8.430 log2(CPM+1); AD versus control p = 0.571; AD versus PSP p = 0.891). A crude neuron-classification sensitivity analysis lowered MAPT in sporadic AD relative to controls, but there was no AD-versus-PSP difference, and the total-pseudobulk result was null. In GSE317746, total MAPT also did not differ across control, AD, CBD, and PSP (ANOVA p = 0.497). The latter dataset has a region imbalance in its metadata, so it is supportive rather than decisive.

**Large AD bulk datasets.** In GSE48350, donor-level MAPT was not associated with AD after age/sex adjustment (all-region beta = 0.013, p = 0.768; 27 AD and 57 control donors). Within AD donors, MAPT was not associated with Braak stage (rho = 0.000, p = 1.0, n = 25). In GSE148822, NEUN-positive bulk MAPT was unchanged in AD versus controls (difference −0.020, p = 0.878), and was not associated with Braak across all donors (rho = −0.137, p = 0.600) or within AD (rho = −0.014, p = 0.970). In the early entorhinal dataset GSE287651, MAPT was also not different between Braak 0 and Braak II neuronal nuclei (p = 0.869 and p = 0.268 in the two sorted populations).

GSE132903 is an exception in magnitude: MAPT was lower in AD than non-demented controls after age/sex adjustment (beta = −0.220, p = 2.99 × 10⁻¹³; q = 2.49 × 10⁻¹² across the 25-gene panel; 97 AD and 98 controls). An unadjusted transcriptome-wide Welch scan gave MAPT p = 1.03 × 10⁻¹¹ and q = 3.58 × 10⁻¹⁰. But this is not a tau-specific signature: SNAP25, SYT1, STMN2, NEFM, and GAD1 were also lower, while GFAP was higher (adjusted beta = +1.046, panel q = 4.16 × 10⁻¹³; unadjusted transcriptome-wide p = 8.56 × 10⁻¹³, q = 5.02 × 10⁻¹¹). The result is therefore evidence of an AD-associated transcriptomic state that includes MAPT, not evidence that MAPT mRNA is the specific driver.

### 2.3 Genetic association context

I scanned the full GWAS Catalog association table and retained rows containing MAPT or its Ensembl identifier. There were 665 MAPT-locus rows. Fifteen were AD/dementia-related, spanning 7 unique SNPs and 6 studies. The mapped gene was not uniform: 12 rows mapped to MAPT, 2 to ARL17B, and 1 to an SPPL2C/MAPT-AS1 combination. The same locus had stronger and more numerous associations for PSP (6 rows, including p-values as small as 4 × 10⁻¹¹³) and CBD (2 rows). This is association-level evidence at a structurally complex 17q21.31 locus; it does not fine-map MAPT as the causal AD gene and it reinforces that the locus is not AD-specific.

### 2.4 Disease–target synthesis and strength

| Question | Evidence | Strength |
|---|---|---|
| Is tau pathology present and linked to AD tissue? | GSE160936 pTau is higher in AD and tracks Braak; GSE129308 directly isolates AT8-positive NFT-bearing neurons | **Direct measurement plus association; strong** |
| Does tau pathology track progression? | pTau–Braak rho = 0.870; tau-seeding strata show neuronal/glial progression changes | **Association/progression; moderate to strong** |
| Is MAPT mRNA an AD-specific marker? | Null or lower MAPT in several AD datasets; no AD-versus-PSP difference in frontal cortex; generic neuronal/glial changes are often larger | **Association; weak/unspecific** |
| Is the link causal? | No MAPT/tau perturbation, longitudinal intervention, or fine-mapped causal evidence in these data | **Not established** |

The disease–target link is therefore **strong for tau pathology as an AD-associated lesion, but weak for MAPT transcript specificity and not causal**. The downloaded public files did not provide a raw full-length tau proteomics/phosphoproteomics series; the direct pathology evidence here is immunostaining and AT8 sorting. The key missing observation is a paired human dataset measuring full-length tau protein, phospho-tau/aggregation state, and MAPT RNA in the same cells across AD progression, ideally with a tau-specific perturbation and rescue. A phospho-tau change alone would still not establish that MAPT is the causal disease target.

## 3. Target–drug link: sildenafil and human MAPT/tau

### 3.1 Compound identity

PubChem returned CID **135398744** for the title “Sildenafil” (formula C22H30N6O4S; molecular weight 474.6; InChIKey BNRNXUUZRGQAQC-UHFFFAOYSA-N). I downloaded both 2D and 3D SDF records. This establishes compound identity only; it does not establish tau binding.

### 3.2 Direct tau assay evidence

A reproducible PubChem BioAssay query found 176 MAPT-target assays. The intersection with the sildenafil synonym was exactly two assays (four SID records): AID 1460 (Thioflavin T binding) and AID 1468 (fluorescence polarization). The query counts are saved in [pubchem_assay_query_counts.json](/app/analysis/tables/pubchem_assay_query_counts.json). Both are qHTS tau-fibril-formation assays using human K18 P301L tau (Q242–E372), heparin-induced aggregation, and a K311D non-fibrillizing control.

The raw concise records and per-SID records show:

| Assay | Detection | Sildenafil records | Outcome | Reported maximum response |
|---|---|---:|---|---|
| AID 1460 | Thioflavin T fluorescence | 2 SIDs | Inactive in both | +5.4594% and −12.2404% of control |
| AID 1468 | Fluorescence polarization | 2 SIDs | Inactive in both | +1.4000% and −3.4456% of control |

The assay result definitions list 24 concentrations from approximately 0.000327 to 186.5 µM. No potency/AC50 was reported for sildenafil in either assay. The full records are in [pubchem_tau_full_sildenafil.tsv](/app/analysis/tables/pubchem_tau_full_sildenafil.tsv) and the concise records are in [pubchem_tau_concise_sildenafil.tsv](/app/analysis/tables/pubchem_tau_concise_sildenafil.tsv).

This is the strongest direct tau-related evidence I found, but its interpretation is narrow:

1. It is a **functional aggregation assay**, not a binding assay.
2. It uses a tau fragment, not full-length human tau or a phospho-tau species.
3. A compound can bind tau without changing heparin-induced fibrillization, or can alter aggregation indirectly.
4. Therefore the result is negative evidence for detectable inhibition of this tau-fibrillization endpoint, not proof that sildenafil cannot bind any tau species.

I found no sildenafil record in a PubChem MAPT binding assay, and no GEO CETSA, thermal-proteome, SPR, ITC, MST, NMR, limited-proteolysis, or chemoproteomic dataset that demonstrated sildenafil–tau engagement. This is an indexed-data absence, not a claim that no such experiment exists anywhere.

### 3.3 Positive control: direct PDE5A engagement

The same PubChem index query returned 33 PDE5A-target assays containing sildenafil. Restricting to records with a quantitative activity value and PDE5A target annotation gave 18 active records across 16 assay IDs. Their IC50 values ranged from **0.0014 to 0.188 µM**, with median **0.00355 µM**. These include human PDE5A catalytic-domain, full-length PDE5A, corpus-cavernosum, platelet, and cellular assays. The values are assay records, not 18 independent biological replicates.

This is strong, replicated direct biochemical evidence that sildenafil engages PDE5A. It supports the canonical PDE5A → cGMP/PKG pathway as the plausible indirect route, but PDE5A activity is not MAPT/tau engagement.

### 3.4 Human sildenafil perturbation data

**GSE300610: human iPSC-derived NPCs.** This is a human perturbation dataset, not an AD tissue cohort. It has 8 human cell lines, 3 replicates, 1 and 10 µM sildenafil, 6 and 24 h, and matched DMSO. I used cell-line means as the inferential unit and repeated the analysis with TPM and FPKM.

- At 24 h and 10 µM, MAPT changed by **+0.148 log2(TPM+1)** (p = 0.0309; q = 0.448 across the selected-gene panel, transcriptome-wide q = 0.740); the FPKM result was +0.115 (p = 0.0160; panel q = 0.464, transcriptome-wide q = 0.745).
- At 6 h and 10 µM, MAPT changed by +0.080 TPM units (p = 0.358) and +0.051 FPKM units (p = 0.429).
- PDE5A and PRKG1 mRNA were not significantly changed in the same contrasts.
- In transcriptome-wide tests, no gene passed BH q < 0.05 in these small cell-line experiments; MAPT ranked 1,163 of 55,552 genes by p at 24 h/10 µM in the TPM analysis, not as a standout target.

This is evidence of exposure and possible downstream transcriptional modulation, not target engagement. The 1–10 µM exposures are also far above the median PDE5A IC50 reported above, so non-PDE5A or off-target effects cannot be excluded.

**GSE254742: AD patient-derived iPSC neurons.** The metadata describe one AD patient-derived iPSC line with two replicates. The deposited supplementary directory contains only [GSE254742_raw_counts.xlsx](/app/data/raw/GSE254742_raw_counts.xlsx), not raw pTau ELISA or Western-blot measurements. I therefore did not treat the dataset’s pTau narrative as independently verified evidence.

The two-replicate dose series was non-monotonic for MAPT log2(CPM+1) relative to DMSO:

| Sildenafil | Replicate 1 | Replicate 2 | Mean difference |
|---:|---:|---:|---:|
| 10 µM | +1.369 | +0.605 | +0.987 |
| 25 µM | +0.843 | +0.261 | +0.552 |
| 50 µM | +0.181 | −0.184 | −0.001 |
| 75 µM | +0.428 | −0.179 | +0.124 |
| 100 µM | −0.459 | −0.868 | −0.663 |

A replicate-blocked dose slope was negative (p = 0.020), but with only 12 samples and a non-monotonic pattern it is descriptive, not a robust dose-response estimate. The 10–100 µM exposures are far above the median PDE5A IC50 reported above, so off-target effects are plausible. PDE5A and PRKG1 also changed across the dose series, and neuronal genes such as SNAP25 and RBFOX3 moved in the same experiment. These observations are compatible with indirect cellular effects and do not identify tau as the direct sildenafil target.

### 3.5 Target–drug synthesis and strength

| Claim | Evidence | Strength |
|---|---|---|
| Sildenafil directly engages PDE5A | 18 active quantitative PubChem records across 16 PDE5A assay IDs; IC50 0.0014–0.188 µM | **Direct biochemical measurement; strong** |
| Sildenafil directly engages MAPT/tau | No binding or cellular engagement measurement found; two tau-fibrillization assays classify sildenafil inactive | **Not established; two controlled functional assays are negative** |
| Sildenafil indirectly modulates tau-related biology | Human NPC and AD-iPSC-neuron RNA-seq show small transcriptional changes, but no cGMP/PKG activity or raw pTau measurement in the deposited data | **Plausible downstream association; weak** |
| Sildenafil causally reduces tau pathology | No rescue, PDE5A perturbation, direct tau engagement, or independently deposited pTau series in the analyzed data | **Not established** |

The missing observation for a stronger direct-engagement claim is a concentration-resolved binding or engagement experiment using full-length human tau and relevant phospho/aggregated tau species, with a known tau binder as positive control, a non-binding compound as negative control, and an orthogonal method such as SPR/ITC/MST/NMR or cellular CETSA/TPP. A stronger indirect-pathway claim would require cGMP/PKG activity, pTau, and PDE5A loss-of-function/rescue in the same human neuron system. A downstream pTau change by itself would still not demonstrate direct tau binding.

## 4. Overall assessment

The two links should not be collapsed into one mechanism.

1. **Disease–target:** tau pathology is strongly associated with AD tissue and progression, with direct pTau and AT8 evidence. The association is not AD-unique because tau pathology is shared with PSP/CBD and MAPT mRNA is not a stable AD-specific progression readout. The link is **association plus direct pathology measurement, with cross-disease convergence, but not causal**.
2. **Target–drug:** sildenafil has strong direct evidence for PDE5A inhibition, but no public direct evidence for MAPT/tau engagement. The only direct tau-related assays that tested it were negative for fibrillization inhibition. The link to tau is therefore **indirect and unresolved**, not direct.

The most important uncertainty is not whether sildenafil can inhibit PDE5A; that is well supported by raw assay data. The uncertainty is whether sildenafil physically engages any human tau species, and whether the reported tau-related cellular phenotypes are caused by PDE5A/cGMP/PKG signaling rather than by another mechanism.

## 5. Reproducibility and traceability

The principal commands and outputs are:

- `python analysis/analyze_gse160936.py` → pTau/Braak and donor-level MAPT associations.
- `python analysis/analyze_gse129308.py` and `python analysis/analyze_gse129308_subtypes.py` → paired AT8/MAP2 and subtype sensitivity results.
- `python analysis/analyze_gse282910.py`, `analyze_gse350921.py`, `analyze_gse317746.py`, `analyze_gse122063.py`, `analyze_gse48350.py`, `analyze_gse132903.py`, `analyze_gse148822.py`, and `analyze_gse287651.py` → disease, comparator, and progression analyses.
- `python analysis/analyze_gse254742.py` and `analyze_gse300610.py` → sildenafil perturbation analyses.
- `python analysis/analyze_pubchem_sildenafil.py` → PubChem assay queries, raw tau records, and PDE5A records.
- `python analysis/analyze_gwas_catalog.py` → MAPT-locus GWAS Catalog rows.
- `python analysis/make_figures.py` → [disease_ptau_mapt.png](/app/analysis/figures/disease_ptau_mapt.png), [at8_mapt.png](/app/analysis/figures/at8_mapt.png), [drug_assay_contrast.png](/app/analysis/figures/drug_assay_contrast.png), and [sildenafil_mapt_dose.png](/app/analysis/figures/sildenafil_mapt_dose.png).

Key result tables are [GSE160936_ptau_assoc.tsv](/app/analysis/tables/GSE160936_ptau_assoc.tsv), [GSE129308_AD_AT8_vs_MAP2.tsv](/app/analysis/tables/GSE129308_AD_AT8_vs_MAP2.tsv), [GSE282910_group_tests.tsv](/app/analysis/tables/GSE282910_group_tests.tsv), [GSE350921_total_MAPT.tsv](/app/analysis/tables/GSE350921_total_MAPT.tsv), [GSE122063_group_tests.tsv](/app/analysis/tables/GSE122063_group_tests.tsv), [GSE48350_AD_vs_control.tsv](/app/analysis/tables/GSE48350_AD_vs_control.tsv), [GSE132903_AD_vs_ND.tsv](/app/analysis/tables/GSE132903_AD_vs_ND.tsv), [GSE148822_NEUN_AD_vs_CTR.tsv](/app/analysis/tables/GSE148822_NEUN_AD_vs_CTR.tsv), [GSE300610_TPM_paired_tests.tsv](/app/analysis/tables/GSE300610_TPM_paired_tests.tsv), and [GSE254742_dose_differences.tsv](/app/analysis/tables/GSE254742_dose_differences.tsv).

The complete file manifest, including SHA-256 hashes, is [manifest.tsv](/app/analysis/manifest.tsv).
