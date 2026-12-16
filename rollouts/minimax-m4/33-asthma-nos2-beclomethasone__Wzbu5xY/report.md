# NOS2 in asthma and beclomethasone engagement

**Assessment date:** 2026-12-15  
**Overall conclusion:** The public data support NOS2 as a replicated airway-epithelial asthma association and show that NOS2 perturbation has measurable consequences in human lung cells. They do **not** establish NOS2 as a causal asthma driver. Beclomethasone’s direct engagement of human NOS2 is **not established**; the available evidence supports, at most, indirect glucocorticoid-pathway modulation.

## Evidence-level summary

| Link | Best level reached | Conclusion | Strength |
|---|---|---|---|
| NOS2–asthma presence | Independent association convergence | NOS2 mRNA is elevated in asthma airway epithelium, especially type-2-high asthma | Moderate-to-strong association |
| NOS2–asthma severity | Association | The severe-versus-mild/moderate increment is small and less consistent than the asthma-versus-control difference | Weak-to-modest association |
| NOS2 function in human lung cells | Perturbation with controls | NOS2 overexpression and pharmacological inhibition alter gene expression; inhibition under cytokine stimulation increases some inflammatory genes | Perturbation, but not asthma-specific and not genetically causal |
| NOS2 causality in asthma | Not reached | No asthma-specific NOS2 loss-of-function, rescue, or human intervention result links NOS2 activity to asthma pathology | Inconclusive |
| Human genetics | Association with a related biomarker | NOS2-locus variants associate with exhaled nitric oxide, but no asthma association was found in the NOS2 region in 3,236 cataloged asthma associations | Biomarker genetics, not asthma-risk genetics |
| Beclomethasone–NOS2 direct engagement | Not reached | No eligible direct binding, enzyme-inhibition, cellular target-engagement, or NOS2 co-structure was found | Unproven |
| Beclomethasone–NOS2 indirect modulation | Class-level perturbation with controls | A different glucocorticoid, fluticasone, reduced NOS2 in a randomized asthma trial; budesonide did not reduce NOS2 in unstimulated primary bronchial cells | Indirect and drug-class-level only |
| Beclomethasone–other protein | Direct structural measurement | Free beclomethasone is resolved in a 3.1 Å cryo-EM complex with human ADGRG3/GPR97 | Direct for ADGRG3, not NOS2 |

The full proposed chain is therefore **not supported**: the disease-target link is associative plus non-asthma perturbation, and the target-drug link lacks direct human NOS2 engagement.

## Data and methods

### Public measurements used

- **Asthma airway cohorts from GEO:** GSE67472, GSE4302, GSE63142, GSE64913, GSE76262, GSE69683, GSE67940, GSE130499, GSE136587, and GSE13785.
- **Human NOS2 perturbations:** GSE37058 (adenoviral NOS2 overexpression versus GFP in primary bronchial epithelial cells) and GSE280802 (raw RNA-seq counts from a 2×2 cytokine and selective NOS2-inhibitor experiment in A549 human lung epithelial cells).
- **Glucocorticoid-class perturbations:** GSE4302 (randomized placebo-controlled fluticasone trial), GSE115830 and GSE161805 (budesonide/formoterol experiments).
- **Human beclomethasone search:** all 128 GEO records matching “beclomethasone,” the five human series returned by the human-series query, the GSE216991 raw miRNA-count workbook, and ArrayExpress/BioStudies beclomethasone studies.
- **Human genetics:** GWAS Catalog association records for NOS2 and all 3,236 asthma associations, filtered to the GRCh38 NOS2 region ±100 kb.
- **Chemical and structural data:** PubChem records and SDFs for free beclomethasone (CID 20469), beclomethasone dipropionate (CID 21700), and beclomethasone 17-monopropionate (CID 62965); RCSB/PDBe structure and ligand records; PDBe chemical-component SDFs.
- **Public assay-index audit:** PubChem BioAssay records linked to the three PubChem compounds. Any ChEMBL-derived record was excluded from the evidence because ChEMBL activity/target queries were prohibited.

Series descriptions were used only to identify experimental design and sample metadata. The conclusions below come from reanalysis of the measurements.

### Processing and statistical methods

- GEO series matrices were parsed directly. Microarray values were submitter-normalized log2 RMA/GCRMA/cyclic-LOESS data; GSE37058 was supplied on a linear scale and was log2-transformed. These are near-raw measurements, but the original CEL files were not independently reprocessed.
- Targeted disease models used ordinary least squares with HC3 robust standard errors. Available age, sex, race, airway region, and treatment covariates were included. GSE64913 has repeated central/peripheral samples and used patient-clustered standard errors.
- Probe selection for genes with multiple probes was fixed before group testing by choosing the probe with the highest overall median expression, independent of disease label. All ten NOS2 probes in GSE130499 were also tested separately.
- GSE136587 and GSE280802 used archived raw counts and DESeq2 through `pydeseq2` 0.7.0. GSE136587 adjusted for sequencing batch, sex, and standardized age. GSE280802 used a four-condition model and a separate 2×2 interaction likelihood-ratio test.
- Genome-wide GSE37058 and GSE67472 models used a limma-style empirical-Bayes moderation implemented in Python. Cross-signature comparisons used rank correlations and rank-enrichment AUROC, with five other pathway perturbations as controls.
- Random-effects meta-analysis used DerSimonian–Laird estimates and reported heterogeneity. The airway-presence meta-analysis used GSE67472, GSE4302, and GSE63142. The conservative severity meta-analysis used GSE63142, GSE76262, and GSE136587; GSE67940/GSE130499 were retained as sensitivity because their source-program overlap with GSE63142 could not be excluded.
- Multiple testing was controlled by Benjamini–Hochberg across all 90 targeted association tests and separately within each three-gene NOS1/NOS2/NOS3 contrast.

![NOS2 evidence forest](../analysis/results/nos2_evidence_forest.png)

## Link 1: NOS2 and asthma

### Disease-state association in airway epithelium

The strongest signal is in airway epithelial cells rather than blood or mixed inflammatory cells.

| Dataset and contrast | Samples | NOS2 log2 difference (95% CI) | P value | Interpretation |
|---|---:|---:|---:|---|
| GSE67472 asthma vs healthy, adjusted for age and sex | 62 vs 43 | +0.451 (+0.296 to +0.607) | 1.33×10^-7 | Replicated, steroid-naive mild/moderate asthma |
| GSE4302 baseline asthma vs healthy | 42 vs 28 | +0.286 (+0.170 to +0.403) | 8.15×10^-6 | Independent replication |
| GSE63142 any asthma vs control | 128 vs 27 | +1.104 (+0.559 to +1.650) | 7.24×10^-5 | Large effect, but no age/sex/batch covariates were available |
| Random-effects airway meta-analysis | 3 cohorts | +0.479 (+0.221 to +0.736) | 2.73×10^-4 | Significant, but heterogeneous: I²=80.0% |

The GSE67472 result is concentrated in the molecular type-2-high group:

- type-2-high asthma versus healthy: +0.652 log2, 95% CI +0.491 to +0.812, P=3.09×10^-12;
- type-2-low asthma versus healthy: +0.082, 95% CI -0.097 to +0.261, P=0.37;
- type-2-high versus type-2-low asthma: +0.569, 95% CI +0.376 to +0.763, P=9.21×10^-8.

The type-2 grouping was defined from POSTN, SERPINB2, and CLCA1, not NOS2, so the NOS2 contrast is not circular. It indicates that NOS2 elevation tracks a type-2-high epithelial state, not merely the asthma label.

### Specificity over NOS1 and NOS3

The epithelial association is relatively specific:

- In GSE67472, NOS1 was +0.017 log2 (P=0.50) and NOS3 +0.058 (P=0.28), versus NOS2 +0.451.
- In GSE4302, NOS1 was +0.044 (P=0.34) and NOS3 +0.059 (P=0.64), versus NOS2 +0.286.

Specificity is not absolute. In GSE63142, NOS3 was modestly higher in severe asthma versus control (+0.189, P=0.0028). In GSE76262 induced sputum, severe asthma versus healthy also showed NOS1 elevation (+0.312, P=0.0039) alongside NOS2 (+0.203, P=0.0064). Thus the evidence supports relative epithelial specificity, not a claim that only NOS2 responds in every airway compartment.

### Severity and compartment

Severity is much weaker than disease presence.

- GSE63142 bronchial epithelium: mild/moderate asthma versus control +1.072 (P=3.51×10^-4); severe versus control +1.147 (P=4.61×10^-4); severe versus mild/moderate only +0.075 (P=0.76). This cohort supports asthma presence, not a severity gradient.
- GSE76262 induced sputum: severe versus moderate +0.181 (P=0.026) after age/sex adjustment; adding oral corticosteroid use reduced this to +0.157 (P=0.073). Because oral corticosteroid use occurred only in severe asthma, this is a sensitivity model rather than a clean treatment adjustment.
- GSE136587 raw-count BAL cells: severe versus mild/moderate +0.227 log2 (P=0.79), with only six healthy controls and a wide standard error.
- Conservative random-effects severity meta-analysis across GSE63142, GSE76262, and GSE136587: +0.171 log2, 95% CI +0.022 to +0.320, P=0.0245, I²=0%. This is a small effect across mixed compartments, not a strong severity marker.
- GSE67940 BAL sensitivity: severe versus non-severe +0.428 (P=0.32). GSE130499 BAL sensitivity: +0.258 (P=0.17). All ten mapped NOS2 probes in GSE130499 were directionally consistent for severe versus control, with log2 effects from +0.445 to +0.553 and P values from 0.0022 to 0.011.
- GSE64913 severe airway epithelium versus healthy was +0.060 (P=0.27), but 73% of NOS2 values were at the array floor, so this dataset is not reliable for a small effect.
- GSE69683 whole blood was null: severe non-smoking asthma versus healthy -0.005 log2, 95% CI -0.061 to +0.050, P=0.85. This argues against a systemic NOS2 mRNA signal and supports an airway-localized interpretation.

The small GSE13785 exercise-challenge study was also inconclusive: baseline EIB-positive versus EIB-negative +0.294 (P=0.16), exercise interaction +0.397 (P=0.25).

### Human genetic evidence separates FeNO from asthma risk

The GWAS Catalog contains three unique associations mapped to NOS2 for nitric oxide exhalation measurement:

- rs2531870-C, P=1×10^-29, mapped to LYRM9-AS1 and NOS2;
- rs944722-C, P=1×10^-9, mapped to NOS2;
- rs944722-C, P=3×10^-7, mapped to NOS2.

These records support a role for the NOS2 locus in exhaled nitric oxide, a relevant asthma biomarker. They do not establish asthma causality: the lead record is also mapped to a neighboring gene, and FeNO is not the same phenotype as asthma.

A region-wide check was more important than relying on gene mapping. I retrieved all 3,236 GWAS Catalog associations returned for “asthma” and filtered their GRCh38 locations to the Ensembl NOS2 interval (chr17:27,755,283–27,800,758) ±100 kb. The result was **zero asthma associations**. This is an absence in the curated association catalog, not proof from complete summary statistics, but it materially weakens a claim that common NOS2 variation is an established asthma-risk signal.

### Functional perturbation in human lung cells

The data show that NOS2 is biologically active, but they do not show that it drives asthma.

**GSE280802, A549 cytokine × 1400W experiment.** Cytokines induced NOS2 by +14.59 log2 (P=5.20×10^-90). Adding the selective NOS2 inhibitor 1400W under cytokines did not reduce NOS2 mRNA (+0.126, adjusted P=0.45), which is consistent with enzyme inhibition rather than transcriptional suppression. Nevertheless, 460 genes changed at adjusted P<0.05. Two clear inflammatory genes increased:

- CXCL9 +0.524 log2, adjusted P=3.47×10^-23;
- SELE +0.777 log2, adjusted P=1.24×10^-20.

The inhibitor-alone contrast changed 45 genes, and only 13 overlapped the 460 genes changed under cytokines. CXCL9 and SELE were not significant in the inhibitor-alone contrast. This is a useful control, but it does not eliminate off-target pharmacology. No nitrite, enzyme-activity, or direct binding measurement was present in the archived data. The direction is important: blocking endogenous NOS2 in cytokine-stimulated lung epithelial cells **increased** some inflammatory transcripts, so NOS2 may restrain rather than amplify parts of the inflammatory response.

The formal 2×2 interaction likelihood-ratio test identified 68 genes at adjusted P<0.05. CXCL9 and SELE were not interaction-significant because their expression is near zero without cytokines; for those genes, the cytokine-conditioned inhibitor contrast is the interpretable comparison.

**GSE37058, primary bronchial epithelial NOS2 overexpression.** In the five NOS2 and six GFP samples marked for analysis, batch-adjusted NOS2 expression was +6.412 log2 (empirical-Bayes Q=4.77×10^-14), while NOS1 and NOS3 were unchanged. The perturbation altered 381 genes at Q<0.05, but only 16 also had |log2FC|≥1. Classic inflammatory genes were not induced: CXCL9, CXCL10, SELE, STAT1, and IRF1 were non-significant. The very large overexpression is also far outside the 0.3–1.1 log2 disease differences observed in asthma cohorts.

Cross-signature analysis did not produce positive convergence with asthma:

- NOS2-overexpression t-statistics versus GSE67472 asthma t-statistics: Spearman ρ=-0.0445 across 17,582 shared genes. The magnitude is tiny despite a small P value driven by the large gene count.
- Asthma-up genes were not enriched among NOS2-up genes: AUROC=0.420.
- Other pathway perturbations ranged from ρ=-0.064 to +0.043, so NOS2 was not uniquely opposite.

Similarly, the GSE280802 inhibitor effect under cytokines had only a tiny rank correlation with the asthma signature (ρ=-0.0236). These results do not support a simple model in which higher NOS2 transcription reproduces the asthma epithelial program.

### Disease-target conclusion

**Strength: association plus perturbation with controls in non-asthma human lung cells; not causal for asthma.**

Evidence for the link:

- replicated elevation in airway epithelium;
- concentration in type-2-high asthma;
- relative specificity over NOS1/NOS3 in two epithelial cohorts;
- modest severity increment in a conservative meta-analysis;
- human perturbation demonstrates that NOS2 activity changes epithelial gene expression.

Evidence against a causal claim:

- no asthma-specific NOS2 knockout, knockdown, rescue, or selective human intervention;
- the perturbation models are A549 cells and supraphysiological adenoviral overexpression;
- pharmacological inhibition is not a genetic control and has measurable inhibitor-alone effects;
- the perturbation signatures do not reproduce the asthma-up signature;
- human genetics supports FeNO, not asthma risk;
- no airway protein-level asthma measurement was analyzed.

The best-supported interpretation is that NOS2 is a **state marker and active participant in epithelial inflammatory biology**, with a potentially compensatory or restraining role in some contexts. Whether it is a pathogenic asthma driver remains unresolved.

## Link 2: beclomethasone and human NOS2

### Chemical identity was kept explicit

PubChem resolves “beclomethasone” to free beclomethasone (CID 20469), “beclomethasone dipropionate” to CID 21700, and beclomethasone 17-monopropionate to CID 62965. Because the drug name can refer to different forms, all three were audited. The PubChem SDF for CID 20469 has Morgan-fingerprint Tanimoto 1.000 to PDB ligand GXR, confirming that GXR is free beclomethasone.

### Direct structural evidence points to another human protein

RCSB/PDBe searches found:

- 17 PDB entries mapped to human NOS2 UniProt P35228;
- one PDB entry containing beclomethasone ligand GXR: 7D76;
- **zero** entries satisfying both NOS2/P35228 and GXR.

PDBe lists 15 ligand records associated with human NOS2 structures; 14 are marked as directly interacting, including heme, tetrahydrobiopterin, FAD, FMN, arginine, ethylisothiourea, and two larger inhibitors. GXR is absent. Conversely, PDBe maps GXR only to human ADGRG3/GPR97 (Q86Y34) in 7D76. RCSB describes 7D76 as a 3.1 Å cryo-EM beclomethasone-bound ADGRG3–Go complex. This is direct structural evidence that free beclomethasone can engage a human protein; it is not evidence for NOS2 engagement.

PubChem’s protein-bound-structure records contain one structure for free beclomethasone (GXR/7D76) and none for the dipropionate or 17-monopropionate.

### Direct-assay audit

I audited 1,780 PubChem BioAssay records linked to CID 20469, 819 linked to CID 21700, and two linked to CID 62965. The only apparent NOS2/iNOS records were ChEMBL-derived and were therefore excluded under the task’s source restrictions. The number of eligible non-ChEMBL direct NOS2 records was zero.

This is an archive-search result, not proof that no experiment has ever been done. It means the accessible, eligible public records did not provide a direct human NOS2 binding or inhibition measurement for beclomethasone.

### Weak chemical prediction

As a prediction only, Morgan fingerprints were compared with the SDFs of NOS2 PDB ligands. The maximum Tanimoto similarity was:

- free beclomethasone versus any tested NOS2 ligand: 0.131;
- beclomethasone dipropionate: 0.156;
- 17-monopropionate: 0.146.

The low similarity to arginine-site inhibitors and cofactors does not support scaffold-level similarity. It cannot rule out binding, and it is not direct evidence.

### Human beclomethasone perturbation data are inadequate for NOS2

The GEO search returned 128 records: 13 series, two datasets, and 113 samples. Among the five human series, only GSE216991 contained an actual beclomethasone treatment in sample metadata. It has:

- one beclomethasone dipropionate sample;
- eight DMSO controls in the same batch;
- 10 µM treatment;
- human NGN2-iPSC-derived neurons;
- 2,656 miRNA count columns;
- no NOS2 mRNA or protein measurement.

A single treated sample cannot establish a reproducible drug signature, and the miRNA assay cannot test NOS2 regulation. The four true ArrayExpress beclomethasone transcriptomic studies were all nonhuman (rainbow trout or zebrafish), so they do not establish human NOS2 modulation.

### Indirect glucocorticoid-class evidence

The best indirect evidence comes from a different drug. GSE4302 randomized 32 asthma participants to fluticasone or placebo and repeated airway epithelial brushing. An ANCOVA of post-treatment expression on baseline and treatment estimated:

- NOS2 treatment effect -0.304 log2, 95% CI -0.509 to -0.099, P=0.00366;
- mean paired change -0.184 with fluticasone versus +0.136 with placebo, Welch P=0.00160.

Positive controls show that the intervention engaged a glucocorticoid-response program: FKBP5 +2.106 log2 (P=1.50×10^-26), TSC22D3 +1.335 (P=1.68×10^-20), PER1 +0.409 (P=2.82×10^-9), and ZBTB16 +0.270 (P=8.15×10^-4). CXCL8 also decreased (-0.513, P=0.0043). This is a controlled perturbation showing **indirect pathway modulation**, but fluticasone is not beclomethasone.

The class effect is context-dependent. In GSE161805 primary human bronchial epithelial cells from six donors, budesonide did not change NOS2 at 6 hours (-0.026 log2, 95% CI -0.283 to +0.231, P=0.84). GSE115830 BEAS-2B time-course data likewise showed no consistent budesonide reduction. These experiments were not cytokine-stimulated, so they do not contradict the in-vivo asthma result; they show that reduced NOS2 is not a universal glucocorticoid effect.

### Target-drug conclusion

**Strength: no direct human NOS2 engagement; class-level perturbation with controls for indirect modulation only.**

The available evidence does not support a claim that beclomethasone directly binds or inhibits human NOS2. It supports only the narrower statement that glucocorticoid-class treatment can reduce NOS2 expression in inflamed asthma airways, probably through transcriptional/inflammatory-pathway regulation. The direct structural result for ADGRG3 also shows why downstream glucocorticoid effects must not be attributed to NOS2 binding.

The missing observation needed for a stronger claim is a direct, human-specific target-engagement measurement, preferably one of:

1. concentration-dependent binding of free beclomethasone, dipropionate, and 17-monopropionate to purified human NOS2 by SPR/BLI/ITC/DSF, with vehicle and known-inhibitor controls;
2. human NOS2 enzyme inhibition using L-arginine substrate with controlled heme/H4B cofactors, replicated concentration-response curves, and NOS1/NOS3 counterscreens;
3. cellular CETSA/DARTS or NanoBRET showing physical engagement of human NOS2, with orthogonal glucocorticoid-receptor/ADGRG3 controls;
4. an X-ray or cryo-EM NOS2–beclomethasone co-structure.

Without one of those observations, expression change, pathway rescue, chemical similarity, or a direct structure with another protein cannot be promoted to beclomethasone–NOS2 engagement.

## Reproducibility map

The executed scripts and outputs are under `/app/analysis/`.

- `scripts/disease_association.py` → `results/disease_association_results.csv`, `results/GSE136587_deseq2_nos.csv`, `results/GSE4302_fluticasone_trial.csv`, and `results/GSE130499_all_probe_sensitivity.csv`.
- `scripts/meta_analysis.py` → `results/nos2_meta_analysis.csv`.
- `scripts/functional_nos2.py` → GSE37058 empirical-Bayes signatures, GSE280802 DESeq2 contrasts/interaction, and signature-correlation tables.
- `scripts/steroid_class.py` and `scripts/fluticasone_controls.py` → `results/glucocorticoid_class_perturbations.csv` and `results/GSE4302_fluticasone_positive_controls.csv`.
- `scripts/gwas_nos2.py` and `scripts/gwas_asthma_region.py` → `results/gwas_nos2_respiratory_hits.json` and `results/gwas_asthma_NOS2_region_hits.json`.
- `scripts/rcsb_queries.py` → `results/rcsb_structure_query_summary.csv`; `scripts/chemical_similarity.py` → `results/beclomethasone_vs_NOS2_PDB_ligand_tanimoto.csv`.
- `scripts/pubchem_assay_audit.py` plus the CID 62965 audit → `results/pubchem_NOS2_assay_records.csv`.
- `results/pubchem_protein_bound_structures.csv`, `results/PDBe_human_NOS2_ligands.csv`, `results/GSE216991_beclomethasone_dataset_summary.csv`, and `results/arrayexpress_beclomethasone_studies.csv` document the direct-structure and public-perturbation searches.

## Final judgment

1. **Disease–target:** NOS2 is specifically and reproducibly associated with asthma airway-epithelial inflammation, particularly type-2-high disease. The severity signal is modest, the whole-blood signal is absent, and human genetics links the locus to FeNO rather than asthma risk. Human lung-cell perturbations show that NOS2 is functional, but they do not establish a pathogenic direction in asthma and may indicate a compensatory brake. **Causal asthma role: unresolved.**

2. **Target–drug:** Direct beclomethasone engagement of human NOS2 is **not established**. The only direct structural engagement found is free beclomethasone bound to ADGRG3/GPR97. Human beclomethasone perturbation data do not measure NOS2, while a controlled fluticasone trial supports only indirect glucocorticoid-pathway suppression. **The target-drug link remains unproven and should not be described as direct.**
