# ERBB2 (HER2) in HER2-overexpressing breast cancer, and trastuzumab engagement

## Bottom line

The public data strongly support the first part of the chain: **ERBB2 amplification is associated with marked ERBB2 RNA and protein overexpression in a substantial breast-cancer subset**, and CRISPR fitness screens show that this subset is enriched for HER2 dependency. The evidence is not a clean causal demonstration, however, because ERBB2 sits in a co-amplified amplicon, adjusted dependency models are imprecise or non-significant, and an independent DepMap subset replicates only weakly.

The second part separates into two different claims. **Trastuzumab directly binds HER2: strong, direct experimental evidence.** **Trastuzumab's antitumour effect is caused by that engagement: not established by the raw data analyzed here.** The structures prove physical complex formation, not affinity, cellular target occupancy, or growth inhibition. The analyzed PRISM release contains no trastuzumab treatment, and the genetic and lapatinib results are not trastuzumab-specific.

No prohibited conclusion source or published abstract was used. All numbers below come from the executed scripts and result files under `analysis/`.

## Data and processing

| Data | Role | Processing |
|---|---|---|
| TCGA-BRCA PanCan Atlas through the cBioPortal API, study `brca_tcga_pan_can_atlas_2018` | Disease–target association | Primary tumours only; RSEM RNA, GISTIC, log2CNA, CPTAC protein/phosphoprotein, and RPPA profiles. These are normalized archive measurements, not FASTQ reprocessing. |
| Sanger Project Score 21Q2 release | CRISPR perturbation | Breast model-source rows; scaled Bayesian fitness factors joined to RNA expression and to DepMap absolute copy number through `SangerModelID`/`BROAD_ID`. Higher scaled Bayesian factor means stronger dependency. |
| DepMap 24Q4 Public | Independent CRISPR replication | Non-engineered breast models, excluding DCIS; Chronos gene effect, absolute copy number, and TPM expression. More negative Chronos effect means stronger dependency. |
| PRISM Repurposing 20Q2 | Pharmacological control/negative result | Replicate-collapsed log2 viability, screen `MTS010`, STR-passing breast models; eight-dose AUC for lapatinib, gefitinib, and erlotinib. Lower AUC means greater sensitivity. |
| RCSB PDB coordinates `1N8Z`, `6OGE`, `8PWH`, `7MN8`, `6BGT` | Direct target–drug measurement | Heavy-atom interface contacts, solvent-accessible surface area, DBREF-to-UniProt mapping, and cross-structure epitope overlap. No docking or prediction was used. |

Downloads and SHA-256 checksums are recorded in `analysis/results/download_manifest.json`, `analysis/results/download_additional_manifest.json`, and `analysis/results/pdb_manifest.json`. The principal result files are `tcga_*.json/csv`, `project_score_summary.json`, `depmap_summary.json`, `prism_summary.json`, and `pdb_interface_summary.json` in `analysis/results/`; full command output is in `analysis/logs/`.

## Link 1 — disease to target

### Association: very strong

Among 1,070 primary TCGA-BRCA samples with GISTIC values, 123 had high-level ERBB2 amplification (**11.5%**). ERBB2 RNA correlated with log2 copy number across samples (Spearman **ρ = 0.667**, p = **1.26e-138**).

High-amplification versus diploid samples had median log2(RSEM+1) expression of **16.423 versus 12.661**, a **13.57-fold** difference, Cliff's δ **0.953**, and Mann–Whitney p = **4.67e-66**. A broader sensitivity definition, log2CNA ≥ 1 versus < 1, retained an **11.85-fold** difference (p = **9.70e-72**). Of the top RNA-expression decile, **90.8%** was highly amplified, an **8.00-fold** enrichment over the cohort prevalence; **91.1%** of highly amplified samples exceeded the diploid-expression 95th percentile.

The RNA association was not explained away by the adjacent GRB7 measurement or global aneuploidy. In an OLS model of ERBB2 expression adjusted for ERBB2 log2CN, GRB7 log2CN, fraction genome altered, and histology (n = 548), the ERBB2 copy-number coefficient was **1.020** (95% CI **0.451–1.590**, p = **0.000472**), GRB7 copy number had p = **0.808**, and model R² was **0.744**.

Protein measurements converged with RNA:

| Assay | Amplified / reference n | Median fold difference | Cliff's δ | p |
|---|---:|---:|---:|---:|
| CPTAC protein | 20 / 85 | **3.50×** | 0.925 | 1.46e-10 |
| RPPA | 102 / 774 | **4.66×** | 0.853 | 1.15e-44 |

All 11 measured ERBB2 phosphopeptides had higher median values in amplified samples, with Benjamini–Hochberg FDR < 0.05. Examples were ERBB2 pS1053 (**4.70×**, FDR **1.09e-8**), pS1024 (**3.35×**, FDR **8.75e-8**), and pT671 (**1.77×**, FDR **0.000441**). Fold differences were calculated as 2 raised to the median log-intensity difference, matching the supplied log-scale profiles.

### Perturbation: supportive, but not definitive causal proof

Project Score showed higher ERBB2 dependency with higher ERBB2 copy number. In the combined analysis there were 41 model-source rows with copy number, representing **29 unique models**; 20 rows, representing 15 unique models, had copy number ≥ 4. The combined-row medians were **−0.567 versus −3.425** scaled Bayesian factor for amplified versus reference rows (difference **2.858**, p = **0.000804**). Because some models were screened by both Broad and Sanger, I also performed source-stratified and model-level sensitivity analyses:

| Project Score analysis | n | Amplified / reference median score | Difference | p |
|---|---:|---:|---:|---:|
| Broad only | 26 | −0.599 / −4.526 | 3.927 | 0.0274 |
| Sanger only | 15 | 0.056 / −3.329 | 3.385 | 0.00458 |
| Mean of available screens per unique model | 29 | −0.931 / −3.324 | 2.393 | 0.00828 |

The model-level expression–dependency Spearman correlation was **ρ = 0.653** (n = 42, p = **2.77e-6**). However, the Sanger-only adjusted OLS model, controlling for GRB7 copy number and the median copy number of selected 17q12 genes, had an amplification coefficient of **6.09** but a 95% CI of **−8.48 to 20.66** and p = **0.412** (n = 15). Thus the unadjusted perturbation association is strong, but adjusted causal attribution is weak.

DepMap 24Q4 provided a separate screen. Among 90 non-engineered breast models, 34 had both ERBB2 gene effect and copy number; 16 had copy number ≥ 4. Median Chronos effects were **−0.411 versus −0.147** (difference **−0.264**, Cliff's δ **−0.521**, p = **0.0102**). The top expression quartile was more dependent than the rest (**−1.611 versus −0.239**, p = **2.87e-5**), and expression correlated with dependency (Spearman **−0.663**, p = **3.81e-7**).

The DepMap replication was weaker after removing overlap with Sanger Project Score: 21 evaluable models remained, and the amplified-versus-reference difference was **−0.125** with p = **0.149**. In an adjusted DepMap model including ERBB2 copy number, ERBB2 expression, and subtype (n = 31), copy number had β **−0.0175** (95% CI **−0.0617 to 0.0267**, p = **0.437**) and expression had p = **0.395**.

### Evidence against a simple causal interpretation

- **Amplicon confounding.** GRB7, STARD3, MIEN1, and PGAP3 are frequently co-amplified and overexpressed with ERBB2 in TCGA. In DepMap, ERBB2 and GRB7 absolute copy numbers were identical in all 52 informative models (Pearson r ≈ 1), so those two loci cannot be separated by copy-number adjustment.
- **Limited driver specificity.** ERBB2 had the strongest positive copy-number–dependency association among the eight tested 17q12 genes in Project Score, but other amplicon genes also showed associations in DepMap. This supports ERBB2 as a prominent dependency, not the only possible driver.
- **No uniform downstream MAPK phospho-signal.** CPTAC MAPK1 pT185/Y187 and MAPK3 pT202/Y204 were not elevated in amplified versus diploid tumours (p = **0.974** and **0.921**, respectively). ERBB2 phosphorylation is therefore not equivalent to demonstrated uniform activation of every downstream pathway in every tumour.
- **Weak pharmacological convergence.** In PRISM, lapatinib AUC did not differ significantly between ERBB2-amplified and reference models (**0.943 versus 0.916**, p = **0.625**, n = 18). Gefitinib and erlotinib were also non-significant (p = **0.736** and **0.625**). This small negative result does not refute HER2 dependency, but it does not strengthen a drug-specific claim.

**Strength assessment for Link 1:** very strong association across RNA, copy number, protein, and phosphoprotein; moderate CRISPR perturbation evidence with multiple controls; partial independent convergence. The defensible conclusion is that **HER2 dependency is enriched in ERBB2-amplified/overexpressing breast cancer**, not that ERBB2 has been proven to be the sole causal driver in every such tumour.

## Link 2 — target to drug

### Direct binding: strong

The 2.52 Å X-ray structure `1N8Z` contains Herceptin/trastuzumab Fab chains A/B bound to the human ERBB2 extracellular domain, chain C (Rfree **0.284**). Direct coordinate measurement found:

- **14 antibody interface residues** and **17 HER2 interface residues** within 4.0 Å;
- minimum heavy-atom distance **2.417 Å**;
- approximate buried surface area **1,557 Å²** using a 1.4 Å probe;
- three oppositely charged antibody–receptor residue pairs with polar atoms within 4 Å;
- HER2 UniProt positions **579, 580, 582, 583, 591–595, 613, 615, 618, 620, 622, and 624–626** at the interface.

These are observed interatomic contacts in an experimental structure, not a docking score. The mapped positions place the epitope in the HER2 extracellular domain.

Other experimental complexes converged on an overlapping epitope:

| PDB | Method / resolution | Buried surface area | HER2 epitope Jaccard vs `1N8Z` | Qualification |
|---|---|---:|---:|---|
| `6OGE` | Cryo-EM, 4.36 Å | 1,631 Å² | 0.667 | Trastuzumab plus pertuzumab on HER2 |
| `8PWH` | Cryo-EM, 3.17 Å | 1,610 Å² | 0.591 | Trastuzumab plus pertuzumab on HER2 |
| `7MN8` | Cryo-EM, 3.45 Å | 1,582 Å² | 0.789 | HER2–HER3 heterodimer context; HER2 carries an MBP fusion tag |
| `6BGT` | X-ray, 2.70 Å | 1,888 Å² | 0.842 | Engineered Herceptin Fab mutant, useful as an engineered-interface comparison rather than an unmodified wild-type replicate |

The strongest unmodified evidence is therefore the high-resolution `1N8Z` X-ray complex, supported by the wild-type trastuzumab chains in `6OGE` and `8PWH`. The contact table is in `analysis/results/pdb_interface_contacts.csv`; structure quality and interface summaries are in `analysis/results/pdb_interface_summary.json`.

### Antitumour effect attributable to engagement: unresolved

The structural data establish that trastuzumab can bind HER2. They do **not** measure binding affinity, binding to native cell-surface HER2, receptor occupancy after treatment, or a growth phenotype. A physical complex can be real while the mechanism of any antitumour effect remains untested.

I searched the downloaded PRISM 20Q2 treatment metadata and found **no trastuzumab treatment** (`trastuzumab_present: false`). Consequently, the PRISM results cannot be used as trastuzumab efficacy or engagement evidence. Lapatinib is a small-molecule HER2/EGFR-pathway inhibitor and is not a substitute for trastuzumab. Likewise, HER2 CRISPR dependency shows that HER2 can be important to these cells, but it does not show that trastuzumab kills them through HER2 binding.

A candidate ArrayExpress RPPA SuperSeries, `E-GEOD-50109`, mentions trastuzumab in its treatment protocol. Its deposited per-antibody processed tables contain reporter identifiers and values but no biological-sample-to-treatment mapping, so I did not use them for a treatment contrast. Inferring sample identities from spot order would have been speculation.

**Strength assessment for Link 2:** direct binding is a **direct experimental measurement** with independent structural convergence. The broader claim that trastuzumab's antitumour effect is attributable to that binding remains **weak/unestablished** in this analysis.

## What observation is missing

The decisive missing experiment is a controlled trastuzumab engagement perturbation with both target-occupancy and growth readouts. The cleanest design would compare, in the same HER2-high breast-cancer models:

1. binding-competent trastuzumab;
2. a binding-deficient trastuzumab or a matched non-binding antibody control;
3. HER2 knockout or an epitope-interface mutant, with wild-type HER2 rescue;
4. direct cell-surface binding/occupancy measurement plus clonogenic or longitudinal viability;
5. HER2-low models and independent antibodies/guides as specificity controls.

A loss of growth inhibition when binding is abolished, restored by wild-type but not binding-interface-mutant HER2, would move the target–drug functional link from association/prediction to causal perturbation. Raw trastuzumab dose–response data across HER2-high and HER2-low models with appropriate controls would be useful supporting evidence, but by itself would still be weaker than a binding-loss experiment.

For Link 1, the corresponding missing causal observation is selective ERBB2 perturbation and wild-type versus mutant rescue in isogenic or patient-derived models, with co-amplified 17q12 genes separated or controlled.

## Reproducibility

The analyses can be rerun with:

```sh
python analysis/fetch_tcga.py
python analysis/fetch_phospho.py
python analysis/analyze_tcga.py
python analysis/analyze_project_score.py
python analysis/analyze_depmap.py
python analysis/analyze_prism.py
python analysis/analyze_structure.py
```

All scripts passed `python -m py_compile analysis/*.py`. Figures are under `analysis/figures/`. The report intentionally stops at the evidence level reached: strong disease–target association and perturbation support, strong direct trastuzumab–HER2 binding, and an explicit gap in drug-specific causal antitumour attribution.
