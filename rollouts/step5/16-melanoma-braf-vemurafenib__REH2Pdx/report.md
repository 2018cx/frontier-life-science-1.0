# BRAF V600E in cutaneous melanoma and vemurafenib target engagement

## Bottom line

The public raw data strongly support the first two pillars of the chain: **BRAF V600E is a recurrent, usually clonal, mutually exclusive alteration in cutaneous melanoma**, and **vemurafenib occupies a V600E BRAF kinase-domain complex at atomic resolution**. Controlled perturbation data show that BRAF/V600E-positive melanoma cells depend on BRAF and MEK1, and that vemurafenib produces the expected MAPK/feedback transcriptional response in V600E cells.

The chain is **not equally strong at every step**:

| Claim | Strongest evidence reached | Grade |
|---|---|---|
| BRAF V600E is associated with cutaneous melanoma | TCGA recurrence, clonality, mutual exclusivity, MAPK transcriptional association | **Strong association** |
| BRAF V600E creates MAPK-pathway dependence | DepMap CRISPR perturbation with essential/nonessential controls; BRAF V600E gain-of-function in primary melanocytes | **Moderate–strong controlled perturbation; not definitive V600E-specific causal proof** |
| Vemurafenib binds V600E BRAF | 2.45 Å co-crystal structure with ligand contacts | **Strong direct structural measurement of occupancy** |
| Vemurafenib is selective for V600E over wild-type BRAF | No direct WT-versus-V600E affinity or matched cellular dose-response dataset was obtained | **Not established from the analyzed data** |
| Vemurafenib binding explains initial tumour response | Dependency plus on-target transcriptional perturbation is mechanistically convergent | **Moderate mechanistic support; clinical response causation not directly tested** |

No prohibited conclusion source was used. In particular, the analysis did not use the backing publication or its abstract/DOI, PubMed/Europe PMC, Open Targets, DrugBank, DGIdB, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, Wikipedia, or a precomputed answer set. The PDB chemical-component record was used only for ligand identity; specifically, only its **PDB Reference Data** synonyms “Vemurafenib” and “PLX4032” were used, not DrugBank-provenance synonym rows.

## Data and processing

All reported numbers were produced by scripts under `/app/analysis/`; the principal outputs are listed below.

- **TCGA-SKCM Broad GDAC 2016 release:** raw RSEM counts, RPPA, clinical data, called MAFs, and raw-call allele counts. Tumor sample types `01` and `06` were retained; `06` is metastatic, not normal. BRAF V600E was called from `Protein_Change == p.V600E`; VAF was calculated from raw alternate/reference counts. RNA was size-factor normalized and converted to per-sample log2 CPM. RPPA and RNA associations used OLS with HC3 robust variance, adjustment for available covariates, and Benjamini–Hochberg FDR. Outputs: `analysis/tcga_results/`.
- **DepMap 24Q4 official Figshare release (article 27993248):** model metadata, somatic mutation MAF, Chronos `CRISPRGeneEffect`, raw Avana read counts, guide/sequence maps, and common-essential/nonessential controls. Melanoma was defined as Oncotree `SKCM` or `MEL`; the cutaneous-only `SKCM` stratum was analyzed separately. Raw Avana guides were normalized to their pDNA baseline, required baseline count ≥5 and at least three guides per gene, then summarized across guides and replicate sequences. Outputs: `analysis/depmap_results/`.
- **ArrayExpress perturbation data:** `E-GEOD-42872` (A375, vemurafenib 10 µM, 24 h, three paired DMSO/vemurafenib replicates); `E-GEOD-24862` (V600E M229/M238/M249 parental and resistant lines, PLX4032 1 µM, 6 h); `E-GEOD-20051` (five V600E lines, PLX4032 250/1000 nM, 8 h); `E-GEOD-46801` (primary melanocytes, empty-vector/uninfected/BRAF V600E lentivirus, three paired replicates); and `E-GEOD-13827` (a smaller, two-array-per-arm primary-melanocyte BRAF V600E perturbation). PLX4032 and vemurafenib identity is supported independently by the PDB chemical-component record. Processed RMA/GCRMA matrices were used; linear RMA values were log2-transformed, whereas the GCRMA values in `E-GEOD-46801` were already on a log2 scale. Full Ensembl BioMart platform mappings were used where available. Outputs: `analysis/microarray_results/`, `analysis/melanocyte46801_results/`, and `analysis/melanocyte_results/`.
- **Structural and sequence data:** RCSB PDB `3OG7`, its chemical-component record `032`, and UniProt `P15056` FASTA. Outputs: `analysis/structure_results/`.
- **Cell-line genotype verification:** raw CCLE 18q3 MAF calls confirm `p.V600E` in A375, MALME3M, SK-MEL-1, SK-MEL-5, SK-MEL-28, COLO829, and WM1552C. The M-line ArrayExpress SDRF explicitly annotates all six M229/M238/M249 parental/resistant lines as V600E. Output: `analysis/ccle_braf_v600_genotypes.tsv`.

For microarray transcriptional responses, a defined 12-gene MAPK/feedback signature was used: `DUSP4 DUSP5 DUSP6 SPRY2 SPRY4 ETV4 ETV5 CCND1 MYC PHLDA1 ERRFI1 TFAP2A`. The score is the mean signature log2 fold change minus the genome-wide median log2 fold change. Random gene-set permutations (10,000 draws) were used only as descriptive enrichment checks; they do not replace biological replication. Housekeeping genes (`ACTB GAPDH HPRT1 TBP`) were used as a global-shift control.

## Link 1 — disease to target

### Association: recurrent, clonal, mutually exclusive BRAF V600E

In 343 malignant TCGA-SKCM samples with mutation calls, 131 harbored BRAF V600E: **38.19% (Wilson 95% CI 33.21–43.44%)**. V600E represented **75.72% of BRAF missense mutations**. It was present in both primary and metastatic compartments: **27/67 primary tumours (40.30%)** and **104/276 metastatic tumours (37.68%)**.

Raw allele counts support clonality rather than low-level subclonal noise: median VAF was **0.4359** (IQR **0.3209–0.5665**), **88.28%** had VAF >0.2, and median raw depth was **83**.

BRAF V600E was strongly mutually exclusive with NRAS/KRAS hotspot mutation or NF1 loss-of-function. Only **1** tumour had both, versus **46.98** expected under independence; Fisher odds ratio **0.00567**, two-sided **p = 8.91×10⁻³³**. This is the pattern expected for alternative drivers converging on the same pathway, but mutual exclusivity alone is association, not causation.

RNA provided orthogonal pathway-association evidence. After adjustment for age, sex, specimen type, and log tumor mutation burden, V600E was associated with higher `DUSP6` (**+0.527 log2 CPM**, BH q **6.41×10⁻⁵**), `SPRY4` (**+0.843**, q **1.94×10⁻⁵**), and `ETV4` (**+0.496**, q **1.69×10⁻⁴**), and lower `MYC` (**−0.504**, q **4.31×10⁻⁴**). These findings are consistent with an active MAPK transcriptional program and feedback repression.

**Trace:** `analysis/tcga_results/summary.json`, `specimen_type_summary.tsv`, `braf_v600e_raw_allele_counts.tsv`, `mapk_gene_association_stats.tsv`, and `sample_groups.tsv`.

### Controlled perturbation: BRAF and MEK1 dependency

DepMap 24Q4 contained **128 melanoma models**, including **20 SKCM** models; **85** were V600E-positive, including **13 SKCM** models. Integrated Chronos data were available for **44 V600E** and **18 non-V600E** melanoma models.

Relative to all non-V600E models, V600E models had more negative BRAF and MAP2K1 gene effects, meaning greater dependency:

- **BRAF:** median difference **−0.9365** (bootstrap 95% CI **−1.1588 to −0.3479**), Mann–Whitney **p = 4.10×10⁻⁵**, BH q **2.44×10⁻⁴**. The HC3-adjusted effect was **−0.8913** (p **1.09×10⁻⁴**) after adjustment for age, sex, screen efficacy, and Oncotree code.
- **MAP2K1:** median difference **−0.3191** (95% CI **−0.4531 to −0.1466**), **p = 6.10×10⁻⁵**, BH q **2.44×10⁻⁴**. Adjusted effect **−0.3817** (p **4.78×10⁻⁵**).
- MAP2K2, MAPK1, and MAPK3 were not significantly different after adjustment.

Raw Avana counts independently reproduced the central signal. In V600E versus NRAS/KRAS-hotspot models, median guide log2 fold changes were **−1.5104 for BRAF** (BH q **1.23×10⁻⁵**) and **−0.5416 for MAP2K1** (q **0.00415**). Common-essential controls were strongly negative (median of gene medians **−0.8125** in V600E models), whereas nonessential controls were near zero (**+0.0198**). Median cross-replicate Spearman concordance across targeted genes was **0.8626**.

This is **perturbation with controls**, not merely association: CRISPR perturbation shows that BRAF and MEK1 are necessary for fitness in V600E-positive models. It does not by itself prove that V600E caused that dependence, because the comparison is across naturally occurring cell lines.

**Important cutaneous-specific limitation:** the combined DepMap melanoma pool includes non-cutaneous melanoma. In the `SKCM`-only stratum, only **8** models had integrated data, **4** with V600E. The BRAF V600E-minus-NRAS/KRAS difference was **−0.8615** but **p = 0.0571**; MAP2K1 showed no separation (**p = 1.0**). The raw Avana SKCM-only comparison was likewise underpowered. Thus, the strongest dependency evidence is melanoma-wide, not yet definitive for cutaneous melanoma specifically.

**Trace:** `analysis/depmap_results/summary.json`, `gene_effect_comparisons.tsv`, `avana_raw_guide_stats.tsv`, `avana_replicate_concordance.tsv`, `control_dynamic_range.tsv`, and `skcm_only_dependency_summary.tsv`.

### Gain-of-function perturbation in primary melanocytes

`E-GEOD-46801` provides a direct BRAF V600E perturbation in primary human melanocytes: three BRAF V600E lentivirus replicates, three empty-vector replicates, and three uninfected replicates. BRAF V600E versus empty vector induced a MAPK/feedback signature score of **+1.565** (random-set permutation p **0.00030**) and a senescence/stress signature score of **+1.713** (p **0.00140**). The empty-vector-versus-uninfected control showed no MAPK signature shift (**−0.0226**, p **0.704**).

Individual effects were directionally coherent: `DUSP6` **+2.399**, `SPRY4` **+3.773**, `MAP2K1` **+1.699**, `CDKN1A` **+1.088**, and `MYC` **−1.400**; each had at least one probe with genome-wide probe-level BH q <0.05. Housekeeping genes also shifted upward (**+0.532** centered score), so the response was not perfectly specific, but the MAPK and senescence shifts were much larger and replicated across all three pairs.

The smaller `E-GEOD-13827` experiment gave the same directional MAPK/feedback shift (**+0.461**) but had only two arrays per arm and no selected gene with genome-wide probe-level BH q <0.05; it is weak independent convergence, not a grade upgrade.

**Trace:** `analysis/melanocyte46801_results/summary.json`, `BRAF_vs_empty_vector_gene_effects.tsv`, `BRAF_vs_empty_vector_probe_effects.tsv`, and `analysis/melanocyte_results/summary.json`.

### Evidence against and remaining uncertainty

- Bulk TCGA RPPA did **not** show uniformly elevated MAPK phosphorylation in V600E tumors. V600E versus others had pMEK effect **+0.0192** (q **0.982**), pERK effect **−0.3795** (q **0.00107**), and p90RSK effect **−0.0074** (q **0.982**). The pERK result is contrary to a simple “V600E means high bulk pERK” model, although bulk RPPA can be influenced by feedback, tumor heterogeneity, and specimen handling.
- Other BRAF mutants were also strongly BRAF-dependent in DepMap; dependence is not unique to V600E.
- BRAF V600E expression in primary melanocytes induced a senescence program, not malignant transformation by itself. This is consistent with BRAF V600E being an initiating driver that requires cooperating events, but it argues against sufficiency.
- No isogenic BRAF-wild-type-to-V600E introduction followed by reversal/rescue was performed in a melanoma model. No matched cutaneous melanoma CRISPR dataset with adequate SKCM controls was obtained.

**Disease–target conclusion:** the best-supported interpretation is that BRAF V600E is a driver in cutaneous melanoma and creates MAPK-pathway dependence. The association evidence is strong; the perturbation evidence is supportive and controlled; the V600E-specific causal step remains incomplete without an isogenic gain/loss/rescue experiment in a cutaneous melanoma context.

## Link 2 — target to drug

### Direct structural measurement: vemurafenib bound to V600E BRAF

RCSB PDB `3OG7` is a **2.45 Å X-ray** structure of an engineered BRAF kinase-domain construct with vemurafenib/PLX4032. Ligand `032` has formula **C23H18ClF2N3O3S** and **33 heavy atoms** in the coordinates, matching the chemical-component formula. The PDB Reference Data synonyms are “Vemurafenib” and “PLX4032.” UniProt `P15056` is 766 amino acids long and has valine at canonical position 600, confirming the wild-type reference for V600E.

The PDB `SEQADV` records annotate glutamate at construct residue 600 in both chains. Chain B has ordered **GLU600**; the ligand-bearing chain A does not have ordered residue 600. Therefore, the structure directly establishes vemurafenib occupancy in a V600E construct, but it does not visualize a direct V600E-side-chain–drug contact.

From the ligand-bearing chain, there were **81 protein–ligand heavy-atom contacts ≤4.0 Å** across **16 residues**, and **6 candidate N/O contacts ≤3.5 Å**. The closest candidate was ligand O29 to Gly596 backbone N at **2.586 Å**; other short candidates included N27–Asp594 N (**2.720 Å**) and N14–Gln530 O (**2.946 Å**). These are distance-based candidate hydrogen bonds, not a full donor/acceptor/geometry proof.

After aligning chain B to chain A (Cα RMSD **1.430 Å**), the closest chain-B Glu600 atom was **11.65 Å** from the ligand. Thus, the resolved structure does not support a direct V600E–vemurafenib contact; a conformational or indirect mechanism is more consistent with the resolved pose, although unresolved residue 600 prevents definitive exclusion of direct contact. The structure measures a bound pose, not affinity, kinetics, or WT selectivity.

An RCSB vemurafenib text search returned six entries inspected: `3OG7` (V600E BRAF), `4RZV` (BRAF R509H), `5HES` (ZAK), and three V600E BRAF structures with chemically linked vemurafenib inhibitors. None was a wild-type BRAF–vemurafenib structure.

**Trace:** `analysis/structure_results/summary.json`, `ligand_protein_contacts_le4A.tsv`, `contacting_residues.tsv`, and `candidate_hbond_contacts_le3p5A.tsv`.

### Controlled cellular perturbation: expected MAPK/feedback response

In A375 cells, three paired DMSO/vemurafenib replicates gave MAPK/feedback signature scores of **−2.352, −2.343, and −2.372** (mean **−2.356**, SD **0.0148**, paired t-test p **1.31×10⁻⁵**). The housekeeping centered score was **−0.298**, smaller than the MAPK signature shift. Several signature genes changed strongly with genome-wide gene-level BH q <0.05: `DUSP6` **−4.213** (q **0.0304**), `SPRY2` **−3.802** (q **0.0304**), `CCND1` **−2.488** (q **0.0375**), `ETV4` **−3.843** (q **0.0414**), and `ETV5` **−4.079** (q **0.0448**).

Across five V600E lines in `E-GEOD-20051`, all seven PLX4032 conditions had negative MAPK/feedback scores. Mean scores were **−2.582 at 250 nM** and **−3.194 at 1000 nM**. This supports a reproducible on-target transcriptional response in V600E cells, but it is not a direct binding assay and does not include a matched wild-type BRAF cellular dose-response.

The resistant-line dataset was mixed rather than uniformly resistant at the transcriptional level. Parental M lines had mean centered score **−1.757**, resistant lines **−0.975**, and the paired resistant-minus-parental difference was **+0.782**, but Wilcoxon **p = 0.500** with only three pairs. M229_R5 remained strongly responsive (**−1.977**, versus **−1.811** in M229 parental), whereas M249_R4 was attenuated (**−0.150**, versus **−2.001**). Therefore, these data do not support a simple claim that all resistant lines have lost the MAPK transcriptional response.

The inspected GDSC fitted release contained **295** drugs and **zero** vemurafenib/PLX4032-name matches; it contained PLX-4720, which was not relabeled or used as vemurafenib.

**Trace:** `analysis/microarray_results/summary.json`, `A375_pair_signature_scores.tsv`, `A375_vemurafenib_gene_effects.tsv`, `Mline_signature_scores.tsv`, `five_line_dose_signature_scores.tsv`, and `analysis/gdsc_drug_inventory.tsv`.

### Selectivity, response, and what is missing

The analyzed data establish **V600E-bound vemurafenib structure** and **cellular target-engagement-compatible transcriptional perturbation**. They do not establish the following:

1. **Biochemical WT selectivity:** no direct wild-type BRAF versus V600E BRAF vemurafenib Kd, Ki, IC50, or residence-time dataset was obtained. A matched biochemical assay with purified domains, identical ATP conditions, and dose-response replicates would close this gap.
2. **Matched cellular selectivity:** no isogenic BRAF-WT versus BRAF-V600E melanoma vemurafenib dose-response with viability and pMEK/pERK readouts was obtained. That experiment would separate mutation-selective target engagement from lineage-specific dependency.
3. **Direct V600E-side-chain engagement:** residue 600 is unresolved in the ligand-bearing chain. A higher-resolution V600E-bound structure or a structure with an engineered ordered residue 600 would be needed to test direct contact; current evidence instead suggests an indirect/conformatorial mechanism.
4. **Initial clinical tumour response:** no raw pre/post-treatment imaging, RECIST, ctDNA, or serial tumor pERK dataset linked to vemurafenib exposure was analyzed. Such data, with baseline BRAF genotyping and on-treatment target-engagement measurements, would be needed to promote the response explanation from mechanistic convergence to direct clinical causal evidence.

**Target–drug conclusion:** vemurafenib binding to V600E BRAF is directly supported at the structural level. Selectivity over wild-type BRAF remains unmeasured in this analysis. The initial-response mechanism is plausible and supported by independent dependency and transcriptional-perturbation evidence, but it is not directly proven clinically by the data used here.

## Provenance and reproducibility

- Scripts: `analysis/tcga_analysis.py`, `analysis/depmap_analysis.py`, `analysis/microarray_analysis.py`, `analysis/melanocyte_braf46801_analysis.py`, `analysis/melanocyte_braf_analysis.py`, and `analysis/structure_analysis.py`.
- All five used Broad GDAC archives matched their published MD5 checksums: `analysis/tcga_archive_checksums.tsv`.
- All 14 downloaded DepMap files matched the official Figshare `computed_md5`: `analysis/depmap_checksums.tsv`.
- Key local checksums include `3OG7.pdb` MD5 `84dc28b453dcba007fef4ad50c680fdf` and UniProt `P15056` FASTA MD5 `aea96f3a7b2eb35b20ae3f564bc04278`.

## Overall conclusion

The full chain is **supported but graded**. BRAF V600E is a recurrent, clonal, mutually exclusive cutaneous melanoma alteration with a MAPK-associated transcriptional program. BRAF and MEK1 dependency in V600E-positive models, plus BRAF V600E gain-of-function in primary melanocytes, provides controlled perturbation support for MAPK dependence. Vemurafenib directly occupies a V600E BRAF kinase-domain structure and produces the expected MAPK/feedback response in V600E cells. However, WT selectivity, direct V600E-side-chain contact, cutaneous-specific CRISPR causality, and clinical response causation remain unproven by the analyzed public raw data.
