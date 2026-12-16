# ERBB2 (HER2) in HER2-overexpressing breast cancer and trastuzumab engagement

## Executive conclusion

The chain is supported, but the links have different evidential strengths.

| Link | Best result from my analysis | Strength | Main limitation |
|---|---|---|---|
| ERBB2 amplification → HER2 overexpression | In 1,093 TCGA-BRCA primary tumours, ERBB2 copy-number signal and ERBB2 RNA were strongly coupled (Spearman ρ = 0.667, p = 9.6 × 10^-142; Pearson r = 0.826). In 876 tumours with RPPA, copy number also tracked total HER2 and HER2 pY1248 protein (ρ = 0.562 and 0.523). | Strong association, with RNA and protein convergence | Observational tumour data; copy-number and expression are not a causal intervention |
| HER2 overexpression → growth dependence | In 45 DepMap breast models with matched CN, expression and CRISPR data, higher ERBB2 CN predicted more negative ERBB2 knockout effects (ρ = −0.744, p = 4.6 × 10^-9). An independent Sanger Project Score set (25 breast lines) gave ρ = −0.525 (p = 0.0070). | Perturbation with controls; strong for cell-line fitness, context-dependent in tumours | CRISPR knockout is not trastuzumab treatment; some amplified lines are not dependent |
| Trastuzumab → HER2 physical engagement | Six independent X-ray/cryo-EM structures contain a trastuzumab Fab and HER2 ECD. At a 4 Å heavy-atom cutoff, each has 26–37 residue-pair contacts, 69–123 atom-pair contacts, a minimum distance of 2.42–3.02 Å, and 1,457–1,843 Å² of buried surface. Nine HER2 UniProt positions are contacted in all six structures. | Direct structural measurement; strong | Coordinates establish geometry, not affinity, kinetics, or full-length membrane context |
| Engagement → antitumour response | In SKBR3 cells (8 replicates/group), Herceptin reduced a 10-gene cell-cycle score by 0.310 log2 units (p = 4.2 × 10^-11); a biosimilar reduced it by 0.317 (p = 3.4 × 10^-11). The two products shared 5,253 significant genes, with 100% direction concordance and no FDR-significant direct difference. | Perturbation with controls plus independent product convergence; moderate-to-strong | The strongest dataset has no isotype/Fc-silent control, no direct cell-count/viability endpoint, and no matched HER2-negative control |

My overall judgment is that ERBB2 amplification/overexpression defines a biologically coherent breast-cancer subset, and that ERBB2 is a genuine fitness dependency in many HER2-high models. Trastuzumab binding to HER2 is directly established by multiple coordinate structures. The transcriptomic and cell-cycle responses are consistent with target engagement, but the public data I analysed do not isolate binding from Fc/immune effects or prove that binding alone accounts for tumour regression. That last attribution remains a convergent, not a single-experiment, causal claim.

## Data sources and processing

I used primary public resources and recomputed all reported statistics. I did not use a predictive model, docking, or a precomputed target–drug answer set.

| Resource | Data used | Processing |
|---|---|---|
| GDC/TCGA-BRCA, Data Release 46.0 | Primary-tumour STAR RNA-seq files, DNAcopy segment files, and RPPA protein files | Files were selected by project, data type, workflow, and `Primary Tumor` sample type. RNA and RPPA technical/aliquot files were collapsed to one value per case. |
| DepMap Public 23Q2 | `CRISPRGeneEffect.csv`, `CRISPRGeneDependency.csv`, `OmicsCNGene.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv` | Model-level Chronos gene effects and inferred dependency probabilities were matched to CN, expression, and breast lineage. The release README documents copy-number correction and scaling of common essentials to −1 and non-essentials to 0. |
| Sanger Project Score (CERES) | `gene_effect.csv`, `gene_dependency.csv`, `copy_number.csv`, and model metadata | ERBB2 segment signal was calculated over the GRCh38 ERBB2 locus; gene effects were matched to breast models. This is an independent CRISPR screen and processing pipeline. |
| GEO | GSE284388, GSE89216, GSE38415, GSE114082, GSE76360, GSE121787, GSE55005, and GSE163490 | GEO metadata was used for sample design (cell line, treatment, time point, replicate structure). All effects were calculated from the downloaded count, intensity, or normalized-expression data. |
| PDB/RCSB and SAbDab2 | 1N8Z, 6BGT, 6OGE, 7MN8, 8PWH, 8Q6J | SAbDab2 was used to identify antibody heavy/light and HER2 chains. Contact, burial, sequence-alignment, and antibody-control calculations were then performed from coordinates. |
| UniProt P04626 | ERBB2 sequence and topology | Used to verify the HER2 identity of the structural chains and to map contact residues to UniProt positions. |

The ERBB2 locus was represented by a 40-kb GRCh38 window on chromosome 17 (39.688–39.728 Mb). For GDC DNAcopy segment files, the length-weighted mean `Segment_Mean` over that window was used; this is the segment log2-ratio signal in the GDC DNAcopy files. For Sanger segments, the same coordinate window was used. I treated the supplied `Segment_Mean` as a relative copy-number signal (the file is centred near 1 and is not directly comparable to the GDC log2 segment means); thresholds are therefore not interchangeable between resources.

The DepMap 23Q2 files were retrieved from the public release manifest (Figshare file IDs 40448555, 40448549, 40448840, 40449128, and 40448834 for the main matrices/model table). The Sanger Project Score files were retrieved from the public manifest (file IDs 16623881, 16623884, and 16623893 for gene effect, dependency, and copy number). For TCGA RNA, I used `log2(TPM + 1)` and collapsed the 11 cases with multiple RNA files by the mean. For TCGA copy number, I collapsed the 8 cases with multiple segment files by the overlap-weighted segment signal. For RPPA, I collapsed duplicate case files by the mean. The case-level merged RNA/CN table contains 1,093 tumours; the RPPA merge contains 876.

For DepMap, `OmicsCNGene` is documented in the 23Q2 README as `log2(CN ratio + 1)`. The primary threshold was therefore ≥ 1.5 on that transformed scale, with 1.0, 2.0, and 2.5 as sensitivity thresholds. For Sanger, the primary relative CN-signal threshold was ≥ 1.5, with 2, 3, and 5 as sensitivity thresholds. These are analysis strata, not clinical diagnostic cutoffs.

## 1. Disease → target: ERBB2 amplification, overexpression, and dependence

### 1.1 TCGA-BRCA: amplification is coupled to RNA and protein overexpression

The case-level TCGA analysis is in [tcga_brca_erbb2_case_level.tsv](/app/analysis/tcga_brca_erbb2_case_level.tsv), with calculations in [analyze_tcga.py](/app/analysis/analyze_tcga.py) and output in [tcga_stats.txt](/app/analysis/tcga_stats.txt).

Across 1,093 primary tumours with both RNA and copy-number data:

- ERBB2 segment signal and `log2(TPM + 1)` were correlated at Spearman ρ = 0.667 (p = 9.6 × 10^-142) and Pearson r = 0.826 (p = 1.5 × 10^-273).
- A linear fit gave a slope of 1.668 log2-expression units per segment-mean unit, with R² = 0.682.
- Using a segment-mean threshold of 1.0, 114/1,093 tumours (10.4%) were in the high-CN group. Their median ERBB2 TPM was 1,597.6 versus 110.1 in the remaining tumours (Mann–Whitney p = 1.1 × 10^-65).
- The high-CN group was strongly enriched for the top expression quartile: 112 of 114 high-CN tumours were in the top quartile, versus 2 of 979 remaining tumours; the 2 × 2 odds ratio was 282.4 (p = 4.0 × 10^-15).
- The result was not dependent on one cutoff. At thresholds 0.5, 1.5, and 2.0, the high-CN groups contained 156, 98, and 76 tumours, respectively, and all showed large expression separation (all Mann–Whitney p values < 10^-46).

The RPPA analysis is in [tcga_brca_erbb2_rppa_merged.tsv](/app/analysis/tcga_brca_erbb2_rppa_merged.tsv), with calculations in [analyze_tcga_rppa.py](/app/analysis/analyze_tcga_rppa.py) and output in [tcga_rppa_stats.txt](/app/analysis/tcga_rppa_stats.txt).

Among 876 tumours with matched RPPA and copy-number data:

- Total HER2 protein signal correlated with ERBB2 CN at Spearman ρ = 0.562 (p = 4.5 × 10^-74).
- HER2 pY1248 signal correlated with CN at ρ = 0.523 (p = 1.3 × 10^-62).
- In the CN ≥ 1.0 group (n = 93), median total HER2 RPPA signal was 2.519 versus 0.021 in the remaining tumours (p = 5.9 × 10^-45); median HER2 pY1248 was 1.814 versus 0.138 (p = 2.5 × 10^-46).

This is strong evidence that amplification is accompanied by overexpression at both RNA and protein levels. It is not evidence that every amplified tumour has uniformly activated downstream signalling. For example, AKT pS473 was not higher in the CN-high group (median −0.339 versus −0.276; p = 0.739). That is an important qualification: receptor abundance and receptor phosphorylation are clear, but downstream pathway activity is heterogeneous.

The TCGA result is an association in human tumours. It does not by itself establish that HER2 is the growth driver, and it does not establish that amplification is sufficient in every tumour.

### 1.2 DepMap CRISPR: ERBB2 is a fitness dependency in HER2-high breast models

The DepMap analysis is in [depmap_breast_erbb2_complete.tsv](/app/analysis/depmap_breast_erbb2_complete.tsv), with calculations in [analyze_depmap_stats.py](/app/analysis/analyze_depmap_stats.py) and output in [depmap_stats.txt](/app/analysis/depmap_stats.txt). These are processed screen-derived gene-level scores rather than raw guide counts; the release README documents the Chronos, copy-number correction, and scaling steps.

There were 92 breast models in the 23Q2 model table. Forty-five had complete matched CRISPR effect, dependency probability, CN, and expression data.

Across those 45 models:

- ERBB2 CN (`log2(CN ratio + 1)`) and CRISPR gene effect were correlated at Spearman ρ = −0.744 (p = 4.6 × 10^-9). More negative values indicate stronger depletion after ERBB2 knockout.
- ERBB2 expression and gene effect were correlated at ρ = −0.719 (p = 2.7 × 10^-8).
- CN and inferred dependency probability were correlated at ρ = 0.753 (p = 2.4 × 10^-9); expression and dependency probability were correlated at ρ = 0.724 (p = 1.9 × 10^-8).

Using CN ≥ 1.5 on the DepMap transformed scale as the primary stratum:

- There were 11 high-CN and 34 lower-CN breast models.
- Median ERBB2 gene effect was −1.760 in the high-CN group versus −0.239 in the lower-CN group (Mann–Whitney p = 4.6 × 10^-6).
- Median dependency probability was 0.999 versus 0.167 (p = 3.5 × 10^-6).
- Ten of 11 high-CN models had dependency probability ≥ 0.5, compared with 1 of 34 lower-CN models; the odds ratio was 58.0 (p = 4.4 × 10^-4).

The result persisted at CN ≥ 2.0 on the same transformed scale (9 high versus 36 lower; median effect −1.760 versus −0.246, p = 6.7 × 10^-5; median dependency 0.999 versus 0.173, p = 5.6 × 10^-5).

The effect was also specific relative to the rest of the screened cell-line collection. Comparing the 11 breast CN-high models with 974 non-breast models with complete data, median ERBB2 effect was −1.760 versus −0.286 (p = 5.4 × 10^-7), and median dependency probability was 0.999 versus 0.200 (p = 4.9 × 10^-7).

The same model used for the strongest trastuzumab perturbation dataset is informative: SK-BR-3 had DepMap ERBB2 CN = 3.512 on the DepMap `log2(CN ratio + 1)` scale, expression = 10.845 log2 TPM, gene effect = −1.760, and dependency probability = 0.9988. This links the structural and drug-perturbation experiments to a model that is independently amplified, overexpressed, and genetically dependent on ERBB2.

### 1.3 Independent Sanger CRISPR convergence and exceptions

The Sanger analysis is in [sanger_breast_erbb2_complete.tsv](/app/analysis/sanger_breast_erbb2_complete.tsv), with calculations in [analyze_sanger_stats.py](/app/analysis/analyze_sanger_stats.py) and output in [sanger_stats.txt](/app/analysis/sanger_stats.txt).

The Sanger Project Score data contained 25 breast models with ERBB2 copy-number and gene-effect values.

- Sanger ERBB2 CN ratio and gene effect were correlated at Spearman ρ = −0.525 (p = 0.0070).
- CN ratio and dependency probability were correlated at ρ = 0.548 (p = 0.0046).
- At CN ratio ≥ 1.5 (7 high versus 18 lower), median gene effect was −1.079 versus −0.137 (p = 0.0245), and median dependency probability was 0.845 versus 0.076 (p = 0.0205).
- Five of 7 high-CN models had dependency probability ≥ 0.5, compared with 0 of 18 lower-CN models; the odds ratio was 90.0 (p = 0.0067).

The two CRISPR resources were not identical: DepMap 23Q2 uses an integrated Achilles/Project Score Chronos pipeline, while the Sanger file is a CERES-processed Project Score dataset. Nevertheless, 23 breast models overlapped. Their ERBB2 gene effects correlated at Pearson r = 0.947 (p = 7.6 × 10^-12), and dependency probabilities correlated at r = 0.833 (p = 7.9 × 10^-7). This is independent convergence rather than a re-analysis of one screen.

The exceptions matter. In Sanger, HCC1954 had an ERBB2 CN ratio of 54.1 but gene effect −0.084 and dependency probability 0.061; JIMT-1 had CN ratio 7.20 but gene effect +0.036 and dependency probability 0.026. In DepMap, HCC1954 had CN 5.880 and expression 11.899 but a more moderate effect of −0.638 and dependency probability 0.690; JIMT-1 had CN 3.023 but effect −0.299 and dependency probability 0.237. Thus, amplification and overexpression are strong markers of dependence, not a universal sufficiency rule. PIK3CA/other pathway context and assay differences are plausible explanations, but I did not test a causal modifier model here.

### 1.4 Disease-target conclusion

The disease-target link is strong at two levels:

1. **Association:** ERBB2 copy number is tightly coupled to ERBB2 RNA, total HER2 protein, and HER2 phosphorylation in TCGA.
2. **Perturbation:** ERBB2 knockout produces stronger fitness loss in HER2-high breast models in two independent CRISPR resources.

The first is observational. The second is causal for fitness in the screened cell-line models, but it does not establish that all human HER2-amplified tumours require HER2, nor does it prove that the same dependency is the sole mechanism of trastuzumab response. I did not directly perturb HER2 signalling with a ligand or kinase inhibitor in the dependency datasets; the evidence there is receptor abundance plus genetic fitness.

## 2. Target → drug: trastuzumab engagement and functional response

### 2.1 Direct physical engagement from six coordinate structures

The structural calculations are in [analyze_structures.py](/app/analysis/analyze_structures.py), with outputs [structure_interface_summary.tsv](/app/analysis/structure_interface_summary.tsv), [structure_contacts_all_cutoffs.tsv](/app/analysis/structure_contacts_all_cutoffs.tsv), and [structure_stats.txt](/app/analysis/structure_stats.txt).

I analysed six structures containing a trastuzumab Fab and HER2 extracellular-domain material:

| PDB | Method | Resolution (Å) | Antibody chains | HER2 chain |
|---|---|---:|---|---|
| 1N8Z | X-ray diffraction | 2.52 | A/B | C |
| 6BGT | X-ray diffraction | 2.70 | A/B | C |
| 6OGE | cryo-EM | 4.36 | D/E | A |
| 7MN8 | cryo-EM | 3.45 | C/D | B |
| 8PWH | cryo-EM | 3.17 | A/B | E |
| 8Q6J | cryo-EM | 3.30 | A/B | E |

Chain assignments came from SAbDab2 records saved in [sabdab_structure_metadata.json](/app/analysis/sabdab_structure_metadata.json). For multi-protein structures, only the trastuzumab chains and the HER2 chain were included in the interface calculation; HER3, NRG1, pertuzumab, and other chains were excluded. I then verified the target identity from coordinates: the HER2 chains aligned to UniProt P04626 with 100% identity in five structures (581/581, 589/589, 619/619, 624/624, and 624/624 aligned residues); 7MN8 had 578/579 identities because one N-terminal residue was absent. The aligned HER2 spans were within the UniProt extracellular topology (positions 23–652). The antibody heavy/light sequences were identical to 1N8Z in 6OGE, 7MN8, 8PWH, and 8Q6J; 6BGT was 99.5% identical, consistent with an engineered mutant.

For the interface calculation I removed non-protein atoms, used all heavy atoms, and called a contact when any antibody–HER2 atom pair was within 4 Å. A 5 Å calculation was used as a sensitivity analysis. Buried surface was calculated with Shrake–Rupley as `SASA(antibody) + SASA(HER2) − SASA(complex)`.

At 4 Å:

- Atom-pair contacts ranged from 69 to 123.
- Residue-pair contacts ranged from 26 to 37.
- Antibody contact residues ranged from 14 to 21.
- HER2 contact residues ranged from 14 to 18.
- Minimum antibody–HER2 atom distances ranged from 2.42 to 3.02 Å.
- Buried surface ranged from 1,457 to 1,843 Å².

The contact geometry is reproducible across methods. The buried-surface values are coordinate-derived estimates and can be affected by missing atoms or construct boundaries. At 4 Å, nine HER2 UniProt positions were contacted in all six structures: 580, 582, 583, 592, 593, 594, 595, 615, and 624. At 5 Å, the shared core expanded to 12 positions: 579, 580, 582, 583, 592, 593, 594, 595, 615, 622, 624, and 625. The 4 Å and 5 Å contact sets are in [structure_contacts_all_cutoffs.tsv](/app/analysis/structure_contacts_all_cutoffs.tsv).

A same-structure antibody control strengthens the specificity of the result. In 6OGE, 8PWH, and 8Q6J, pertuzumab also binds HER2 (19–21 HER2 contact residues versus 14–17 for trastuzumab in these structures), but its HER2 contact residues have zero overlap with the trastuzumab contact residues at 4 Å at the PDB residue-number level. The control calculation is in [analyze_structural_controls.py](/app/analysis/analyze_structural_controls.py) and [structural_controls.txt](/app/analysis/structural_controls.txt). This shows that the repeated trastuzumab interface is not simply any antibody touching the HER2 ECD.

These structures establish direct physical engagement. They do not measure a dissociation constant, association kinetics, or binding in a full-length membrane receptor. I did not use docking or a predicted binding score as evidence.

### 2.2 SKBR3 perturbation with eight replicates and an independent biosimilar

GSE284388 contains 24 SKBR3 RNA-seq samples: 8 untreated controls, 8 Herceptin-treated samples, and 8 samples treated with the proposed trastuzumab biosimilar ApoTras. The GEO sample metadata specifies 4 µg/mL antibody and RNA collection on day 7. The supplementary file contains RSEM expected counts. I rounded counts to integers for DESeq2 and used a `~ group` design. The supplied spreadsheet contained 14 Excel date-mangled gene symbols; none of the selected genes or the main treatment contrasts depended on those symbols. The analysis is in [analyze_gse284388_deseq.py](/app/analysis/analyze_gse284388_deseq.py), with results in [gse284388_deseq2_results.tsv](/app/analysis/gse284388_deseq2_results.tsv), [gse284388_deseq_stats.txt](/app/analysis/gse284388_deseq_stats.txt), and [gse284388_cellcycle_score.tsv](/app/analysis/gse284388_cellcycle_score.tsv).

The SKBR3 model is strongly HER2-positive in the raw data: mean ERBB2 expected count was 46,665 across the 24 samples ([gse284388_erbb2_counts.tsv](/app/analysis/gse284388_erbb2_counts.tsv)). This is consistent with the independent DepMap SKBR3 CN/expression/dependency values above.

DESeq2 results:

- Herceptin versus control: 5,988 of 20,263 tested genes had BH-adjusted p < 0.05.
- Biosimilar versus control: 6,162 genes had adjusted p < 0.05.
- Herceptin versus biosimilar: 0 genes had adjusted p < 0.05; only 3 reached adjusted p < 0.1.
- The two treatment sets shared 5,253 significant genes (Jaccard = 0.762). Among those shared genes, 100% had the same direction of effect, and the log2 fold changes correlated at r = 0.985. The absence of FDR-significant direct differences is supportive convergence, not a formal equivalence test.
- Across all genes, the DESeq2 log2 fold changes were less similar (Pearson r = 0.640, Spearman ρ = 0.661), which is a useful caution against over-interpreting global correlations dominated by low-count genes.

Selected Herceptin-versus-control genes from DESeq2 were:

| Gene | log2 fold change | adjusted p |
|---|---:|---:|
| ERBB3 | +0.433 | 1.6 × 10^-48 |
| EGFR | +0.406 | 9.8 × 10^-19 |
| ERBB2 | +0.112 | 1.5 × 10^-6 |
| BIRC5 | −0.467 | 3.9 × 10^-46 |
| CDK1 | −0.592 | 8.4 × 10^-35 |
| E2F1 | −0.462 | 2.6 × 10^-20 |
| CCNB1 | −0.268 | 5.8 × 10^-14 |
| PCNA | −0.221 | 6.3 × 10^-12 |
| AKT1 | −0.184 | 1.4 × 10^-9 |
| CCNE2 | −0.506 | 6.7 × 10^-8 |

The receptor transcripts increased while multiple cell-cycle genes decreased. That pattern is compatible with receptor-feedback transcription and cell-cycle suppression; it is not, by itself, a direct measurement of receptor phosphorylation or cell death.

As a transparent functional summary, I averaged `log2(CPM + 1)` over a fixed 10-gene cell-cycle panel defined in the analysis script (MKI67, PCNA, CCNB1, CCNE2, CDK1, TOP2A, BIRC5, MCM2, MCM6, E2F1). The score was:

- Herceptin versus control: −0.310 log2 units, Welch p = 4.2 × 10^-11.
- Biosimilar versus control: −0.317, p = 3.4 × 10^-11.
- Herceptin versus biosimilar: +0.0068, p = 0.679.

The score is a transcriptomic proxy, not a direct cell-count or viability endpoint. The series metadata says the experiment was designed to evaluate proliferation and viability, but the public supplementary file contains RNA counts rather than raw cell counts.

### 2.3 Additional perturbation evidence and specificity controls

**GSE89216, BT474 sensitive versus resistant cells.** This dataset has two replicates per state and treatment. I mapped Affymetrix transcript-cluster IDs to Entrez genes using the Bioconductor `hugene20sttranscriptcluster.db` SQLite annotation and then to the selected gene symbols; the GEO processing field identifies the values as RMA-normalized. The analysis is in [analyze_gse89216.py](/app/analysis/analyze_gse89216.py), [gse89216_stats.txt](/app/analysis/gse89216_stats.txt), and [gse89216_cellcycle_stats.tsv](/app/analysis/gse89216_cellcycle_stats.tsv). The 10-gene cell-cycle score changed by −0.788 in the sensitive state and −0.299 in the resistant state; the difference-in-differences was −0.489. Individual effects were larger in sensitive cells for CCNE2 (−1.051 versus −0.364), PCNA (−0.775 versus −0.332), MKI67 (−0.635 versus −0.114), CDK1 (−0.807 versus −0.374), and E2F1 (−0.911 versus −0.439). With only two replicates per group, the exact two-sided permutation p value cannot be below 0.333, so these are effect sizes, not strong inferential tests.

**GSE38415, HER2-positive versus HER2-negative cell lines.** This miRNA array has one sample per cell-line/condition, so it is also descriptive; the GEO processing field states that the supplied values are log2-transformed and median-centred. The GEO design treats SKBR3 and BT474 as HER2-positive and MCF7 and MDA-MB-231 as HER2-negative; this separation is also consistent with the DepMap CN/expression values available for SKBR3, MCF7, and MDA-MB-231. For miR-26a, the treatment effects were +0.902 (BT474), +0.688 (SKBR3), −0.297 (MCF7), and −0.340 (MDA-MB-231), giving a HER2-positive minus HER2-negative difference-in-differences of +1.114. For miR-30b, the effects were +0.747, −0.023, −0.018, and +0.142, respectively, giving a difference-in-differences of +0.300. The calculations are in [analyze_gse38415.py](/app/analysis/analyze_gse38415.py), [gse38415_stats.txt](/app/analysis/gse38415_stats.txt), and [gse38415_selected_cell_effects.tsv](/app/analysis/gse38415_selected_cell_effects.tsv). This is a useful specificity pattern, but the absence of replicates prevents a strong statistical claim.

**GSE55005, three HER2-positive lines.** This RNA-seq dataset has one untreated and one trastuzumab-treated sample for BT474, BTR50, and HCC1954. I transformed the supplied normalized values as `log2(value + 1)` before calculating treatment differences. The 10-gene cell-cycle panel changed by −0.660 in BT474, −0.752 in BTR50, and +0.207 in HCC1954. The results are in [analyze_gse55005.py](/app/analysis/analyze_gse55005.py), [gse55005_stats.txt](/app/analysis/gse55005_stats.txt), and [gse55005_cellcycle_score.tsv](/app/analysis/gse55005_cellcycle_score.tsv). The direction is consistent with a response in two models and a weaker/absent response in HCC1954, but there are no replicates.

**GSE163490, four HER2-positive lines.** I also tested the 530-miRNA array with three replicates per condition. None of the four Herceptin-versus-control contrasts had a miRNA at BH-adjusted p < 0.05. This dataset therefore did not add strong independent support; it is a useful negative result rather than evidence against binding.

### 2.4 Human biopsies and PDX: in vivo perturbation is supportive but not uniform

**GSE114082, 17 paired HER2-positive tumour biopsies.** The samples were collected before and after brief single-agent trastuzumab exposure. I mapped Illumina probes to symbols, log2-transformed the quantile-normalized intensities, and used paired tests. The analysis is in [analyze_gse114082.py](/app/analysis/analyze_gse114082.py) and [gse114082_stats.txt](/app/analysis/gse114082_stats.txt).

- ERBB2 mRNA decreased by 1.666 log2 units on average (paired t p = 7.5 × 10^-5; Wilcoxon p = 1.1 × 10^-4); 15 of 17 pairs decreased.
- ERBB3 decreased by 1.100 (paired t p = 0.0047; Wilcoxon p = 0.0056).
- CCNB1 decreased by 0.983 (paired t p = 0.0036; Wilcoxon p = 0.0067).
- MAPK1 decreased by 0.452 (paired t p = 0.022; Wilcoxon p = 0.023).
- At the probe level, 6,259 of 29,377 probes had BH-adjusted p < 0.05.

This is a real in vivo treatment perturbation, but it lacks a parallel untreated biopsy arm. Time, biopsy composition, and treatment can all contribute to the paired change.

**GSE76360, 50 paired HER2-positive tumour biopsies.** The larger paired cohort showed a smaller but still detectable ERBB2 decrease: mean −0.743 log2 units (paired t p = 0.0081; Wilcoxon p = 0.0218), with 62% of pairs decreasing. ERBB3 decreased by 0.211 (p = 0.0273). Only 14 of 44,810 probes reached BH-adjusted p < 0.05, so the global transcriptional effect was much weaker than in GSE114082. In an exploratory response-stratified analysis, the mean ERBB2 change was −2.206 in the 9 pCR patients, −0.445 in 33 objective responders, and −0.061 in 6 non-responders. These response groups are small and observational; they do not establish that the transcriptional change caused response. The analysis is in [analyze_gse76360.py](/app/analysis/analyze_gse76360.py) and [gse76360_stats.txt](/app/analysis/gse76360_stats.txt).

**GSE121787, trastuzumab-treated PDX.** This dataset has 12 samples: three control and three trastuzumab-treated samples in each of two tumour regions. I log2-transformed the processed Agilent signals before gene-level averaging. No gene-level treatment contrast survived BH correction at 0.05. The selected ERBB2 effects were −0.399 in stroma-poor and −0.852 in stroma-rich regions, with p = 0.41 and 0.19, respectively. This is a useful negative result: a short-term in vivo transcriptomic effect is not guaranteed, and region heterogeneity and n = 3 limit power. The model was selected for a trastuzumab-distribution experiment; I do not use the GEO series summary as evidence of HER2 status. The analysis is in [analyze_gse121787.py](/app/analysis/analyze_gse121787.py) and [gse121787_stats.txt](/app/analysis/gse121787_stats.txt).

### 2.5 Does the antitumour effect follow from HER2 engagement?

The evidence supports a target-mediated component, but does not fully isolate it.

Evidence for attribution:

1. Trastuzumab and a distinct biosimilar produce highly overlapping significant-gene sets and cell-cycle suppression in SKBR3, while the direct Herceptin-versus-biosimilar contrast has no FDR-significant genes.
2. The same SKBR3 model is independently ERBB2-amplified, highly ERBB2-expressed, and ERBB2-dependent in DepMap.
3. HER2-negative cell lines in GSE38415 do not show the same miR-26a response pattern as the HER2-positive lines.
4. Patient biopsies show treatment-associated decreases in ERBB2/ERBB3 and cell-cycle transcripts, although the magnitude varies by cohort.
5. Six structures show a reproducible physical interface, and the pertuzumab control shows that the interface is epitope-specific.

What is missing for a stronger causal attribution:

- A matched HER2-positive/HER2-negative isogenic pair treated with trastuzumab, an isotype control, and an Fc-silenced trastuzumab.
- Direct receptor occupancy, pHER2, pAKT, and pERK measurements in the same samples as the growth or viability endpoint.
- A controlled tumour-growth experiment with vehicle, trastuzumab, Fc-silenced trastuzumab, and receptor-rescue or epitope-mutant HER2.
- Binding kinetics or affinity measurements for full-length HER2 in a membrane context. The structures show geometry, not Kd.
- A way to separate HER2 blockade from Fc receptor and immune-cell effects. None of the transcriptomic datasets analysed here does that.

Accordingly, I rate the physical target-drug link as **direct and strong**, the cell-line response link as **perturbation-supported and moderately strong**, and the claim that the antitumour effect is attributable specifically to HER2 engagement as **supported by independent convergence but not conclusively isolated**.

## 3. Evidence against or weakening the simple chain

The following observations prevent an overly strong claim:

- TCGA copy number and expression are strongly associated, but downstream AKT phosphorylation is not uniformly elevated in CN-high tumours.
- Some strongly amplified models are not strongly ERBB2-dependent. HCC1954 and JIMT-1 are the clearest examples in the Sanger data, with high CN but low dependency probability.
- DepMap and Sanger agree strongly on average, but their effect scales and individual outlier calls differ.
- The strongest trastuzumab RNA-seq dataset has no direct viability or tumour-volume measurement; the cell-cycle score is a proxy.
- GSE89216 has only two replicates per group; GSE38415 and GSE55005 have no biological replicates.
- GSE114082 and GSE76360 are paired pre/post biopsy studies without a parallel untreated arm.
- GSE121787 did not yield FDR-significant treatment effects.
- Structural coordinates do not establish binding affinity, kinetics, or the contribution of the membrane and immune environment.
- Trastuzumab can have Fc-dependent effects; the public perturbation data analysed here do not remove that mechanism.

These are not reasons to reject the chain. They define its proper evidential level: strong for amplification/overexpression and physical binding, strong but context-dependent for genetic dependence, and moderate for attribution of the antitumour phenotype to engagement.

## 4. Final conclusion

The rebuilt chain is:

1. **Disease-target:** ERBB2 amplification is tightly coupled to ERBB2 RNA, HER2 protein, and HER2 phosphorylation in primary breast tumours. HER2-high breast models show strong ERBB2 knockout fitness effects in two independent CRISPR resources. This establishes a strong disease-target association and a strong cell-line dependency signal, with clear exceptions.
2. **Target-drug:** Trastuzumab directly contacts the HER2 extracellular domain in six independent structures, with a reproducible contact core and an epitope-specific difference from pertuzumab. This is direct physical evidence, not a docking prediction.
3. **Functional consequence:** In an amplified, overexpressed, ERBB2-dependent SKBR3 model, Herceptin and a biosimilar produce highly concordant cell-cycle suppression, with no FDR-significant direct difference. Human biopsy studies show treatment-associated transcriptional changes, but with variable magnitude and no untreated parallel control.

The remaining uncertainty is not whether trastuzumab can bind HER2; the structures answer that directly. The remaining uncertainty is how much of the observed antitumour phenotype is caused by HER2 binding itself versus Fc/immune effects, tumour context, and downstream pathway heterogeneity. A controlled binding-perturbation experiment with receptor rescue and Fc-silenced/isotype controls would be the decisive next dataset.

## Reproducibility and traceability

The main scripts and outputs are under `/app/analysis/`; a command map is in [REPRODUCE.md](/app/analysis/REPRODUCE.md):

- TCGA: [fetch_gdc_brca.py](/app/analysis/fetch_gdc_brca.py), [fetch_gdc_rppa.py](/app/analysis/fetch_gdc_rppa.py), [analyze_tcga.py](/app/analysis/analyze_tcga.py), [analyze_tcga_rppa.py](/app/analysis/analyze_tcga_rppa.py), [tcga_stats.txt](/app/analysis/tcga_stats.txt), [tcga_rppa_stats.txt](/app/analysis/tcga_rppa_stats.txt).
- DepMap and Sanger: [analyze_depmap_stats.py](/app/analysis/analyze_depmap_stats.py), [depmap_stats.txt](/app/analysis/depmap_stats.txt), [analyze_sanger_stats.py](/app/analysis/analyze_sanger_stats.py), [sanger_stats.txt](/app/analysis/sanger_stats.txt), [depmap_23q2_README.txt](/app/analysis/geo/depmap_23q2_README.txt), [sanger_readme.txt](/app/analysis/geo/sanger_readme.txt).
- Structures: [analyze_structures.py](/app/analysis/analyze_structures.py), [structure_stats.txt](/app/analysis/structure_stats.txt), [analyze_structural_controls.py](/app/analysis/analyze_structural_controls.py), [structural_controls.txt](/app/analysis/structural_controls.txt), [analyze_her2_sequence.py](/app/analysis/analyze_her2_sequence.py), [structure_her2_uniprot_alignment.tsv](/app/analysis/structure_her2_uniprot_alignment.tsv).
- Perturbation datasets: [analyze_gse284388_deseq.py](/app/analysis/analyze_gse284388_deseq.py), [gse284388_deseq_stats.txt](/app/analysis/gse284388_deseq_stats.txt), [gse284388_concordance.txt](/app/analysis/gse284388_concordance.txt), [analyze_gse89216.py](/app/analysis/analyze_gse89216.py), [gse89216_stats.txt](/app/analysis/gse89216_stats.txt), [analyze_gse38415.py](/app/analysis/analyze_gse38415.py), [gse38415_stats.txt](/app/analysis/gse38415_stats.txt), [analyze_gse55005.py](/app/analysis/analyze_gse55005.py), [gse55005_stats.txt](/app/analysis/gse55005_stats.txt), [analyze_gse114082.py](/app/analysis/analyze_gse114082.py), [gse114082_stats.txt](/app/analysis/gse114082_stats.txt), [analyze_gse76360.py](/app/analysis/analyze_gse76360.py), [gse76360_stats.txt](/app/analysis/gse76360_stats.txt), [analyze_gse121787.py](/app/analysis/analyze_gse121787.py), [gse121787_stats.txt](/app/analysis/gse121787_stats.txt), and [analyze_gse163490.py](/app/analysis/analyze_gse163490.py).
- Figures: [tcga_erbb2_cn_expression_protein.png](/app/analysis/figures/tcga_erbb2_cn_expression_protein.png), [depmap_erbb2_dependency.png](/app/analysis/figures/depmap_erbb2_dependency.png), [gse284388_cellcycle_score.png](/app/analysis/figures/gse284388_cellcycle_score.png), and [structure_contact_heatmap.png](/app/analysis/figures/structure_contact_heatmap.png).

I used no PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL, BindingDB, Wikipedia, or chat-assistant conclusion as evidence. GEO publication summaries were not used as effect evidence; all reported effects were recomputed from the downloaded data or coordinates.
