# ERBB2 amplification in breast cancer, and trastuzumab engagement

Two links were rebuilt from primary measurements. Copy number, expression, protein abundance, and CRISPR fitness support a HER2-high subset whose growth depends on ERBB2. Two crystal structures show the trastuzumab Fab bound to the extracellular domain of HER2. What is missing is a public viability experiment in which trastuzumab, and not a different HER2 drug, is the perturbation.

## Data and processing

TCGA-BRCA allele-specific copy number came from GDC Data Release 46, workflow ASCAT3, genotyping array: 1,060 segment files. ERBB2 was called at the segment covering the GRCh38 interval chr17:39,687,914–39,730,426 (midpoint 39,709,170). Every file contained exactly one overlapping segment.

TCGA-BRCA gene expression came from the same release, STAR counts, gene-level TPM (`tpm_unstranded`). For each of 1,231 files the download was streamed and only 13 genes were kept: ERBB2, EGFR, ERBB3, ERBB4, GRB2, PIK3CA, AKT1, PTEN, ESR1, PGR, MKI67, GAPDH, and ACTB. Primary-tumor samples were joined to ASCAT3 by case submitter ID. Where a case had more than one primary RNA file, the median TPM was used. The join has 1,057 tumors. Solid-tissue normals (113 cases) were kept only as an expression baseline.

Cell-model CRISPR fitness came from the Sanger Project Score combined matrix `Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv` (1,107 models). The value used is the reported fold-change fitness score. More negative means the knockout population is more depleted. Model tissue was taken from the Cell Model Passports model list (13 Oct 2026). Gene-level total copy number was taken from `cnv_summary_latest.csv.gz` (ERBB2 rows only; median if a model had more than one source). Breast-cell protein abundance for ERBB2 was taken from the Gygi lab CCLE proteomics matrix `protein_quant_current_normalized.csv.gz` (31 breast columns).

Antibody engagement used two PDB entries, downloaded as mmCIF and parsed from `_atom_site` coordinates of model 1:

- 1N8Z, refined to 2.52 Å: extracellular domain of human HER2 with the Herceptin Fab (light chain entity 1, heavy chain entity 2, HER2 entity 3).
- 6BGT, refined to 2.70 Å: the same receptor with a Herceptin Fab mutant (HER2 entity 1, light entity 2, heavy entity 3).

An interface residue is one with any atom within 4.5 Å of the other partner. Polar contacts were atom pairs of N/O-containing side chains or backbone N/O within 3.5 Å. Opposite-charge pairs (Lys/Arg versus Asp/Glu) within 4.0 Å were counted separately.

A transcriptomic drug perturbation, GSE284388, was analyzed only as a secondary observation. It is RSEM expected counts for SKBR3 cells: 8 untreated, 8 Herceptin, 8 biosimilar. Counts were converted to log2(CPM+1). Groups were compared by Welch’s t test, and q-values are Benjamini–Hochberg on the 32,110 genes with a finite p-value. This experiment measures mRNA after antibody treatment. It is not a binding measurement and not a growth measurement.

GSE31912 (MCF7, GPL570, one ERBB2-siRNA array versus three non-targeting controls) and GSE267920 (SKBR3, FOXA1 knockdown, 4 versus 4 raw RNA-seq counts) were used as controls for what an expression change looks like. They are not viability assays.

DepMap portal files, Figshare, and LINCS/CMap were not reachable from this environment. No curated target–drug database was queried for the conclusion.

## Link 1. Disease to target

### Amplification is a distinct tail, and it tracks ERBB2 mRNA

In 1,060 ASCAT3 profiles the ERBB2 total copy-number distribution is skewed. The median is 2. The upper tail is long: 155 tumors (14.6%) have copy number at least 6, 111 (10.5%) at least 8, and 98 (9.2%) at least 10. The maximum is 79. A focal-looking subset, major copy number at least 6 and minor copy number at most 2, contains 92 of the joined tumors.

In the 1,057 tumors with both measurements, ERBB2 copy number and ERBB2 TPM are associated (Spearman ρ = 0.547, p = 2.28×10⁻⁸³). A linear fit of log2(TPM+0.01) on log2(copy number) has slope 0.98 and R² = 0.59, so on the log scale the transcript roughly tracks copy number rather than sitting at a plateau.

The separation is not a small shift:

| Copy number | n | Median ERBB2 TPM |
|---|---:|---:|
| ≤2 | 550 | 92.5 |
| =2 | 455 | 105.7 |
| 3 | 149 | 114.9 |
| 4–5 | 203 | 143.0 |
| ≥6 | 155 | 829.1 |
| ≥8 | 111 | 1,558.5 |
| ≥10 | 98 | 1,814.3 |
| ≥20 | 67 | 2,058.4 |

Copy number ≥6 versus exactly 2: Mann–Whitney one-sided p = 7.74×10⁻⁵⁵, AUC = 0.918, median ratio 7.85. Copy number ≥10 versus ≤2: p = 1.83×10⁻⁵⁵, AUC = 0.996, median ratio 19.6 (1,814 versus 92.5). The focal subset (major ≥6, minor ≤2) has median TPM 1,243, against 106 for copy number 2 (AUC = 0.961). High total copy number with minor ≥3 is also high (median 801, n = 37), so the expression gain is not limited to one allelic pattern.

The same copy-number axis does not lift the other genes measured in these files. Median TPM ratio, copy number ≥10 versus ≤2: ERBB2 19.6, EGFR 0.78, ERBB3 0.84, PIK3CA 0.94, PTEN 0.97, AKT1 1.31, ESR1 0.17, PGR 0.09, MKI67 1.63, GAPDH 1.32, ACTB 1.14. Spearman correlations of ERBB2 copy number with those transcripts are near zero or negative, except a weak correlation with MKI67 (ρ = 0.108). The ERBB2 correlation remains inside MKI67 tertiles (ρ = 0.30, 0.60, and 0.70), so it is not a proliferation surrogate.

Discordance is uncommon at the extremes. Of 101 tumors with ERBB2 TPM above 500, 100 have copy number ≥6. Of 98 tumors with copy number ≥10, one has TPM below 200. Normal breast tissue (n = 113) has median ERBB2 TPM 82.5, close to diploid tumors (106) and far below the amplified group (1,814; AUC = 0.997).

This is association with a dose-like relationship and a within-sample negative control. It is not, by itself, evidence that the tumors need HER2 to grow.

### Protein abundance in breast cell lines

In the CCLE proteomics matrix, ERBB2 protein is not uniform across 31 breast lines. The highest values are HCC2218 (4.42), EFM192A (4.34), HCC1954 (3.62), AU565 (3.30), JIMT1 (2.59), and MDAMB453 (2.14). MCF7 is −0.43, MDAMB468 is −0.65, and MDAMB436 is −1.49. Six lines are at or above 2 and eight are below 0. This is an independent abundance measurement, not a tumor-cohort copy-number call. It shows that the high-ERBB2 state exists in cultured breast lines, which is the setting of the fitness data below.

### CRISPR fitness depends on ERBB2 when ERBB2 copy number is high

Project Score fold-change scores separate common essentials from non-essentials, which fixes the direction of the scale. Across 1,107 models, median fitness is −2.75 for RPL5 and −3.10 for PCNA (almost every model below −1), against +0.09 for ERBB2, +0.13 for TP53, and +0.43 for PTEN. ERBB2 is not a common essential. It is a selective one.

Breast versus all other tissues is a weak contrast. Breast models (n = 63) have median ERBB2 fitness +0.04 versus +0.09 elsewhere (Mann–Whitney p = 0.042 for breast being lower). That is not a lineage-wide dependency. ESR1 and FOXA1 show clearer breast-versus-other shifts than ERBB2 does, which is a useful negative control on the tissue label: the screen detects lineage effects when they are broad.

Copy number does the work. In 664 models with both fitness and an ERBB2 copy-number call:

| ERBB2 copy number | n | Median fitness | Fraction below −1 |
|---|---:|---:|---:|
| <3 | 267 | +0.14 | 0.01 |
| 3–6 | 358 | +0.06 | 0.06 |
| 6–10 | 17 | −0.11 | 0.06 |
| ≥10 | 22 | −1.54 | 0.64 |

Copy number ≥6 versus <3: p = 7.76×10⁻¹³, probability that the high-copy model is more depleted = 0.85. Spearman ρ for copy number versus fitness is −0.27 overall (p = 3.1×10⁻¹²) and −0.70 in breast models (n = 36, p = 2.0×10⁻⁶). Breast models below copy number 3 (n = 15) have median fitness +0.12 and none below −1. Breast models at copy number ≥6 (n = 9) have median fitness −1.35; at ≥10 (n = 8) the median is −1.51.

The same association is weaker for other genes. Spearman of ERBB2 copy number with fitness, all models with both measurements (n = 838): ERBB2 −0.24, ERBB3 −0.20, PIK3CA −0.16, EGFR −0.15, TP53 −0.11, KRAS −0.08, ESR1 −0.05, MYC +0.02, RPL5 +0.02. In breast models the ERBB2 coefficient is −0.62, PIK3CA −0.43, EGFR −0.32, and MYC, KRAS, ESR1, PTEN, and TP53 are consistent with noise. Within the 30 models at ERBB2 copy number ≥10, ERBB2 fitness is lower than EGFR fitness in the same model (paired Wilcoxon p = 4.0×10⁻⁵, median difference −1.15) and lower than PTEN (p = 1.0×10⁻⁶). The breast subset of that contrast is smaller (n = 11, paired p = 0.027).

Protein agrees where the lines overlap. Twenty-four breast lines have both Gygi ERBB2 protein and a Project Score fitness value. Spearman ρ = −0.63 (p = 9.8×10⁻⁴). Lines with protein ≥2 (n = 4: AU565, MDAMB453, HCC1954, JIMT1) have median fitness −1.01; lines with protein <0 (n = 8) have median +0.20 (p = 0.008). The high-protein group is small, and two of those four lines are only weakly depleted (HCC1954 −0.10, JIMT1 −0.09) despite very high copy number (241 and 21). HCC202, AU565, MDA-MB-361, MDA-MB-453, OCUB-M, and UACC-893 are the breast models with fitness below −1; their copy numbers are 25, 34, 17, 5, 25, and 71. SK-BR-3 is also strongly depleted (−1.99) but has no copy-number row in the summary file used here.

Non-breast models at high ERBB2 copy number are also depleted (median fitness −0.44 for copy number ≥6, n = 30, versus +0.14 for copy number <3). The strongest scores in the whole matrix include esophageal and gastric lines (TE-4 −4.44, NCI-N87 −3.79, KYSE-410 −3.74) alongside HCC202 (−3.69) and AU565 (−3.66). The dependency follows the amplicon, not the breast label.

### What this link does not show

FOXA1 knockdown in SKBR3 (GSE267920) drops FOXA1 about 45-fold and ERBB2 about 5-fold in CPM (log2 fold change −2.36, Welch p = 3.9×10⁻⁹, four versus four). MKI67, PCNA, MCM2, CCNB1, and CDK1 do not fall. So lowering ERBB2 mRNA by removing a transcription factor is not the same observation as a fitness defect after ERBB2 knockout. The MCF7 ERBB2 siRNA array (GSE31912) lowers the ERBB2 probes by about 1.15 log2 units relative to three non-targeting controls, an effect more extreme than the other 78 single-gene siRNAs in that series, but there is one array and no viability column. MCF7 is also a low-ERBB2 line (protein −0.43, copy number 2, fitness +0.21), so a transcript drop there is an on-target expression control, not evidence of dependence.

No public trastuzumab dose–response was in the Sanger compound list (release 8.5 names lapatinib and afatinib, not trastuzumab). Lapatinib was not analyzed as a stand-in.

**Strength of link 1.** Perturbation with controls for the growth claim: genome-wide CRISPR knockout, common-essential and non-essential controls, and a quantitative association of the fitness defect with ERBB2 copy number and protein, stronger for ERBB2 than for the other genes tested. The tumor data independently establish that amplification defines a high-expression subset. The link is not a clinical outcome analysis, and a minority of amplified lines (HCC1954, JIMT-1, and HCC1419 at fitness −0.33 despite copy number 43) are not dependent in this screen.

## Link 2. Target to drug

### The Fab in both crystal structures is the same antibody, bound to HER2 domain IV

Observed residues in 1N8Z and 6BGT match across the chains that are present in both (light chain 210/211 identical residues, heavy chain 209/210, HER2 extracellular domain 579/579). The light-chain sequence contains the loops RASQDVNTAVA, SASFLYS, and QQHYTTPPT. The heavy chain contains GFNIKDTYIH, RIYPTNGYTRYADSVK, and WGGDGFYAMDY. Those are the complementarity-determining regions of the deposited Herceptin Fab, not a different anti-HER2 antibody.

In 1N8Z, 221 atom pairs fall within 4.5 Å. The closest approach is 2.42 Å. Nineteen HER2 residues and twenty Fab residues (10 heavy, 10 light) make that contact. All 19 HER2 residues sit between positions 557 and 605. Domain bins of the same chain make the localization obvious: residues 1–200, 201–340, and 341–500 have zero atoms within 4.5 Å of the Fab (minimum distances 35.9, 10.3, and 15.0 Å). Residues 501–650 contain every contact (minimum 2.42 Å).

The closest polar contacts in 1N8Z are HER2 Lys593 NZ to heavy-chain Gly103 O (2.42 Å), Asp560 OD2 to heavy-chain Arg50 NH2 (2.60 Å), Asp560 OD2 to light-chain Thr94 OG1 (2.82 Å), Lys569 NZ to light-chain Tyr92 OH (2.96 Å), and Glu558 OE1 to heavy-chain Arg50 NH1 (3.13 Å). Five opposite-charge atom pairs fall under 4.0 Å, all between HER2 Asp560 or Glu558 and heavy-chain Arg50 or Arg59. Eleven polar atom pairs fall under 3.5 Å.

6BGT repeats the interface. It has 260 atom pairs under 4.5 Å, minimum 2.59 Å, 20 HER2 residues, and again no contacts outside domain IV (minimum distances 36.8, 10.8, and 15.3 Å for the three N-terminal bins). Eighteen HER2 positions are shared with 1N8Z. The only 1N8Z-only contact is Glu598; the only 6BGT-only contacts are Tyr588 and Met589. Jaccard index of the two residue sets is 0.86. Shared positions are 557, 558, 560, 561, 569, 570, 571, 572, 573, 579, 591, 593, 596, 600, 602, 603, 604, and 605.

The contacts are not a random patch of the receptor. Nineteen interface residues have a mean pairwise distance far below random draws of 19 HER2 residues (the random sets were essentially never as compact in a 500-draw test of radius of gyration). A random rigid rotation of the Fab about its own centroid does not reproduce a clash-free interface with a comparable number of 2.3–4.5 Å contacts. A pure translation is a bad negative control: moving the Fab by 10 or 30 Å still produces many atomic collisions, so collision count alone is not evidence of a specific complex. The informative controls are the second crystal, the empty domains, and the CDR location of the Fab contacts.

This is a direct measurement of a bound complex, twice, at 2.5–2.7 Å, with the same epitope. It is not an affinity constant. No Kd was measured here, and the structures do not show the Fc, CD16, or a cell.

### The SKBR3 transcriptome moves after Herceptin, but that does not prove engagement

In GSE284388, Herceptin versus untreated gives 5,311 genes at q < 0.05 and 461 genes at q < 0.05 with |log2 CPM change| > 0.5. ERBB2 itself moves only +0.10 log2 (p = 3.8×10⁻⁴, q = 0.004): the transcript is already extremely high (mean log2 CPM about 12) and is not the thing being shut off. EGFR, ERBB3, and GRB7 rise by about 0.4 log2. MKI67 changes by −0.13 and is not significant after FDR (q = 0.11). The biosimilar-versus-untreated effects agree with Herceptin in direction for all 359 genes that pass |log2 change| > 0.5 and p < 0.01 in both contrasts (correlation of those changes 0.99). Herceptin versus biosimilar has a median absolute log2 difference of 0.003, against 0.004 for Herceptin versus untreated across all genes. The two antibodies behave alike, and both differ from untreated cells.

That is a controlled perturbation of a HER2-high line by the antibody and by a second preparation of an antibody with the same variable-region design. It shows a transcriptional response. It does not show that the response required HER2 binding, because there is no HER2-negative line, no epitope mutant, and no isotype control in this matrix. It also does not show growth inhibition.

**Strength of link 2.** Direct structural measurement that the trastuzumab Fab binds the HER2 extracellular domain at domain IV, reproduced in a second crystal structure. The functional attribution is weaker: a matched cell-line transcriptome is consistent with antibody activity but does not isolate HER2 engagement, and no public viability or clinical-response matrix for trastuzumab itself was analyzed.

## Conclusion

ERBB2 amplification marks a breast-cancer subset with much higher ERBB2 mRNA, and the same high-copy state marks breast cell lines whose growth in a CRISPR screen depends on ERBB2. That dependence is selective: near-diploid breast lines are not ERBB2-dependent, common essentials are dependent regardless of ERBB2 copy number, and the copy-number association is stronger for ERBB2 fitness than for the other genes tested. The structural link is direct and replicated: the Herceptin Fab contacts a compact domain-IV epitope, with the same residues in 1N8Z and 6BGT, and does not contact domains I–III.

The chain is not closed at the drug’s antitumour effect. The crystals show binding, not cell killing. The CRISPR data show that ERBB2 is required in amplified cells, not that trastuzumab is what removes that function. A dataset that would close the gap is a viability, apoptosis, or in vivo response measurement for trastuzumab against an isotype control, in the same models with and without the domain-IV epitope or with and without ERBB2 amplification. That comparison was not in the public files used here.

## Files

- `/app/analysis/erbb2_ascat3_cn.tsv` — ERBB2 copy number for 1,060 TCGA-BRCA cases
- `/app/analysis/brca_gene_tpm.tsv` — selected-gene TPM from TCGA-BRCA STAR counts
- `/app/analysis/brca_erbb2_cn_expr.tsv` — joined copy number and expression
- `/app/analysis/score_erbb2_by_model.tsv` — Project Score fitness by model
- `/app/analysis/score_erbb2_cn_fitness.tsv` — fitness joined to ERBB2 copy number
- `/app/analysis/her2_epitope_residues.tsv` — domain-IV contacts in 1N8Z and 6BGT
- `/app/data/pdb/1N8Z.cif`, `/app/data/pdb/6BGT.cif` — structures
- `/app/data/geo/GSE284388_RSEM_expected_counts.xlsx` — SKBR3 antibody RNA-seq
