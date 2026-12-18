# Evidence audit: ADRB2 in asthma bronchospasm and salbutamol engagement

## Verdict by link

| Link | What the analyzed data support | Strength |
|---|---|---|
| Disease -> ADRB2 in airway smooth muscle (ASM) | ADRB2 mRNA is present in primary human ASM, whereas ADRB1, ADRB3 and CHRM3 are nearly absent. However, ADRB2 is not uniquely abundant, asthma association is inconsistent, and no analyzed perturbation or causal genetic analysis establishes that ADRB2 is the dominant brake that overrides every bronchoconstrictor. | Direct measurement for expression; association only, and weak/inconsistent, for disease. |
| Salbutamol -> ADRB2 | Salbutamol (PubChem CID 2083) is present in an experimental salbutamol-bound ADRB2-Gs cryo-EM structure and increases cAMP in human ADRB2 cell assays. | Direct measurement. |
| ADRB2 functional selectivity over ADRB1 | Matched CHO and HEK293 cAMP assays give 4.66-fold and 13.91-fold ADRB2-over-ADRB1 potency ratios, respectively. This is modest and assay-dependent, and there is no primary human ASM or clinical occupancy measurement. | Direct measurement in engineered cell assays; not established at clinical exposures. |
| ADRB2 agonism -> bronchodilation | Salbutamol relaxes carbachol- and histamine-contracted animal tracheal tissue and has a recorded human bronchial-ring relaxation time. Independently, it binds and activates ADRB2. No analyzed record blocks salbutamol relaxation with a selective ADRB2 antagonist, and none of the analyzed human datasets measures the full causal chain in asthma. | Direct measurement in extracted tissue plus independent convergence; causal link in asthma is missing. |

The defensible conclusion is narrow: ADRB2 is expressed in human ASM and is directly engaged and activated by salbutamol in experimental systems. The stronger claim that beta-2 signaling is the dominant, trigger-independent brake in asthma bronchospasm is not established by these public data.

## Data used and processing

I used raw or near-raw public measurements and recomputed statistics from them. I did not use drug labels, reviews, encyclopedia entries, ChEMBL mechanism/activity queries, Open Targets, STRING, KEGG/Reactome, PubMed/Europe PMC, or precomputed association conclusions.

1. **Human ASM expression.** GSE119578 (10 adult donors; 5 asthma, 5 non-asthma) and GSE119579 (13 donors; 6 asthma, 7 non-asthma) RNA-seq RPKM matrices and GEO series metadata were downloaded from NCBI. I compared receptor and contractile-gene expression across samples and performed an inverse-variance meta-analysis of asthma versus non-asthma log2(RPKM + 0.1) differences across the two series (37,557 genes with estimable sampling variance in both). GSE63744 CAGE expression (8 asthma, 6 control) was used as an independent expression check. GTEx v8 tissue medians were used only to check whether bulk lung tissue supported ASM-specific inference.
2. **Salbutamol perturbation in human ASM.** GSE58434 RNA-seq FPKM matrix and GEO metadata were used for 18 donors with matched baseline and albuterol treatments (1 uM, 18 h; 6 asthma donors described by the series as fatal asthma, and 12 controls). For each gene I computed paired log2 ratios with a 0.1 FPKM pseudocount, paired t tests across 18 donors, Wilcoxon signed-rank tests, and Benjamini-Hochberg false-discovery rates. Genes required >=1 FPKM in at least 8 of 18 samples in both conditions, leaving 11,736 tested genes. The same matrix's 15 matched vitamin-D pairs were used as an unrelated-treatment control. GSE52778 was processed from its FPKM matrix and sample-level columns as an unpaired sensitivity analysis because the matrix columns could not be mapped to paired donor identities from the GEO metadata. GSE94335 processed budesonide-versus-vehicle differential tables were used as a non-adrenergic control for ADRB2 transcript change.
3. **Target-drug measurements.** I retrieved PubChem CID 2083 records and the underlying PubChem BioAssay result tables (not mechanism summaries) for receptor binding, cAMP, functional screening and tissue-relaxation endpoints. For the Tox21 ADRB2 screen, the agonist-mode dose-response table (AID 1963593), its summary (AID 2061107), and the matched antagonist-mode record (AID 1963592/2061106) were inspected to test directionality. Ratios were computed directly from the downloaded values; assays with different endpoints or formats were kept separate.
4. **Structure and sequence.** UniProt P07550 (ADRB2) and P08588 (ADRB1) were retrieved. Experimental PDB structures 7DHI (salbutamol-bound ADRB2-Gs, 3.26 A), 7DHR (isoprenaline-bound ADRB2-Gs, 3.8 A), and 7BVQ (carazolol-bound ADRB1, 2.5 A) were downloaded as mmCIF files. I computed all protein-ligand heavy-atom contacts within 4.5 A directly from coordinates and compared the ADRB2 pocket residue sets between 7DHI and 7DHR.
5. **Population and disease association.** From the asthma GWAS summary statistics of GCST90081461 (61,807 European-ancestry cases and 313,658 controls; 499,603 variants in the supplied summary-statistics file), I filtered directly to the GRCh38 ADRB2 gene span (chr5:148,826,611-148,828,623) and the ADRB1 gene span (chr10:114,043,866-114,046,904) and inspected effect estimates and p values. gnomAD v4 loss-of-function constraint was retrieved for context on tolerance to haploinsufficiency.

## Link 1: is ADRB2 the dominant brake in ASM?

### Evidence for expression and plausible relevance

In GSE119578 and GSE119579, ADRB2 was detected in every donor (23/23), with median RPKM of 0.5356 and 0.3884. In contrast, ADRB1 had median RPKM 0 in both series and was nonzero in only 1/10 and 1/13 donors; ADRB3 was also essentially absent (median 0, nonzero in 2/10 and 1/13). ADRB2 exceeded ADRB1 in all 10/10 and 13/13 samples and exceeded CHRM3 in all 10/10 and 13/13 samples. Thus ADRB2 is the clearly expressed beta-adrenergic receptor in these cultured human ASM cells.

The ADRB2 expression pattern was not unique to beta receptors. In the same two series, median ADRA1B RPKM was 0.6331 and 1.2477, median ADRA1D was 0.7166 and 1.3310, and median CHRM2 was 26.3256 and 15.8686, all greater than ADRB2 in at least one or both series. These transcript counts alone therefore cannot show that ADRB2 signaling is the dominant functional brake. In bulk GTEx v8 lung, median TPM was 16.7264 for ADRB2 and 24.2928 for ADRB1; skeletal muscle had 3.7201 for ADRB2 and 0.1214 for ADRB1. Bulk lung is dominated by other cell types, but it shows why whole-tissue expression cannot substitute for ASM functional measurements.

### Evidence on asthma and causal status

Disease association is weak and directionally inconsistent:

- Across GSE119578 and GSE119579, the fixed-effect inverse-variance estimate for asthma versus non-asthma ADRB2 expression was +0.755 log2 units (SE 0.279, z = 2.71, p = 0.0068; Benjamini-Hochberg FDR = 0.154 across 37,557 genes). That is an association, not causal evidence, and it does not survive multiple-testing correction in this analysis. ADRA1D was lower in asthma (beta = -0.955, z = -3.78, p = 0.000157, FDR = 0.0152), showing that the direction is receptor-specific rather than a general smooth-muscle shift.
- In GSE63744, ADRB2 was not higher in asthma (median 76.905 vs 103.24; Mann-Whitney p = 0.414; 8 asthma vs 6 control).
- In GSE58434 baseline samples (prior to treatment), fatal-asthma ASM had median ADRB2 FPKM 0.466 versus 0.275 in controls (6 vs 12; Mann-Whitney p = 0.103), again not a significant disease effect.
- From GCST90081461, the ADRB2 body contained 16 variants in the supplied summary-statistics file. The smallest p value was 0.0703 (OR 1.949, EAF 7.33e-5), no ADRB2 variant had p < 0.05, and the median EAF of those 16 variants was 2.06e-5. ADRB1 had one variant, with p = 0.226. There is no genome-wide significant instrument for ADRB2 in this file, and no valid Mendelian randomization test is possible from it.
- gnomAD v4 shows ADRB2 loss-of-function tolerance (15 observed vs 25.43 expected, LOEUF = 0.908). This does not support a universally essential, non-redundant brake, although it does not rule out a role in asthma.

### Strength and missing observation

The data support **direct measurement of ADRB2 expression in human ASM** and **association, not causation, for asthma**. They do not support the statement that ADRB2 signaling is the dominant brake on bronchoconstriction regardless of trigger.

The missing observation is direct human airway/ASM causality: paired isometric-tension measurements in asthma-derived human ASM or airway slices, across multiple contractile triggers (methacholine/carbachol, histamine, cysteinyl leukotrienes and electrical stimulation), with ADRB2 knockdown/knockout or a selective ADRB2 antagonist and an ADRB2 agonist. A causal genetic analysis would need an ASM-specific or lung-specific ADRB2 eQTL in common variants, colocalization with a bronchospasm/airway-hyperresponsiveness pGWAS, and an adequately powered instrument. The present GWAS file has no usable common-variant signal, and the expression data are mRNA rather than receptor protein density or Gs coupling.

## Link 2: salbutamol engagement of ADRB2 and selectivity over ADRB1

### Direct binding and activation

PubChem CID 2083 is the same chemical entity referred to as salbutamol/albuterol (formula C13H21NO3, molecular weight 239.31). The available experimental measurements establish direct engagement:

- **Structural measurement:** PDB 7DHI is a cryo-EM structure of the partial agonist salbutamol-bound ADRB2-Gs complex at 3.26 A. In the ADRB2 chain, 15 receptor residues have at least one heavy atom within 4.5 A of salbutamol. The closest contacts include SER203 (2.31 A), SER207 (2.80 A), ASP113 (3.20 A), ASN312 (3.17 A) and TYR316 (3.76 A). This establishes a physical binding pose in the receptor complex, but structure alone does not establish potency or selectivity.
- **Functional activation:** cAMP EC50 values were 68 nM (AID 481517), 199.53 nM (AID 606103 in H292 cells), 251 nM (AID 1760529 in CHO cells), and 0.11 nM in HEK293 cAMP (AID 1906919); the human ADRB2 TRF agonist assay gave AC50 240 nM (AID 1961698). The spread is large and includes a probable high-sensitivity engineered system, so the absolute potency is format-dependent.
- **Directionality control:** In the CHO-ADRB2 Tox21 agonist screen (AID 1963593), both tested samples were active with activity scores 97 and 92. Their curve-fit logAC50 values were -7.1168 and -7.1251, corresponding to 76.4 nM and 75.0 nM; the summary AID 2061107 reported potencies of 0.0368545 uM (36.9 nM) and 0.0809594 uM (81.0 nM) with efficacies of 110.3% and 86.9%. The matched antagonist-mode screen (AID 1963592) was inconclusive with a partial-efficacy curve, supporting agonist rather than antagonist directionality.
- **Binding is weaker and not proof of activation:** ADRB2 radioligand records gave Ki 510 nM and IC50 980 nM in AID 395056, Ki 1828 nM in AID 481516, and AC50 4890.8 nM in AID 1961699. These values establish binding but were not promoted to functional activity.

### Functional selectivity over ADRB1

Only the same-platform functional pairs provide a clean ADRB2/ADRB1 comparison:

| Pair | ADRB2 | ADRB1 | ADRB1/ADRB2 EC50 ratio |
|---|---:|---:|---:|
| CHO cAMP AlphaScreen, 1 h (AID 1760529/1760528) | EC50 251 nM | EC50 1170 nM | 4.66-fold |
| HEK293 cAMP, 60 min (AID 1906919/1906920) | EC50 0.11 nM | EC50 1.53 nM | 13.91-fold |
| SPD summary AC50 (AID 1961698/1961697) | 240 nM, TRF cell assay | 21,738.6 nM, radioligand assay | 90.58-fold, cross-format and therefore not a clean selectivity estimate |

The SPD ADRB1 result is explicitly `Unspecified` and uses a different assay physics from the ADRB2 TRF result. It supports a broad direction of selectivity but cannot be used as a precise functional selectivity ratio. The same-platform ratios (4.66-fold and 13.91-fold) are direct measurements, but they are modest and cell-system dependent.

### Exposure relevance

GSE58434 used 1 uM albuterol for 18 h, and GSE52778 used 1 uM albuterol for 18 h. Using the independent functional EC50s, 1 uM is:

- 4.0-fold above the CHO ADRB2 EC50 (251 nM), but only 0.85-fold of the CHO ADRB1 EC50 (1170 nM);
- 13.1-13.3-fold above the two Tox21 curve-fit ADRB2 EC50s (75.0 and 76.4 nM); and
- 12.4-27.1-fold above the Tox21 summary potencies (81.0 and 36.9 nM).

Thus 1 uM is a strong ADRB2-activating concentration in several in vitro assays, but the CHO pair shows that it does not provide a clean ADRB2-over-ADRB1 exposure margin in every assay. No free unbound salbutamol concentration in human ASM or airway lining fluid was measured in these data, so the receptor occupancy at an inhaled clinical exposure cannot be calculated from the available evidence.

### Does salbutamol perturb human ASM, and is that linked to bronchodilation?

GSE58434 provides direct evidence of a transcriptomic response to 1 uM albuterol in primary human ASM. Across 11,736 expressed genes, 1,917 had Benjamini-Hochberg FDR < 0.05 (914 up, 1,003 down). Selected response genes were:

| Gene | Mean paired log2FC | Direction across 18 | p | FDR |
|---|---:|---:|---:|---:|
| RGS2 | +0.274 | 13 up / 5 down | 0.00477 | 0.0354 |
| PDE4B | +0.476 | 14 up / 4 down | 0.00347 | 0.0289 |
| DUSP1 | -1.053 | 2 up / 16 down | 0.000834 | 0.0112 |
| SPRY2 | -0.482 | 3 up / 15 down | 0.000695 | 0.0101 |
| NR4A1 | -0.844 | 5 up / 13 down | 0.00514 | 0.0372 |
| KCNMA1 | -0.186 | 3 up / 15 down | 0.00145 | 0.0162 |

ADRB2 itself was below the expression filter, but in the unfiltered paired values it declined from median 0.3744 to 0.2541 FPKM (mean log2FC -0.283, 16/18 down, p = 0.000175), consistent with acute agonist-induced transcriptional feedback. This is a receptor-level perturbation observation, not a measurement of relaxation.

The albuterol transcriptome is broad and is not a clean surrogate for bronchodilation: 1,917 genes changed at FDR < 0.05, the contractile marker MYLK did not change significantly (mean log2FC +0.011, p = 0.840, FDR = 0.914), and ACTA2 changed only modestly (mean log2FC -0.161, p = 0.0198, FDR = 0.0897). In GSE52778, because the public FPKM matrix lacks a reliable mapping of its sample-level columns to the four cell-line/treatment labels in the GEO metadata, I treated the four sample-level columns per treatment as independent for an unpaired sensitivity analysis; 14,416 genes were tested and none reached FDR < 0.05 (445 nominal p < 0.05), and ADRB2 itself had mean log2FC -0.351 (p = 0.539). Across 14,209 expressed genes, the albuterol and dexamethasone mean response profiles correlated r = 0.765, so the GSE52778 expression signature is not a specific readout of ADRB2 engagement.

Two negative controls argue against treating any treatment-associated expression change as specific evidence of ADRB2 action:

- In GSE94335, budesonide (100 nM, 24 h) did not significantly change ADRB2 transcript versus vehicle in either fatal-asthma ASM (p = 0.506, q = 0.901) or non-asthma ASM (p = 0.323, q = 0.771).
- In GSE58434, the unrelated vitamin-D contrast had only modest genome-wide correlation with the albuterol response (r = 0.371 across 11,513 genes) and overlap among the 200 largest albuterol changes was 1/200 up and 4/200 down. This helps exclude a completely nonspecific treatment effect but does not make the transcriptome a bronchodilation assay.

### Direct bronchodilation records

The PubChem BioAssay records contain tissue-relaxation measurements for salbutamol:

- AID 395059: relaxation of carbachol-contracted guinea-pig trachea, EC50 9.1 nM and Emax 100%.
- AID 426144: relaxation of carbachol-contracted Hartley guinea-pig tracheal rings, EC50 268 nM.
- AID 426234: relaxation of histamine-contracted Hartley guinea-pig tracheal rings, EC50 0.454 nM.
- AID 1137784: time to 90% of final relaxation in carbachol-constricted human bronchial rings, 0.3167 h (about 19 min).

The two assays employing different contractile agonists, carbachol and histamine, provide direct evidence that salbutamol can relax airway tissue contracted by at least two mechanisms. However, the reported EC50s vary by nearly 600-fold across those separate experiments (0.454 to 268 nM), so they do not demonstrate uniform potency or a trigger-independent mechanism. The 426144/426234 descriptions mention propranolol and ICI 118,551 as competitive antagonists for the test compound BR-AEA, not for the salbutamol row; therefore those controls cannot be used to claim that salbutamol's relaxation was blocked by an ADRB2-selective antagonist.

The structural pocket comparison also supports a shared orthosteric site rather than a selectivity mechanism: 7DHI (salbutamol) and 7DHR (isoprenaline) share 12 of 15 contacted residues within 4.5 A (Jaccard = 0.80). ADRB1 structure 7BVQ has 19 residues within 4.5 A of its orthosteric ligand. This structural convergence is consistent with both receptors recognizing catecholamine-like orthosteric agonists and does not itself predict a large functional selectivity margin.

### Strength and missing observation

For **target-drug**, the evidence is **direct measurement** for binding, activation and structural engagement, with **direct measurement in matched cell formats** for ADRB2-over-ADRB1 functional selectivity. The selectivity is modest and assay-dependent. For **bronchodilation**, the evidence is **direct measurement in extracted non-human and human airway tissue plus independent convergence** (salbutamol activates ADRB2 and relaxes contracted tissue), but it is not a causal human-asthma result.

The missing observations are specific:

- A salbutamol concentration-response experiment in primary human ASM or human bronchial rings with simultaneous measurement of free salbutamol exposure, ADRB2 versus ADRB1 occupancy, cAMP and contractile tension;
- relaxation of the same human airway preparation by salbutamol across cholinergic, histaminergic and leukotriene triggers, with a selective ADRB2 antagonist versus an ADRB1-selective antagonist and a vehicle control;
- ADRB2 knockdown/knockout or a receptor-selective antagonist showing that salbutamol's relaxation is lost specifically through ADRB2; and
- a clinical or ex vivo human PK/PD measurement relating inhaled salbutamol concentrations in the airway wall to ADRB2 occupancy and bronchodilation.

## What the data do not justify

The public data do not justify saying that ADRB2 is the dominant brake in asthmatic ASM, that salbutamol is cleanly beta-2 selective at all relevant human exposures, or that docking/binding alone demonstrates functional bronchodilation. Binding values from radioligand assays were kept separate from cAMP activation; structural contacts were kept separate from efficacy; and transcriptomic changes after albuterol were kept separate from airway relaxation. The absence of an ADRB2 signal in one GWAS file is weak evidence of no genetic role because the ADRB2-span variants in that file are rare and no usable common-variant instrument or colocalization analysis was available.

## Reproducibility files

Analysis code and intermediate outputs are under `/app/analysis/`:

- `/app/analysis/analyze_airway_expression.py` and `/app/analysis/output/airway_expression_summary.json`
- `/app/analysis/meta_asthma_adrb2.py` and `/app/analysis/output/asthma_meta_adrb2.json`
- `/app/analysis/analyze_gse58434.py`, `/app/analysis/extract_unfiltered_adrb2.py` and `/app/analysis/output/GSE58434_albuterol_gene_stats.json` / `GSE58434_ADRB2_unfiltered.json`
- `/app/analysis/analyze_gse52778.py` and `/app/analysis/output/GSE52778_albuterol_gene_stats.json`
- `/app/analysis/analyze_gse94335.py` and `/app/analysis/output/GSE94335_ADRB2_budesonide.json`
- `/app/analysis/gwas_adrb2.py` and `/app/analysis/output/gwas_adrb2_exonic.json`
- `/app/analysis/pubchem_extract.py`, `/app/analysis/make_tables.py` and `/app/analysis/output/pubchem_salbutamol_selectivity_table.csv`
- `/app/analysis/structure_pocket_check.py`, `/app/analysis/structure_comparison.py` and `/app/analysis/output/pdb_compound_contacts.json`
- `/app/analysis/fetch_constraint.py` and `/app/analysis/output/gnomad_constraint.json`
- `/app/analysis/gtex_compare.py` and `/app/analysis/output/gtex_compare.json`
- `/app/analysis/final_numbers.py` and `/app/analysis/final_summary.py`
