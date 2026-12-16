# Assessment of MAPT/tau pathology in Alzheimer's disease and sildenafil engagement

## Bottom line

- **Disease -> MAPT/tau: association plus independent convergence for a tissue-level tau-progression signature, but not sufficient to establish AD specificity, MAPT causality, or a consistent MAPT-expression progression effect.** A large bulk middle temporal gyrus (MTG) dataset shows lower MAPT transcript in AD, with three of four MAPT probes strongly lower and the top MAPT probe ranking first among 42,179 probes after age/sex adjustment. A cross-dataset comparison also shows that genes changing with Braak stage in an independent inferior temporal cortex cohort (GSE106241) correlate with the AD-versus-control changes in GSE132903. However, MAPT itself did not track Braak stage, and the bulk AD MAPT decrease did not replicate consistently across independent bulk, NeuN-enriched, hippocampal, microglial, or within-donor tangle-proximity analyses. It is also mRNA in bulk tissue, so neuronal loss and cell-composition changes can drive it.
- **Target -> drug: indirect pathway modulation/downstream phenotype only; direct engagement of human MAPT/tau is not established and is disfavored by the available direct functional screen.** Sildenafil is a very potent PDE5A inhibitor, and one AD iPSC-neuron experiment shows a dose-dependent decrease in MAPT transcript at high concentrations. In contrast, sildenafil was inactive in both PubChem tau-fibril-formation assays (K18 P301L, ThT and fluorescence polarization). There is no direct binding measurement to full-length human tau or AD tau filaments here. A phospho-tau decrease alone would still not establish direct engagement.

## Data and processing

All quantitative statements below come from executed code under `/app/analysis/` and raw or near-raw records downloaded under `/app/data/raw/`.

1. **GSE132903** (Illumina HumanHT-12 v4; human MTG; 97 AD, 98 non-demented) — GEO Series Matrix normalized expression and sample metadata. For each probe I fit `log2 expression ~ AD + sex + age` (OLS), computed two-sided t statistics and Benjamini-Hochberg FDR. Four probes map to MAPT in GPL10558.
2. **GSE106241** (Agilent custom exon array; human inferior temporal cortex; 60 samples across Braak stages 0-6) — GEO SOFT sample tables (quantile-normalized signal) and GPL24170 probe annotation. I tested MAPT probes against Braak stage using Spearman correlation (all 60) and OLS `log2 signal ~ Braak + age + sex + RNA-quality` with HC3 robust SEs, plus a stage ANOVA. Only one mapped MAPT probe survived in the provided normalized sample tables, a limitation of this exon array export.
3. **GSE226901** (LCM spatial RNA-seq; human superior temporal gyrus; 10 AD donors with tangle, peri-tangle/close, plaque, and distant/far regions) — raw counts and metadata. I tested tangle versus far within the same donor using paired donor log2(count+1) differences (n=10 donors), and plaque/close/tangle versus far separately. This directly asks whether local NFT proximity associates with MAPT transcript independently of donor.
4. **GSE148822** (human postmortem brain; 33 NeuN-enriched bulk RNA-seq samples) — provided NeuN-enriched counts (`GSE148822_counts_neun.csv.gz`) and metadata. I fit `log2 count ~ AD + occipitotemporal-vs-occipital region` and tested MAPT (`ENSG00000186868`).
5. **GSE53697** (human DLPFC bulk RNA-seq; 9 advanced AD, 8 controls) — provided raw counts and sample metadata. I tested AD versus control with a log2-count linear model; MAPT was not significant.
6. **GSE318560** (human hippocampus total RNA-seq; 6 AD, 5 non-demented controls, plus other dementias excluded from the AD-versus-control contrast) — provided counts and metadata. Linear model adjusted for sex and age. The nominal MAPT p=0.041 did not approach genome-wide significance (rank 7,486 of 60,645 genes).
7. **GSE243292** (human microglia single-nucleus RNA-seq; 15 pathology samples: 2 A-T-, 5 A+T-, 8 A+T+) — provided `Microglia_GEO.h5ad.gz`. I formed sample pseudobulks of library-size-normalized CP10K mean expression and compared pathology groups by Welch t test. This is a cell-type control for whether tau pathology changes microglial MAPT.
8. **GSE254742** (AD patient iPSC-derived neurons, HVRDi001-A-1, 2 replicates; DMSO or sildenafil 10, 25, 50, 75, 100 uM) — provided gene-level raw counts. Sample order in the GEO Series Matrix is DMSO then 10/25/50/75/100 uM in replicate 1, repeated in replicate 2. I validated the block layout empirically: columns i and i+6 correlate at mean r=0.986 (range 0.984-0.988), versus 0.975 for all other pairs. I fit an OLS log2(count+1) model with replicate and dose terms, and a negative-binomial GLM with library-size offset (dispersion alpha=0.1) as a sensitivity analysis.
9. **Drug/target records** — PubChem sildenafil identity (`CID 135398744`; `C22H30N6O4S`; InChIKey `BNRNXUUZRGQAQC-UHFFFAOYSA-N`) and compound assay-summary records; UniProt canonical human MAPT (`P10636`, 758 aa) and PDE5A (`O76074`, 875 aa).
10. **GSE300610** design metadata were inspected (192 NPC perturbation samples, 1/10 uM sildenafil, DMSO/untreated controls, 6/24 h), but its expression matrix was not completed and is not used for quantitative conclusions.

## 1. Disease-target evidence

### Evidence for an AD tissue-state association

In **GSE132903**, the normalized MTG series matrix gave a large and highly consistent lower MAPT transcript signal in AD. Age and sex were included as covariates; sex was balanced (AD 48 female/49 male; ND 48 female/50 male).

| MAPT probe | mean log2 AD | mean log2 ND | AD log2FC | t | p | BH FDR |
|---|---:|---:|---:|---:|---:|---:|
| ILMN_1710903 | 6.804 | 7.255 | -0.450 | -6.66 | 2.86e-10 | 8.30e-9 |
| ILMN_2310814 | 10.876 | 11.150 | -0.274 | -5.22 | 4.64e-7 | 4.21e-6 |
| ILMN_1800049 | 6.311 | 6.485 | -0.173 | -4.64 | 6.42e-6 | 3.93e-5 |
| ILMN_2298727 | 6.170 | 6.153 | +0.018 | +2.46 | 1.46e-2 | 3.25e-2 |

The four MAPT probes ranked 1-4 among all probes by p-value, with a clear directional split: three probes lower in AD, one nearly unchanged/slightly higher. Because probe results are not independent observations of separate genes, the correct summary is **one gene with multiple corroborating probes**, not four independent replications. The effect is real in this dataset but remains a bulk-tissue mRNA association.

### Evidence against specificity, progression, or causality

- **Braak progression (GSE106241):** the available MAPT probe was not associated with Braak stage (Spearman rho=-0.197, p=0.131; age/sex/RNA-quality-adjusted beta=-0.0174 per stage, t=-0.391, p=0.696; one-way stage ANOVA p=0.076). Stage means (log2 signal) were 12.87, 12.05, 12.56, 11.51, 11.88, 12.21, 12.13 for Braak 0-6, respectively. The single-probe limitation weakens this test, but there is no positive progression evidence here.
- **Within-donor NFT proximity (GSE226901):** comparing tangle-bearing LCM regions with distant regions in the same 10 AD donors, MAPT's mean paired difference was +0.233 log2 (10 donor differences; t=2.15, unadjusted p=0.0597; not significant after multiple testing; rank 8,449 of 26,998 genes by |t|). The direction is slightly upward but too small/inconsistent to call an NFT-specific MAPT induction. Plaque and close contrasts were near zero (p=0.75 and 0.43).
- **NeuN-enriched bulk RNA (GSE148822):** AD versus control MAPT effect was +0.044 log2 (t=0.152, p=0.880), with nearly identical mean counts (846 vs 852). If the GSE132903 bulk decrease were purely neuronal cell loss, removing non-neuronal cells would be expected to reduce or invert it; here it is clearly attenuated, which supports a composition/survival explanation for at least part of the bulk association.
- **DLPFC bulk RNA (GSE53697):** MAPT showed no AD-versus-control difference (log2FC=+0.216, t=0.736, p=0.473).
- **Hippocampal bulk RNA (GSE318560):** MAPT was nominally higher in 6 AD versus 5 controls (beta=+0.199, t=2.50, p=0.041, mean 8.854 vs 8.589), but was rank 7,486/60,645 genes and is not FDR-significant. This is weak and directionally opposite to GSE132903.
- **Microglial snRNA-seq (GSE243292):** MAPT transcript was very sparse in microglia and did not differ with tau pathology: A-T- mean CP10K 0.318 versus A+T+ 0.180 (Welch p=0.710; n=2 vs 8); A+T- 0.202 versus A+T+ 0.180 (p=0.813; n=5 vs 8). This supports cell-type heterogeneity rather than a general tau-pathology induction of MAPT.
- **Amyloid control (GSE106241):** the single MAPT probe had no significant correlation with amyloid-beta 42 (rho=-0.230, p=0.092), arguing against a simple amyloid-load effect in that dataset, though power and probe coverage are limited.
- **Cross-dataset tau-progression signature (GSE106241 -> GSE132903):** after reducing probes to genes and joining 15,285 symbols, the independent Braak-stage association t-statistics in GSE106241 correlated with the AD-versus-control t-statistics in GSE132903 (Pearson r=0.431, Spearman rho=0.424). The 100 genes with the largest absolute Braak associations had larger absolute AD associations in GSE132903 than the genome-wide background (median |t| 3.23 vs 2.37; Mann-Whitney p=0.000258). This is independent convergence for a broad tissue tau-progression signature, but MAPT itself was discordant: its four-probe median GSE132903 AD t was -4.93, while its single GSE106241 Braak-adjusted t was -0.39.

### Disease-target verdict

**Strength: association plus independent convergence for a tau-progression signature; MAPT-specific progression, disease specificity, and causation remain unsupported.** There is a strong AD-versus-control bulk MTG mRNA association (lower MAPT), and the broader Braak-stage transcriptional signature replicates across two independent temporal-cortex cohorts. That convergence is not specific to MAPT or to AD, and MAPT expression itself does not track Braak stage or local tangle proximity in the same way. Bulk transcript changes cannot distinguish primary tau pathology from neuronal loss, altered cell composition, or generic injury. The data do not support a claim that MAPT expression is uniquely linked to AD rather than generic neurodegeneration. Establishing disease specificity would require matched primary-tauopathy and non-AD neurodegeneration cohorts with quantitative tau pathology, neuronal density, and region-matched single-cell data; establishing causality would require perturbation of MAPT in human neurons followed by controlled tau-pathology and survival outcomes.

## 2. Target-drug evidence

### Indirect engagement and downstream phenotypes

- **Sildenafil identity and canonical target:** PubChem CID 135398744 is sildenafil (`BNRNXUUZRGQAQC-UHFFFAOYSA-N`). In the downloaded PubChem assay-summary table for this CID, 71 of 85 rows mapped to PDE5A gene 8654 were Active; representative reported PDE5A IC50 values are around 1.6-5.6 nM (for example AID 157308, human platelet PDE5 IC50=0.0016 uM). This is strong evidence that sildenafil directly engages its canonical PDE5A target, but PDE5A is not MAPT.
- **Sildenafil treatment of AD iPSC neurons (GSE254742):** at the GEO-annotated dose order, MAPT log2(count+1) means were 8.984, 9.931, 9.566, 8.752, 8.818, and 7.939 at DMSO, 10, 25, 50, 75, and 100 uM. The replicate-adjusted linear dose slope was -0.0143 log2 per uM (t=-3.81, p=0.0041), driven mainly by 50-100 uM; noteworthy, low doses were higher than DMSO. A negative-binomial library-offset sensitivity model gave a consistent decreasing trend (beta=-0.0079, z=-3.03, p=0.0025; BH FDR=0.071 across 23,068 genes). This is a treatment-associated transcriptional decrease in one cell line, with only two replicates per dose and supraphysiological concentrations; it does not demonstrate direct binding.
- **PDE5A/cGMP pathway response:** in the same GSE254742 negative-binomial dose model, `GUCY1B1` (guanylate cyclase subunit, Entrez 2983) had a highly significant dose effect (beta=-0.0134 per uM, z=-4.89, p=1.0e-6, FDR=0.00017) and `PDE5A` transcript also decreased (beta=-0.0074, z=-2.87, p=0.0041, FDR=0.101). Pathway genes are not proof of direct MAPT engagement, but they are consistent with a PDE/cGMP-mediated indirect response.
- **Human MAPT structure and chemistry:** UniProt P10636 is 758 aa and has 293 PDB cross-references, 64 annotated modified residues, and four microtubule-binding repeats (561-591, 592-622, 623-653, 654-685); it is an intrinsically disordered/aggregation-prone protein rather than a canonical small-molecule catalytic pocket. PDE5A O76074 (875 aa) has a defined catalytic domain (536-860) and 50 PDB cross-references. These sequence/structure facts do not establish or exclude binding, but they show why docking to a tau filament or disordered monomer would not be a substitute for a direct binding assay.

### Direct MAPT/tau functional assays: negative evidence

The PubChem assay-summary for sildenafil CID 135398744 contains direct tau-fibril-formation screens:

- AID 1460: qHTS for inhibitors of tau fibril formation using Thioflavin T binding, K18 (Q242-E372) P301L tau — **Inactive** for both SIDs.
- AID 1468: qHTS for inhibitors of tau fibril formation using fluorescence polarization, K18 P301L tau — **Inactive** for both SIDs.
- AID 1463: fluorescence-polarization counterscreen — **Inactive** for both SIDs.

These are valuable negative checks because they test a direct tau aggregation phenotype, not a docking score. They do not measure binding to full-length human tau, do not test all tau conformers, and do not establish a complete lack of weak binding; they do show that sildenafil is not active in the available cell-free tau-fibrillization assays.

### Target-drug verdict

**Strength: indirect pathway modulation / downstream tau-related phenotype; direct MAPT engagement is unestablished.** Sildenafil has established potent PDE5A engagement and a high-dose transcriptional signal in AD iPSC neurons, but no direct human MAPT/tau binding measurement supports the proposed direct mechanism. The available tau aggregation assays are negative, not positive, and the transcript decrease at 50-100 uM is vulnerable to cytotoxicity/off-target effects and has no direct target engagement control.

## Methods, controls, and limitations

- Multiple testing was controlled with Benjamini-Hochberg FDR where genome-wide testing was performed; nominal p-values are labeled as such.
- Disease analyses adjusted for age and sex where available; GSE226901 used paired within-donor contrasts, GSE148822 adjusted for cortical region, and GSE106241 additionally adjusted for RNA quality.
- GSE243292 was analyzed at the sample-pseudobulk level to avoid treating cells as independent biological replicates.
- GSE254742 dose assignment used the GEO Series Matrix sample order; generic spreadsheet column names are a residual uncertainty, although the near-perfect i versus i+6 correlation (mean r=0.986) strongly validates the two-block replicate layout.
- Bulk RNA-seq/microarray cannot separate reduced MAPT transcription per cell from loss of MAPT-expressing neurons or altered cell composition. Tau protein phosphorylation and insoluble tau pathology were not directly measured in the downloaded datasets.
- Downloads were limited by intermittent archive bandwidth; unavailable or incomplete supplementary matrices were excluded rather than replaced with summaries.

## What observation is missing

For **disease-target**, the missing observations are (i) longitudinal or matched-tissue measurements in which MAPT/tau pathology is quantified alongside neuronal density in AD and non-AD neurodegeneration, and (ii) perturbation of MAPT in human neurons or brain organoids with controlled survival, phosphorylation, and aggregation readouts. That would distinguish AD-specific tau pathology from generic neuronal injury or bulk cell loss.

For **target-drug**, the missing observation is a direct binding or engagement measurement of sildenafil with purified human full-length tau isoforms or AD-derived tau filaments (for example SPR, ITC, MST, radioligand competition, or a validated cellular target-engagement assay), ideally with a negative control compound and a PDE5A/cGMP/PKG-manipulation arm to test whether any tau-related phenotype depends on the canonical pathway. Without that, a phospho-tau or MAPT transcript change remains downstream/indirect.

## Reproducibility

Primary scripts and machine-readable outputs:

- `/app/analysis/fix_ad_analyses.py` and `/app/analysis/tables/GSE132903_AD_vs_ND_all_probes.csv`
- `/app/analysis/tables/GSE132903_MAPT_probes.csv`
- `/app/analysis/tables/GSE106241_braak_all_probes.csv`
- `/app/analysis/tables/GSE226901_tangle_vs_far_paired.csv`
- `/app/analysis/tables/GSE148822_NeuN_bulk_AD_vs_CTRL.csv`
- `/app/analysis/process_more.py` and `/app/analysis/tables/GSE254742_NB_dose_response.csv`
- `/app/analysis/tables/pubchem_sildenafil_assaysummary.tsv`
- `/app/analysis/cross_dataset_signature.py` and `/app/analysis/logs/cross_dataset_signature.log`
- `/app/analysis/logs/ad_analysis.log`, `/app/analysis/logs/more_analysis.log`, and `/app/analysis/logs/final_stats.log`
