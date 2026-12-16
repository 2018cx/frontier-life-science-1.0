# HRH1 in allergic rhinitis and chlorphenamine engagement

## Executive conclusion

The two links have different evidentiary strength.

1. **Disease–target link: moderate for HRH1 as a pharmacologic node in allergic-rhinitis symptoms; weak-to-moderate for the exact proposed cellular mechanism.** Human transcriptomic data place *HRH1* in purified nasal endothelial cells and in defined human trigeminal sensory-neuron subsets, including reproducible *TRPV1*/*SCN10A*/*CALCA*-positive populations. A relatively selective HRH1-binding drug, fexofenadine, reduced sneezing, rhinorrhoea, nasal itch, and a composite symptom score in a randomized allergen-chamber trial. These are independent lines of convergence. However, the public data analysed here do **not** directly measure nasal histamine, do not show HRH1 protein at nasal nerve endings, and do not establish cell-specific HRH1 causality. The endothelial perturbation evidence is mixed: one controlled shHRH1-labelled series produced a strong transcriptional phenotype, but HRH1 mRNA itself was not depleted and a second series did not replicate the direction of effect. Two allergic-rhinitis GWAS also showed no HRH1-region association.

2. **Target–drug link: moderate-to-strong for direct in-vitro HRH1 engagement; uncertain for clinically relevant receptor occupancy.** In a primary safety-pharmacology release, chlorphenamine inhibited a human HRH1 radiometric filtration-binding assay at 0.033 µM and a human HRH1 cell-based calcium-antagonist assay at 0.056 µM, while showing no agonism up to 30 µM. These are direct measurements in two assay modes and agree within 1.70-fold. The limitation is precision: each result is one fitted eight-concentration curve, with no raw points, confidence interval, or replicate curve. A compiled clinical Cmax of 0.0448 µM total and 0.012768 µM free is the same order as the in-vitro AC50 values for total plasma exposure, but is only 0.23–0.39 times the AC50 values for free exposure. Nasal tissue exposure and receptor occupancy were not measured. Chlorphenamine also has measurable off-target activity.

**Overall:** the public raw-data chain supports “HRH1 is present in relevant human cell types, is pharmacologically tractable, and chlorphenamine directly antagonises it in vitro.” It does **not** prove that histamine acting on H1 receptors on nasal sensory neurons and vascular endothelium is the complete cause of sneezing, rhinorrhoea, and itch, nor that a reported clinical chlorphenamine exposure produces robust HRH1 occupancy in nasal tissue.

## Evidence rules and exclusions

The analysis used archive data, primary assay releases, clinical-trial result tables, sequences/structures, and summary statistics. Published papers were used only to locate methods or data and to identify what was not deposited; their narrative conclusions were not used as evidence.

The following were deliberately excluded from the evidence chain:

- PubChem BioAssay records were inspected only to determine provenance and were rejected because the HRH1 records were ChEMBL-sourced mirrors.
- ChEMBL, BindingDB, DrugBank, Open Targets, DGIdb, STRING, KEGG/Reactome, drug labels, reviews, and curated target-mechanism fields were not used.
- GWAS Catalog was used only to locate summary-statistics files. Its curated association records were not used.
- A mouse H1R–TRPV1 paper was located, but its behavioural and calcium-imaging raw data were not deposited; its narrative was not used to upgrade the neuronal link.

## Data and processing

### Human cell localisation

- **GSE197289**, human trigeminal-ganglion single-nucleus RNA-seq: 32,214 genes × 38,028 nuclei from three donors. The R sparse matrix was reconstructed in Python; metadata and count-matrix columns matched exactly, and matrix column sums matched the recorded library sizes. Donor, not cell, was treated as the biological replicate.
- **GSE249746**, deep Smart-seq2 single-soma human dorsal-root-ganglion data: 39,757 genes × 1,136 cells from three donors. All count columns matched sample metadata. The 1,066 cells not annotated as glial contamination were used for neuronal summaries.
- **GSE207086**, purified human nasal endothelial cells from two male and two female donors. The GEO matrices are normalized rather than raw-count matrices. A 100-MiB byte-range prefix of each gzip was decompressed, retaining the complete cell header and complete rows encountered for a predeclared marker panel. This is sufficient for HRH1 and the marker rows reported below, but it is not a full-matrix reanalysis; marker availability varies by donor.

### Endothelial perturbation

- **GSE211726**, three shNT and three shHRH1-labelled primary human endothelial cultures, all treated with 10 µM histamine for 1 hour. I used log2(RPKM+1), retained genes with mean RPKM ≥1 in either group, and ran two-sided Welch tests with Benjamini–Hochberg correction.
- **GSE147333**, two shNT and two shH1R-labelled HUVEC cultures, all histamine treated. The same analysis was run.
- **GSE58663**, two untreated and two histamine-treated HUVEC cultures. Multiple RefSeq rows per symbol were summed to gene level before log2(RPKM+1) analysis.
- Cross-series convergence used Spearman correlation of effect sizes with 10,000 label permutations. This compares different endothelial models, times, and platforms, so it is a convergence test rather than a replication.

### Human symptom perturbation

ClinicalTrials.gov aggregate results were analysed for:

- **NCT01469234**, randomized double-blind allergen-chamber comparison of fexofenadine, loratadine, and placebo.
- **NCT00405964**, **NCT00406783**, **NCT02320396**, and **NCT01918033**, randomized desloratadine trials.

For reported least-squares means, standard errors were taken directly or reconstructed from 95% confidence intervals. No individual participant data were available. For NCT01469234, I calculated trapezoidal symptom AUC from 180–300 minutes. Because repeated-time covariance was unavailable, inference used the Cauchy–Schwarz worst-case standard error, corresponding to perfect correlation across time points; this is a conservative bound. The 300-minute cross-sectional contrasts were also analysed with Welch-type standard errors.

### Chlorphenamine assays, exposure, and structure

- The primary **Safety Pharmacology Database (SPD)** release was obtained from Zenodo record 7378746. Only primary SPD curve summaries, assay annotations, and the compiled exposure/PPB record were used; ChEMBL, subscription, and mechanism columns were ignored.
- Chlorphenamine identity and 2D/3D structures came from PubChem CID 2725.
- Human HRH1 structures were obtained from RCSB: antagonist-bound 3RZE, 8X63, 8X64, and 8X5Y; histamine-bound 7DFL and 8YN2.
- Structural calculations were constrained ligand alignments into experimentally solved pockets, not docking. The probe was chlorphenamine; the reference was each bound ligand.

### Genetics

Summary statistics from two allergic-rhinitis studies were analysed in GRCh37 windows around *HRH1* (gene coordinates chr3:11,178,779–11,305,243): GCST90038664 and GCST90018792. Gene-level evidence was summarised with the Simes procedure. These tests are association evidence only; no eQTL colocalisation or Mendelian-randomisation instrument was available in the analysed data.

## Link 1: disease–target

### 1A. HRH1 is present in human nasal vascular endothelium — direct transcript localisation, moderate strength

Across four purified human nasal endothelial-cell donors, *HRH1* was detected in 11.6%, 23.6%, 14.3%, and 14.8% of cells. The donor mean was 16.1% with SD 5.2%; donor was the unit of replication.

The samples were strongly endothelial and minimally contaminated by the measured non-endothelial markers:

| Marker | Donors with row available | Mean positive fraction | Range |
|---|---:|---:|---:|
| EMCN | 4 | 97.1% | 96.4–97.9% |
| VWF | 3 | 98.1% | 97.2–98.8% |
| ENG | 4 | 88.2% | 83.4–92.9% |
| KDR | 4 | 60.0% | 50.1–71.2% |
| PTPRC | 4 | 0.032% | 0.017–0.042% |
| SLC1A3 | 4 | 0.104% | 0.062–0.189% |

Within donors, HRH1-positive cells remained endothelial: EMCN was positive in 96.5–98.6% of HRH1-positive cells, VWF in 97.8–99.1% where available, and KDR in 62.7–76.2%. PTPRC was 0% in HRH1-positive cells in all four donors.

**Interpretation:** this is direct evidence of *HRH1* transcript in human nasal endothelial cells. It is not evidence of surface protein, receptor signalling in those cells, or an allergic-rhinitis-specific change. It also shows heterogeneity: most nasal endothelial cells did not have detectable transcript in these normalized matrices.

### 1B. HRH1 is present in human trigeminal sensory-neuron subsets — direct transcript localisation plus independent convergence, moderate strength

In GSE197289, 3,873 of 38,028 nuclei were annotated as neurons. *HRH1* was detected in 14.0% of all neurons, but expression was concentrated in particular author-annotated groups:

| Trigeminal group | Cells | HRH1-positive |
|---|---:|---:|
| SST | 137 | 85.4% |
| NP | 174 | 63.8% |
| PEP | 1,017 | 14.3% |
| NF | 2,313 | 6.9% |
| TRPM8 | 144 | 3.5% |

The high detection in SST and NP was reproduced across the donors with enough cells: SST ranged from 66.7% to 86.5% positive over three donors, and NP from 54.3% to 72.0% over two donors.

Within neurons, HRH1-positive cells were enriched for canonical nociceptive/sensory transcripts. Pooled detection was 30.0% among *TRPV1*-positive neurons versus 5.2% among *TRPV1*-negative neurons. The direction was reproducible by donor: HRH1 positivity was 27.8–44.7% in *TRPV1*-positive neurons and 1.9–5.7% in *TRPV1*-negative neurons. Similar enrichment occurred for *SCN10A* and *CALCA*. Cell-level Fisher p-values were not used for inference because cells are not independent; the donor-stratified ranges are the relevant evidence.

The independent GSE249746 human DRG dataset converged on the same pattern. Among 1,066 neuronal cells, 568 (53.3%) had *HRH1* counts. Detection was 98.1% in hNP1, 100% in hNP2, and 97.7% in hPEP.SST. Across donors, HRH1 positivity was 56.3–75.8% among *TRPV1*-positive neurons versus 19.8–33.6% among *TRPV1*-negative neurons.

**Evidence against a simple two-cell model:** HRH1 was not exclusive to neurons or endothelium. In the trigeminal atlas it was also detected in 8.1% of fibroblasts and 8.5% of vascular cells. The overall neuron-versus-non-neuron rate ratio was inconsistent across donors (2.44, 2.99, and 0.79), so the data support subtype enrichment, not a universal neuronal marker.

**Limits:** trigeminal-ganglion somata are not nasal nerve terminals, and DRG is a different sensory ganglion. The data establish transcript localisation, not receptor protein or histamine-evoked firing. The deep Smart-seq2 DRG assay is more sensitive than single-nucleus RNA-seq, so its higher detection fraction should not be compared quantitatively with the trigeminal atlas.

### 1C. Histamine response in endothelial cells depends partly on HRH1 — perturbation with controls, but target specificity is unresolved

In GSE211726, 12,895 expressed genes were tested. The shHRH1-labelled group differed from shNT at 222 genes at FDR <0.05; 107 also had |log2 fold change| ≥1. Strongly reduced genes in the shHRH1-labelled cells included immediate-response and inflammatory transcripts such as *PTGS2*, *CXCL8*, *FOS*, *ATF3*, *RCAN1*, *ICAM1*, *VCAM1*, and *SELE*. My log2 effects correlated with the archive-supplied DESeq effects at Pearson r=0.948 and Spearman ρ=0.992.

Cross-series convergence was positive but modest. Across 9,504 genes shared by GSE58663 and GSE211726, the histamine-versus-control effect correlated with the shNT-versus-shHRH1-labelled effect at Spearman ρ=0.256 (10,000-permutation p=1.0×10^-4). Among 35 genes induced by histamine at log2FC ≥1 in GSE58663, 71.4% had a positive HRH1-dependency effect in GSE211726; median dependency log2FC was 0.358 (binomial p=0.0167 versus 50%).

The critical control failure is that *HRH1* mRNA itself was not reduced: mean RPKM was 27.97 in shNT and 26.30 in shHRH1-labelled cells, own log2FC 0.085, Welch p=0.143, FDR 0.382. Thus the experiment does not independently verify HRH1 depletion. It could reflect protein-level knockdown, incomplete knockdown, or off-target shRNA effects.

The second series did not replicate the result. GSE147333 tested 12,784 expressed genes but found none at FDR <0.05. Its shNT-versus-shH1R-labelled effects were negatively correlated with GSE211726 (ρ=-0.157, permutation p=1.0×10^-4), and *HRH1* mRNA again was not depleted (log2FC -0.164, FDR 0.581). Different time points, cell models, and ineffective knockdown may explain this, but the public data cannot distinguish those possibilities.

There is also a metadata inconsistency: GSE211726 is described as human and contains human Ensembl IDs and symbols, but its processing field says “Assembly: mm10.”

**Interpretation:** one controlled perturbation supports an HRH1-dependent component of the endothelial histamine response, but the unverified knockdown and failed second-series replication keep this link at weak-to-moderate strength. The data do not establish that endothelial HRH1 causes nasal vascular permeability or rhinorrhoea.

### 1D. HRH1-binding drugs reduce allergic-rhinitis symptoms — randomized perturbation with controls, moderate strength

The cleanest human pharmacologic perturbation is fexofenadine. In the primary SPD release, fexofenadine had an HRH1 binding AC50 of 0.12 µM. Only two other assays among 111 tested were active below 10 µM, at 5.79 and 8.32 µM, approximately 48- and 69-fold weaker. Its compiled total and free Cmax values were 0.56 and 0.20356 µM, respectively 4.67 and 1.70 times the HRH1 AC50.

In NCT01469234, 85 participants were randomised to each of fexofenadine, loratadine, and placebo. From 180 to 300 minutes after dosing, fexofenadine reduced the post-dose AUC versus placebo for all three symptoms of interest and the composite score. The inference below uses the worst-case repeated-measures covariance bound and BH correction across eight drug/outcome contrasts:

| Outcome | Fexofenadine–placebo AUC difference | 95% CI | p | BH q |
|---|---:|---:|---:|---:|
| Major symptom complex | -239.25 score·min | -422.05 to -56.45 | 0.0103 | 0.0338 |
| Runny nose | -57.75 | -101.57 to -13.93 | 0.0098 | 0.0338 |
| Itchy nose | -54.75 | -99.68 to -9.82 | 0.0169 | 0.0338 |
| Sneezing | -53.25 | -96.36 to -10.14 | 0.0155 | 0.0338 |

At the single 300-minute endpoint, fexofenadine reduced the major symptom complex by 1.9 points (95% CI -3.44 to -0.36), runny nose by 0.5 (-0.86 to -0.14), and sneezing by 0.4 (-0.75 to -0.05); the 0.3-point itchy-nose difference was not significant at that single time point. Loratadine was less potent and its worst-case AUC contrasts did not exclude zero.

Four desloratadine trials provided independent convergence but were less target-clean. Three primary contrasts favoured desloratadine: -0.89 (95% CI -1.49 to -0.29), -0.88 (-1.45 to -0.31), and -0.82 (-1.14 to -0.50) symptom-score units. A fourth trial was null at week 2: -0.09 (-0.50 to 0.32), despite a day-3 difference of -0.49 (-0.86 to -0.12). A random-effects pool of all four was -0.65 (-1.06 to -0.24) but heterogeneous (I²=68.4%). Moreover, desloratadine was active below 10 µM in 28 SPD assays, so those trials cannot isolate HRH1.

**Interpretation:** the fexofenadine trial is randomized, placebo-controlled, and temporally linked to allergen-challenge symptoms; together with its relatively clean SPD profile, it is moderate evidence that HRH1 is a relevant pharmacologic node. It still does not measure receptor occupancy, nasal histamine, or cell-specific signalling.

### 1E. Human genetics does not add support — association evidence, null

Neither analysed allergic-rhinitis GWAS showed an HRH1-region association:

| Study | Window | Variants | Minimum p | Simes p |
|---|---|---:|---:|---:|
| GCST90038664 | HRH1 gene | 457 | 0.0037 | 0.366 |
| GCST90038664 | gene ±100 kb | 1,027 | 0.0027 | 0.556 |
| GCST90018792 | HRH1 gene | 1,229 | 0.000719 | 0.385 |
| GCST90018792 | gene ±100 kb | 2,922 | 0.000211 | 0.596 |

The second study reports p-values to four decimal places, limiting fine-scale interpretation. A null common-variant association does not refute a causal mechanism, but it means the chain has no human-genetic support from these data.

### Disease–target judgment

| Component | Best evidence | Strength | Main missing observation |
|---|---|---|---|
| HRH1 in nasal endothelium | Four human donors; direct transcript detection | Moderate | Protein localisation and receptor function in nasal ECs |
| HRH1 in trigeminal sensory neurons | Three donors plus independent human DRG convergence | Moderate | Nasal nerve-terminal protein and histamine-evoked neuronal activity |
| Endothelial HRH1 dependence | Controlled shRNA series with strong phenotype | Weak-to-moderate | Validated on-target depletion, rescue, replication, permeability phenotype |
| H1 pharmacologic node in symptoms | Randomized fexofenadine allergen-chamber trial | Moderate | Target occupancy and direct histamine measurement |
| Histamine as the causal nasal mediator | Not directly measured in the analysed raw data | Weak/missing | Paired nasal histamine, symptoms, and selective H1 blockade |
| Human genetic support | Two GWAS, both null | Association only | Functional fine-mapping, eQTL colocalisation, or coding-variant burden |

**Conclusion for link 1:** the evidence supports HRH1 as a relevant receptor and pharmacologic node in allergic rhinitis. It does not fully establish the stronger proposition that histamine acting on H1 receptors on nasal sensory neurons and vascular endothelium is the mechanism behind all three symptoms. The sensory-neuron and endothelial arms are transcriptomic and pharmacologic, not cell-specific causal measurements.

## Link 2: chlorphenamine–HRH1

### 2A. Identity and stereochemistry

PubChem CID 2725 gives formula C16H19ClN2 and molecular weight 274.795. The 2D record has one unassigned stereocentre. The SPD structure record also lacks stereochemical specification. The PubChem 3D conformer is one enumerated stereoisomer, so the structural calculation does not cover the stereoisomer composition represented by the unspecified SPD record.

### 2B. Direct receptor binding and functional antagonism — direct measurement, moderate-to-strong strength

The primary SPD record contains three human HRH1 assays:

| Assay | Format | Result | Curves |
|---|---|---:|---:|
| HRH1 binding | In-vitro radiometric filtration binding | AC50 0.033 µM | 1 |
| HRH1 antagonist | Cell-based calcium fluorescence, FLIPR | AC50 0.056 µM | 1 |
| HRH1 agonist | Cell-based calcium fluorescence, FLIPR | >30 µM | 1 |

The release states that curves used eight concentrations at half-log dilution from 10 or 30 µM and a four-parameter logistic fit. The two positive modes agree within 1.70-fold. The agonist-mode result is a useful mode control: chlorphenamine did not activate the assay up to the highest tested concentration.

Assay-wide context is favourable. In the HRH1 binding assay, 36 of 1,257 tested drugs had an exact AC50 ≤0.033 µM (2.86% of all tested, with 1,050 results censored). In the functional antagonist assay, chlorphenamine was the only one of 168 tested drugs with an exact AC50 ≤0.056 µM; 140 results were censored. Censoring prevents a conventional potency percentile, so these counts are descriptive.

**Limits:** the public release contains fitted summaries, not raw concentration-response points, replicate curves, hill slopes, confidence intervals, or assay-specific positive-control data. The result is direct evidence of HRH1 engagement and antagonism, but not a precise potency estimate.

### 2C. Clinical exposure — compiled association, not direct target occupancy

The SPD exposure record lists:

- total Cmax: 0.0448 µM (44.8 nM);
- plasma protein binding: 71.5%;
- calculated free Cmax: 0.012768 µM (12.8 nM).

Relative exposure is:

| Comparison | Binding AC50 0.033 µM | Antagonist AC50 0.056 µM |
|---|---:|---:|
| Total Cmax / AC50 | 1.36 | 0.80 |
| Free Cmax / AC50 | 0.387 | 0.228 |

Thus total plasma Cmax is in the same concentration range as the in-vitro AC50s, while calculated free plasma Cmax is below them. This supports plausible engagement at some clinically reported exposure, but not robust occupancy based on free plasma concentration. The record is a compiled Cmax without dose, route, sampling time, participant-level PK, or nasal tissue concentration.

### 2D. Selectivity — evidence against a clean one-target interpretation

Chlorphenamine was tested in 103 assays and had exact AC50 values below 10 µM in 13. Besides HRH1, these included HRH2 binding at 0.4123 µM, SLC6A4 at 1.10 µM, HTR2A at 1.19 µM, SLC6A3 at 1.46 µM, HTR2B at 4.06 µM, ADRA2B at 4.90 µM, and several muscarinic and adrenergic assays. HRH2 was approximately 12.5-fold weaker than the HRH1 binding result, but the profile is clearly polypharmacologic.

This does not negate direct HRH1 binding; it limits attribution of any downstream phenotype solely to HRH1.

### 2E. Structural compatibility — prediction only

No chlorphenamine-bound HRH1 structure was found. I therefore aligned chlorphenamine conformers to experimentally bound antagonists. This is not docking and cannot establish binding.

The best alignments to the mepyramine- and desloratadine-bound structures had no protein clashes below 2 Å, shape Tanimoto similarities of 0.568 and 0.554, and contact-residue Jaccard overlaps of 0.733 and 0.889. The corresponding 2D Morgan similarities were only 0.309 and 0.213, so chemical fingerprint similarity is not strong. Alignments into the two histamine-bound active-state structures produced 7–8 clashes. The antagonist structures share a pocket centred on residues including Asp107, Trp428, Tyr431, Phe432, Phe435, and Tyr458.

**Interpretation:** the calculation is consistent with chlorphenamine fitting an antagonist-state orthosteric pocket, but it is a prediction. It adds no binding evidence beyond the direct assays.

### 2F. Missing clinical perturbation and target-engagement data

A ClinicalTrials.gov search for chlorpheniramine/chlorphenamine in allergic rhinitis returned six chlorphenamine-related studies; none had posted results. The query also returned one unrelated mometasone trial with results. Therefore, the public record examined here contains no randomised chlorphenamine symptom data, no nasal histamine response, and no receptor-occupancy measurement.

### Target–drug judgment

| Component | Best evidence | Strength | Main missing observation |
|---|---|---|---|
| Direct HRH1 binding | Human HRH1 radiometric filtration assay, AC50 0.033 µM | Direct measurement | Raw curve, replicates, uncertainty |
| Functional antagonism | Human HRH1 calcium assay, AC50 0.056 µM | Direct measurement | Raw curve, replicates, assay controls |
| No agonism | Agonist-mode assay >30 µM | Perturbation control | Replicate confirmation |
| Clinical exposure | Compiled total/free Cmax | Association/prediction | Dose-specific PK, nasal tissue exposure, occupancy |
| Selectivity | 103-assay primary SPD profile | Direct off-target measurements | Cellular relevance of each off-target |
| Structural pose | Ligand alignment to antagonist-bound HRH1 | Prediction | Chlorphenamine-bound structure or validated docking |
| Clinical symptom effect | No posted chlorphenamine AR trial results found | Missing | Randomised efficacy and target-engagement study |

**Conclusion for link 2:** chlorphenamine directly engages human HRH1 and functionally antagonises it in vitro. The evidence is strongest for direct receptor engagement, not for the magnitude of clinical receptor occupancy. At the compiled total Cmax, exposure is near the in-vitro AC50 range; at calculated free Cmax it is below that range. Nasal exposure, stereoisomer-specific pharmacology, replicate curve uncertainty, and clinical target occupancy remain unresolved.

## Overall chain

| Chain step | Judgment | Strength |
|---|---|---:|
| HRH1 is present in human nasal endothelium and trigeminal sensory-neuron subsets | Supported at transcript level | Moderate |
| Endothelial histamine signalling requires HRH1 | One positive perturbation, one non-replication, knockdown unvalidated | Weak-to-moderate |
| HRH1 is a pharmacologic node in allergic-rhinitis symptoms | Supported by fexofenadine and desloratadine trial convergence | Moderate |
| Histamine is the nasal mediator linking those cells to symptoms | Not directly measured in the analysed data | Missing/weak |
| Chlorphenamine binds HRH1 | Supported by radiometric binding | Moderate-to-strong direct measurement |
| Chlorphenamine functionally antagonises HRH1 | Supported by calcium assay and no agonism | Moderate-to-strong direct measurement |
| Reported chlorphenamine exposure robustly occupies nasal HRH1 | Total Cmax is near AC50; free Cmax is below | Uncertain |
| Chlorphenamine improves AR symptoms through HRH1 in humans | No public raw clinical target-engagement/efficacy chain found | Missing |

## What would upgrade the evidence

For the disease–target link:

1. A paired human nasal-allergen challenge measuring nasal histamine, sneezing, rhinorrhoea, itch, and HRH1 occupancy after a selective antagonist.
2. Validated HRH1 protein localisation in human nasal endothelium and trigeminal nerve terminals.
3. Human nasal sensory-neuron recordings or calcium imaging showing a histamine response that is abolished by HRH1 depletion and restored by rescue.
4. CRISPR depletion or rescue of HRH1 in primary nasal endothelial cells with a direct permeability, calcium, or barrier phenotype.
5. Replication of the endothelial perturbation with verified protein knockdown and independent shRNAs.

For the chlorphenamine link:

1. Raw replicate concentration-response curves for radioligand displacement and calcium antagonism, with confidence intervals and assay controls.
2. Stereoisomer-specific binding and functional data.
3. Dose-, route-, and time-specific plasma PK plus unbound nasal-tissue concentration.
4. Receptor occupancy or a nasal pharmacodynamic marker in humans.
5. A randomised allergic-rhinitis trial linking chlorphenamine exposure, HRH1 engagement, and symptom reduction in the same participants.

## Reproducibility

Scripts are in `/app/analysis/scripts/`; logs are in `/app/analysis/logs/`; tabular outputs are in `/app/analysis/out/`. Key scripts are:

- `analyze_trigeminal.py`
- `analyze_human_drg.py`
- `extract_nasal_ec_prefix.py`
- `analyze_nasal_ec.py`
- `analyze_endothelial.py`
- `analyze_ar_trials.py`
- `analyze_spd_chlorphenamine.py`
- `analyze_hrh1_structures.py`
- `analyze_hrh1_gwas.py`

The source manifest is `/app/analysis/data_manifest.tsv`, and key input checksums are in `/app/analysis/out/key_data_sha256.txt`.

### Quantitative-claim traceability

| Claim area | Script | Log / primary output |
|---|---|---|
| Trigeminal HRH1 localisation and co-expression | `/app/analysis/scripts/analyze_trigeminal.py` | `/app/analysis/logs/analyze_trigeminal.log`; `GSE197289_*.tsv` |
| Independent human DRG convergence | `/app/analysis/scripts/analyze_human_drg.py` | `/app/analysis/logs/analyze_human_drg.log`; `GSE249746_*.tsv` |
| Human nasal endothelial localisation | `/app/analysis/scripts/analyze_nasal_ec.py` | `/app/analysis/logs/analyze_nasal_ec.log`; `GSE207086_*.tsv` |
| Endothelial perturbation and cross-series correlation | `/app/analysis/scripts/analyze_endothelial.py` | `/app/analysis/logs/analyze_endothelial.log`; `GSE211726_*.tsv`, `GSE58663_*.tsv` |
| Clinical-trial contrasts and symptom AUC | `/app/analysis/scripts/analyze_ar_trials.py` | `/app/analysis/logs/analyze_ar_trials.log`; `NCT*.tsv` |
| Chlorphenamine SPD results, exposure, off-targets | `/app/analysis/scripts/analyze_spd_chlorphenamine.py` | `/app/analysis/logs/analyze_spd_chlorphenamine.log`; `SPD_*.tsv` |
| Structural alignment and pocket contacts | `/app/analysis/scripts/analyze_hrh1_structures.py` | `/app/analysis/logs/analyze_hrh1_structures.log`; `*HRH1*alignment.tsv` |
| HRH1 GWAS windows and Simes tests | `/app/analysis/scripts/analyze_hrh1_gwas.py` | `/app/analysis/logs/analyze_hrh1_gwas.log`; `HRH1_allergic_rhinitis_GWAS_*.tsv` |
