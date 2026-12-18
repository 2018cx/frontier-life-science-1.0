# ADRB2 in asthma and engagement by salbutamol

## Bottom line

I downloaded raw or near-raw measurements, parsed them with the scripts in `analysis/scripts/`, and used only the numerical assays, sample-level expression tables, and trial results—not curated target/mechanism conclusions or publication narratives. Strength labels below describe the **specific claim in that row**, not a general confidence in the target.

| Link / proposition | Evidence strength and judgement |
|---|---|
| ADRB2 is present in human airway smooth-muscle (ASM) samples | **Association / localization, weak-to-moderate.** ADRB2 transcript is detected in primary ASM RNA-seq, but this is not receptor-protein or membrane-localization evidence. Array and low-depth libraries show why platform QC matters. |
| Exogenous beta2-adrenergic agonism relaxes contracted airway muscle | **Independent convergence; controlled pharmacological perturbation, moderate-strong.** Salbutamol relaxes guinea-pig trachea contracted by carbachol or histamine and suppresses electrically evoked contraction; randomized human salbutamol challenges improve FEV1 and methacholine PC20. This is not proof that ADRB2 is the only pathway, nor that it reverses every asthma trigger. |
| Endogenous beta2 signalling is the **dominant** brake on bronchoconstriction | **Not established.** The data establish a drug-responsive brake, not the relative contribution of endogenous ADRB2 to resting tone. No ASM-selective ADRB2 loss-of-function or selective-antagonist measurements with suitable controls were available. |
| Salbutamol activates human ADRB2 | **Direct measurement, strong.** Six independent concentration-response replicates in ADRB2-overexpressing CHO cells show cAMP-dependent signal, with isoproterenol as an assay positive control. Other measured whole-cell cAMP deposits are concordant. |
| Salbutamol has beta2-over-beta1 functional preference | **Direct comparative pharmacology, moderate.** Matched recombinant CHO cAMP assays give a 4.66-fold beta1/beta2 EC50 ratio; a separate whole-cell displacement record gives a 28.8-fold ratio of archive-labelled Kd values. This is preference, not absolute selectivity. Neither the paired full beta1 raw curve nor receptor-density matching was available. |
| Selectivity at clinically relevant exposures | **Incomplete.** Systemic total Cmax after inhaled dosing is far below the beta1 EC50, but it is not free drug concentration in airway or heart and is not a receptor-occupancy or cardiodynamic measurement. Clinical non-engagement of beta1 cannot be claimed. |
| Bronchodilation is caused by salbutamol and linked to ADRB2 activity | **Causal drug response in controlled trials; moderate convergent, rather than complete receptor-mediation proof.** Placebo-controlled randomized trials establish a salbutamol effect on airway function. Direct ADRB2 activation, tracheal relaxation, and these clinical effects converge. No available result measured the same human bronchodilator response after ADRB2-selective blockade or loss, so clinical beta2 mediation remains incomplete. |

**Precise overall conclusion:** salbutamol is a directly measured ADRB2 agonist with beta2-over-beta1 pharmacological preference. It is also an experimentally effective bronchodilator/bronchoprotective drug in the populations and challenge models examined. These facts strongly support the therapeutic chain, but they do **not** establish a dominant endogenous beta2 brake, universal reversal of acute bronchospasm, absolute beta1 sparing, or exclusive ADRB2 mediation of the clinical effect.

## Data and processing

All IDs below are accession-level pointers to the source data used. The retained inputs are under `data/raw/`; selected rows, calculations, and all trial contrasts are under `analysis/tables/` and `analysis/logs/main_analysis.txt`. No result was imported from a disease–target database, drug label, docking prediction, review, or literature abstract. PubChem literature-derived assay deposits are identified as such and are not treated as independent replications of the Tox21 experiment.

| Dataset | What was actually used | Processing and quality controls |
|---|---|---|
| [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) | Four untreated primary human ASM cell lines in the FPKM matrix | Read genes by `gene_id`; retained actual values rather than thresholded presence calls. Assessed ADRB1/2/3, ASM marker ACTA2, and immune marker PTPRC. The separate albuterol columns have different donor labels, so I did not pretend they are a paired four-donor intervention. |
| [GEO GSE58434](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58434) | `Control_Baseline_FPKM` and `Asthma_Baseline_FPKM` | Parsed both fields by gene. These are study-level aggregate columns, not donor-level observations; no donor statistics or clinical comparison were therefore manufactured. Fatal asthma is an extreme group and not representative acute bronchospasm. |
| [GEO GSE35643](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35643) | Twelve normalized arrays: IL-17-treated and untreated cells from three healthy and three asthmatic donors | Mapped probes to genes using GPL6244 and inspected all values. I did not add arbitrary detection thresholds or compare different probes as absolute RNA abundance. |
| [GEO GSE38003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38003) | Individual gene-read tables from 24 laser-capture-microdissected ASM samples | Opened every compressed table in the raw tar, summed unique matching reads, and extracted ADRB1/2 and smooth-muscle genes. This is a depth/QC check, not positive receptor-localization evidence. |
| [PubChem AID1963593](https://pubchem.ncbi.nlm.nih.gov/bioassay/1963593) | Tox21 CHO-ADRB2 qHTS CSV: CID 2083 rows, all actual concentration points, efficacy, potency and fit metrics | Filtered `PUBCHEM_CID == 2083`; preserved two substance deposits (SID 144207998 and 170465034) × three replicates. Plotted all log-concentration responses without refitting. Used the archive Hill-fit estimates and did not substitute unstable exploratory fits. The overexpressing cells and cAMP HTRF protocol include isoproterenol positive control; no untransfected-cell or selective-antagonist result was in this record. |
| [PubChem identity CID 2083](https://pubchem.ncbi.nlm.nih.gov/compound/2083) and [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest) | Chemical identity and molecular weight | Confirmed salbutamol CID 2083, C13H21NO3, SMILES `CC(C)(C)NCC(C1=CC(=C(C=C1)O)CO)O`, MW 239.31 g/mol. No stereoisomer-specific engagement is inferred. |
| [PubChem AID1760528](https://pubchem.ncbi.nlm.nih.gov/bioassay/1760528), [AID1760529](https://pubchem.ncbi.nlm.nih.gov/bioassay/1760529), [AID1798580](https://pubchem.ncbi.nlm.nih.gov/bioassay/1798580) | Adjacent human beta1/beta2 CHO intracellular-cAMP EC50 records and whole-cell ^3H-CGP12177 displacement records, all CID 2083 | Selected rows by target gene ID (153 = ADRB1, 154 = ADRB2) and calculated only within-assay beta1/beta2 ratios. These are summary activity measurements, not full raw response curves. Kd is the archive's field name; I did not model it as a new binding estimate. |
| [PubChem AID395059](https://pubchem.ncbi.nlm.nih.gov/bioassay/395059), [AID426144](https://pubchem.ncbi.nlm.nih.gov/bioassay/426144), [AID426234](https://pubchem.ncbi.nlm.nih.gov/bioassay/426234), [AID481519](https://pubchem.ncbi.nlm.nih.gov/bioassay/481519) | Tissue contraction/relaxation outcome measurements for CID 2083 | Retained each assay's stated spasmogen, tissue and readout. Did not rank potencies across different tissues/conditions or call a relaxation summary an ADRB2-specific genetic rescue. |
| [ClinicalTrials.gov NCT03364608](https://clinicaltrials.gov/study/NCT03364608), [NCT02584257](https://clinicaltrials.gov/study/NCT02584257), [NCT05363670](https://clinicaltrials.gov/study/NCT05363670), [NCT05300087](https://clinicaltrials.gov/study/NCT05300087) | Protocol allocation/masking/eligibility and posted participant-level summaries: LS means, CIs, SE/SD, N, and mixed-model contrasts | Kept the original scale and model. Converted posted log2 PC20 contrasts with `2**contrast`, and plasma pg/mL to nM using MW. Did not treat independent-arm approximations as valid crossover CIs or invent a missing P value. |

The reproducible commands are:

```sh
python3 /app/analysis/scripts/analyze.py > /app/analysis/logs/main_analysis.txt 2>&1
python3 /app/analysis/scripts/make_figures.py
```

## Link 1: disease and target

### Transcript localization is supportive, not proof of a dominant pathway

In GSE52778, the four untreated ASM columns contain ADRB2 at **0.473314, 0.368833, 0.227949 and 0.200579 FPKM** (mean **0.31766875**, nonzero in 4/4). ADRB1 and ADRB3 are zero in those columns. ACTA2 ranges from 102.895 to 177.098 FPKM (mean **128.092**), consistent with substantial smooth-muscle signal, while PTPRC is nearly zero. These values are compatible with a low-level transcript in ASM samples; they do not measure protein, active membrane receptor, cell purity or signalling strength.

GSE58434 gives the same direction in its aggregate baseline summaries: control ADRB2 **0.330439** versus ADRB1 **0.000629633 FPKM**, and fatal-asthma ADRB2 **0.574155** versus ADRB1 **0**. Again there is only one aggregate column per baseline group, not a donor distribution.

There are two important counterchecks:

* In GSE35643, ADRB2 probe 8109086 has normalized log2 intensities **4.63720–5.13241**, whereas ADRB1 probe 7930627 has **5.98643–6.64273** across the 12 arrays. Different probe affinities make a quantitative receptor-ranking comparison invalid, and the array result cautions against declaring beta1 absent. Both healthy and asthmatic donors and both IL-17 conditions are included in `analysis/tables/gse35643_receptor_array_values.csv`.
* In GSE38003, ADRB2 accounts for only **2 reads in 2/24 samples**, and ADRB1 zero reads, among **743,891 total unique matching gene-assigned reads**. Median MYH11 is 38 reads per sample. This very sparse result does not disprove transcript presence and cannot support absence; it illustrates low-depth/low-RNA limitations even for a truly ASM-enriched specimen. It also does not establish a signalling gradient.

### Salbutamol-associated relaxation occurs across several contraction models, but target attribution is not complete

Assay-specific tissue measurements for CID 2083 are:

| System and challenge | Record | Reported relaxation/inhibition |
|---|---|---:|
| Guinea-pig trachea, carbachol contraction | AID395059 | EC50 **0.0091 µM** |
| Hartley guinea-pig tracheal rings, carbachol contraction | AID426144 | EC50 **0.268 µM** |
| Hartley guinea-pig tracheal rings, histamine contraction | AID426234 | EC50 **0.000454 µM** |
| Guinea-pig tracheal strip, electrically evoked contraction | AID481519 | IC50 **0.017 µM** |

These are perturbation measurements of the contracted tissue, and their different triggers are useful mechanistic diversity. They are **not** equivalent controlled trigger panels: the vast potency range across different assay deposits warns against cross-protocol comparison. The depositor labels invoke beta2 activity; this is not a substitute for a beta2-selective antagonist arm, ADRB2 knockout or nonselective-agonist calibration in the same tissue. Full time courses, N and matched negative-control curves are not supplied in these summary deposits. AID1137784 describes carbachol-constricted human bronchial rings and time to 90% relaxation with salbutamol, but its concise record has no numerical response or N; it is therefore only corroborating assay metadata, not quantitative human proof.

A primary-human-ASM contractile-force screen (AID1376808) was checked but **excluded as salbutamol-specific evidence**: compounds were screened in pools of four, and CID 2083 appeared in an active pool without individual deconvolution in the downloaded record. Treating that pool as a hit for every constituent would be a false attribution.

### Randomized human studies establish efficacy in specified settings, not universality

NCT03364608 enrolled 86 participants in a randomized quadruple-masked crossover (with an open-label active reference in the protocol). It reports normalized FEV1 change-from-baseline AUC0–6 LS means [95% CI]:

| Arm | N | FEV1 AUC endpoint (L) | Posted-arm-minus-placebo estimate (L) |
|---|---:|---:|---:|
| AS MDI 180 µg | 79 | 0.266 [0.219, 0.313] | **0.196** |
| AS MDI 90 µg | 79 | 0.203 [0.156, 0.251] | **0.133** |
| Proventil 180 µg | 77 | 0.282 [0.234, 0.329] | **0.212** |
| Proventil 90 µg | 78 | 0.240 [0.193, 0.288] | **0.170** |
| Placebo MDI | 78 | 0.070 [0.022, 0.117] | reference |

The contrasts are simple differences of posted LS means. I retained the exact arm-level CIs and did not produce a spurious crossover P value. This is controlled causal evidence for a salbutamol FEV1 response, although the study is enriched for bronchodilator responders: stable asthma, baseline FEV1 ≥40 to <90% predicted and documented ≥15% Ventolin reversibility, with severe/life-threatening asthma excluded. It cannot generalize to all acute asthma or every cause of bronchospasm.

NCT02584257 adds a distinct provocation readout. In its randomized double-masked crossover, stable mild asthmatic participants had baseline methacholine PC20 ≤8 mg/mL. The posted mixed model explicitly uses log2(PC20), adjusting for dose, week and sequence with a random patient effect. Drug-minus-placebo differences and my conversion to fold protection are:

| Albuterol arm | Log2 contrast [95% CI] | PC20 fold increase [95% CI] | Posted P |
|---|---:|---:|---:|
| ProAir 90 µg | 3.171 [2.732, 3.610] | **9.01 [6.64, 12.21]** | <0.0001 |
| ProAir 180 µg | 3.824 [3.384, 4.263] | **14.16 [10.44, 19.20]** | <0.0001 |
| Test MDI 90 µg | 3.320 [2.876, 3.764] | **9.99 [7.34, 13.59]** | <0.0001 |
| Test MDI 180 µg | 3.872 [3.430, 4.315] | **14.64 [10.78, 19.90]** | <0.0001 |

There were 217 enrolled and 80–83 analyzed per arm. This is strong controlled evidence of **bronchoprotection against methacholine**, not proof of rescue from severe ongoing allergen-, exercise-, viral- or irritant-triggered bronchospasm.

A smaller independent randomized, open-label crossover, NCT05363670 (18 stable persistent-asthma participants), gives convergent one-hour FEV1 results: mean ± SD **0.378 ± 0.265 L** for albuterol 180 µg versus **−0.002 ± 0.118 L** for placebo. Its small size and open-label design reduce inferential weight, but it is not inconsistent with the masked studies.

![Direct receptor responses, methacholine protection and FEV1 endpoints](../analysis/figures/evidence_summary.png)

Panel A shows the actual qHTS points rather than a prediction or docking representation. Panels B and C retain the trial model/CI scales; they show functional outcomes, not proof of receptor mediation.

### What Link 1 does not show

The expression, tissue and clinical data support an accessible, pharmacologically recruitable relaxant pathway in airway muscle. They do **not** establish that endogenous beta2 signalling is the dominant brake relative to other smooth-muscle receptors, neuronal inputs or inflammatory pathways. They also do not establish that agonism will relax any spasm irrespective of trigger, disease severity, receptor desensitization or delivery to obstructed airways.

## Link 2: ADRB2 and salbutamol

### Direct functional ADRB2 activation

The Tox21 qHTS AID1963593 uses CHO cells stably overexpressing human ADRB2, a competitive cAMP HTRF assay (665/615-nm ratio; increasing cAMP reduces FRET) and isoproterenol positive control. I extracted only CID 2083. Each of six substance-deposit/replicate curves has 13 actual nonzero concentration points. The archive calls every replicate an activator with a complete, high-efficacy curve.

| SID | Replicate potencies (µM) | Efficacy range (%) | Fit R² range |
|---|---|---|---|
| 144207998 | 0.0764, 0.0192, 0.0341 | 86.9731–149.232 | 0.8520–0.9069 |
| 170465034 | 0.0750, 0.0531, 0.1333 | 64.1794–104.518 | 0.9102–0.9478 |

Across all six, the arithmetic median potency is **0.06405 µM (64.05 nM)**, range **0.0192–0.1333 µM**, and fit R² **0.852–0.9478**. These are the archive's fitted values; I did not refit or hide low-dose noise. An efficacy above 100% is a relative-to-control fit value, not grounds to call salbutamol more efficacious than its control. Ratio-based signal can also be affected by nonspecific interference.

Two other measured human whole-cell cAMP deposits, AID481517 (**EC50 0.068 µM**) and AID640202 (**0.02512 µM**), agree in direction and rough potency scale. They are literature-derived assay deposits, not independent raw-curve replications of Tox21, so I do not count them as additional unbiased screens. Together these data are strong **functional agonism** evidence; they are not a direct receptor-structure observation and do not address a particular stereoisomer.

### Beta2-over-beta1 functional preference, not absolute selectivity

The most comparable pair uses the same CID (2083), human receptors, CHO host cells, one-hour incubation and intracellular cAMP AlphaScreen detection:

* AID1760528, beta1: **EC50 1.17 µM**.
* AID1760529, beta2: **EC50 0.251 µM**.
* Beta1/beta2 functional EC50 ratio: **1.17/0.251 = 4.66-fold**.

The separate matched whole-cell ^3H-CGP12177 displacement deposit AID1798580 reports beta2 Kd **0.759 µM** and beta1 Kd **21.878 µM**, an archive-value ratio of **28.8-fold**. This supports a binding-preference direction by a different readout, but a displacement-derived potency is not identical to a functional EC50 or a direct fraction of occupied receptors.

The 4.66-fold functional margin is modest, and the raw paired beta1 full concentration-response curve, efficacy at each concentration, receptor density and reserve were unavailable. Receptor overexpression can amplify functional potency differently between subtypes. Consequently this is a **relative pharmacological preference**, not proof of beta1 inactivity at high or tissue-relevant concentrations. The binding record likewise cannot substitute for functional beta1 antagonism/agonism controls.

### What the measured exposure can—and cannot—say

NCT05300087 was a randomized open-label crossover in 60 healthy volunteers; 59 participants per arm contributed to Cmax after two puffs of inhaled albuterol sulfate MDI. Test-product Cmax was **996.998 pg/mL (SD 333.469)** and reference **979.630 pg/mL (SD 315.945)**. Using MW 239.31 g/mol, these correspond to **4.166 nM** and **4.094 nM total plasma salbutamol**, respectively.

Those values are lower than the measured beta1 EC50 (1.17 µM) and lower than most measured beta2 EC50s, but this comparison alone cannot establish tissue functional selectivity. Plasma total Cmax is not free concentration at ASM beta2 receptors or cardiac beta1 receptors; inhaled lung delivery, absorption, protein binding, local concentration and stereochemistry are not resolved. Nor is there a paired cardiac chronotropy or ECG dose-response here. The appropriate conclusion is **pharmacokinetic compatibility with beta2 preference**, not demonstrated beta1 non-engagement at therapeutic exposure.

### The clinical–receptor bridge is convergent, not a receptor-specific rescue

The chain has three independently observed elements: (i) salbutamol activates recombinant human ADRB2 and shows beta2-over-beta1 preference; (ii) it relaxes experimentally contracted airway muscle under several contractile/relaxation assays; (iii) randomized placebo-controlled salbutamol treatment improves airway endpoints, including methacholine protection. That is substantially better than an expression association or a docking model. It supports a causal drug response and independent convergence on ADRB2-mediated relaxation as the parsimonious link.

However, the trials did not genotype or manipulate ADRB2, measure receptor occupancy, or include a beta2-selective blocker. Relaxation can involve multiple molecular and physiological routes, and FEV1 is an integrated whole-airway endpoint. Therefore the clinical effect is **linked by convergence and assay metadata**, not proven to be entirely or exclusively mediated by ASM ADRB2.

## Missing observations and experiments that would settle them

1. **Dominant endogenous brake:** measure basal and evoked human ASM tone before/after graded, beta2-selective antagonism or ASM-selective ADRB2 deletion, with inactive antagonist controls, receptor-selectivity controls, viability and contractile capacity. Compare beta2 blockade with blockade of other endogenous relaxant inputs and test several constrictors in the same donor/tissue. Also measure endogenous adrenergic ligand concentrations or nerve activity. Antagonizing an exogenous high-affinity agonist alone would not reveal the endogenous pathway's relative contribution.
2. **ADRB2 causality for salbutamol relaxation:** in primary human ASM cells and donor-matched bronchial rings, measure full salbutamol concentration–force and cAMP responses ± selective beta2 blockade or ADRB2 knockout, alongside beta1 and muscarinic controls. Include untransfected receptor cells, isoproterenol and antagonist-alone arms, blinded force quantification, and replicate donors. Demonstrate loss and rescue of response without nonspecific loss of contraction.
3. **Beta1 selectivity at relevant exposure:** obtain full raw paired beta1/beta2 concentration–response data with matched receptor expression, efficacy and reserve; preferably repeat in primary human cardiomyocytes and ASM with subtype-selective rescue/blockade. Measure free salbutamol in airway wall and heart over time, beta1-dependent cardiodynamics, and adverse-cardiac outcomes across therapeutic exposures. Total plasma Cmax and two recombinant EC50s cannot supply these observations.
4. **Clinical trigger and severity generalization:** obtain prospective, controlled salbutamol response measurements in ongoing acute severe asthma, stratified by documented trigger, baseline obstruction, prior beta-agonist exposure/desensitization and delivery success. Include objective serial airflow and rescue outcomes. The selected stable/responder-enriched trial populations and methacholine bronchoprotection cannot establish universal reversal.

Two registered beta-blocker/salbutamol studies I checked, NCT01070225 (14 randomized double-masked crossover participants) and NCT00549120 (18 randomized triple-masked crossover participants), have `hasResults: false` in the retrieved registry records. Their protocols are not evidence of blockade or reversal, and I report no outcomes for them. This is why the receptor-specific bridge remains explicitly incomplete rather than being inferred from study titles.

## Final assessment

Disease-linked airway expression and salbutamol-induced relaxation across several experimental systems provide a strong therapeutic rationale for targeting ASM ADRB2. Direct activation of recombinant human ADRB2 is the strongest target–drug link. The comparative beta1/beta2 assays support beta2 preference but are insufficient for claims of selectivity at all relevant tissue exposures. Randomized placebo-controlled clinical data causally establish salbutamol bronchodilation in the tested asthma settings, while the missing beta2-specific blockade/knockout and in-vivo occupancy data prevent a claim of exclusive ADRB2 mediation. The propositions of a **dominant endogenous brake** and **trigger-independent reversal of acute asthma** remain unproven by the public data examined.
