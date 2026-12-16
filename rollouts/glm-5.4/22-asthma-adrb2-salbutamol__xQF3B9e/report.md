# ADRB2 in acute bronchospasm and salbutamol engagement

## Verdict

The admissible raw data support **direct salbutamol activation of recombinant human ADRB2 at approximately 1 µM**, and a **controlled transcriptional perturbation in primary human airway smooth-muscle (ASM) cells**. They do **not** establish that ADRB2 signalling is the dominant brake on human bronchoconstriction, that relaxation is independent of the spasmogen, or that salbutamol has functional selectivity over ADRB1 at clinically relevant airway concentrations.

| Link | Strongest evidence obtained | Strength and limitation |
|---|---|---|
| ADRB2 is present in human ASM | Baseline transcript measurements in 18 donors | **Direct expression measurement**, but no protein or function was measured |
| Salbutamol perturbs ASM | Within-donor untreated comparison, vitamin D comparison, and asthma/control analysis | **Perturbation with controls**; target dependence and mechanical relaxation were not tested |
| Salbutamol activates ADRB2 | Replicate raw cAMP-response curves in two substance records | **Direct measurement with independent assay-record convergence** in an overexpression system |
| Salbutamol is selective over ADRB1 | No admissible matched functional assay found | **Not established** |
| ADRB2 activation causes human bronchodilation | No tissue-force, antagonist-shift, or receptor-deletion experiment found | **Not established** |

![ASM expression, perturbation, and failed cross-series convergence](../analysis/figures/asm_evidence.png)

## 1. Disease–target evidence

### Data and processing

I downloaded the per-sample FPKM matrix and sample metadata for **GEO GSE58434**, rather than using the authors’ differential-expression tables. The experiment contains primary human ASM cultures from 18 white donors: six labelled asthma (the series concerns fatal asthma) and 12 controls. Donors were untreated or treated with albuterol 1 µM or vitamin D 100 nM for 18 hours.

The supplied matrix contained all **18 baseline/albuterol pairs**, but only **15 complete baseline/vitamin D pairs**: two vitamin D samples present in SOFT metadata were absent from the matrix. I therefore used 18 pairs for the salbutamol contrast and the available 15 pairs for the vitamin D contrasts.

For each gene I summed FPKM across records sharing a gene symbol and calculated donor-paired differences in log2(FPKM+1). I restricted testing to genes with **untreated median FPKM ≥1**, yielding 11,682 genes. Each gene was tested with a one-sample t-test across paired donor effects, followed by Benjamini–Hochberg correction. Disease modification was assessed by comparing the per-donor salbutamol effects between asthma and control donors with Welch tests. These are near-raw FPKM measurements, not raw counts; count-based dispersion modelling was therefore not applied.

### Evidence for

**Receptor transcript context.** ADRB2 RNA was detected in all 18 baseline ASM cultures, with median FPKM **0.374** (interquartile range 0.241–0.487). ADRB1 was above zero in only 1/18 donors and ADRB3 in 3/18; their median FPKM values were both zero. Thus ADRB2 is the readily detectable beta-adrenergic subtype transcript in these cultures, although its absolute expression was modest and only one donor reached 1 FPKM. This is an expression association, not evidence that the receptor controls contraction.

**A controlled drug perturbation.** Salbutamol changed **1,936/11,682 genes at FDR <0.05**. Ten genes also had an absolute mean log2 effect of at least one. Examples include:

| Gene | Mean salbutamol−baseline log2 effect | FDR |
|---|---:|---:|
| P4HA3 | +1.217 | 0.000138 |
| SCARA5 | +1.080 | 0.000319 |
| FOS | −2.106 | 0.02615 |
| EGR1 | −1.928 | 0.02235 |
| IL6 | −1.041 | 0.00271 |

These results demonstrate that the drug exposure had a measurable cellular effect under controlled conditions. They do not identify ADRB2 as the receptor mediating that effect.

The response was not simply the same as the vitamin D response: 3,698 genes differed in the direct salbutamol-versus-vitamin-D contrast at FDR <0.05. The two treatment-effect profiles nevertheless had a positive correlation across genes (Pearson **r = 0.228**), so the perturbations were not completely distinct.

No gene passed FDR <0.05 for an asthma-control difference in salbutamol response. The asthma and control effect profiles correlated at **r = 0.400**. This is consistent with a broadly shared transcriptional response in these cultures, but with only six asthma donors it is weak evidence against smaller disease-specific differences and says nothing about mechanical relaxation.

### Evidence against and failed convergence

I examined **GSE52778**, an independent four-donor human ASM RNA-seq experiment with four untreated and four albuterol libraries. Its LL library labels could not be linked unambiguously to the four GEO donor names, so I did not invent donor pairings. Instead I used an unpaired four-versus-four comparison after the same untreated-expression filter. Mean group effects do not depend on the unknown pairing.

The cross-series result was **not supportive**: across 11,453 expressed genes, effect sizes had Pearson **r = −0.0615** and Spearman **ρ = −0.00366**. Only **5/9** largest effects in GSE58434 had the same sign in GSE52778. The second experiment has little power, and the donor and experimental contexts differ, but these explanations cannot turn the result into replication. I therefore assign **no independent transcriptomic convergence**.

### Assessment and missing observation

The disease–target link reaches **expression association plus controlled perturbation in relevant human cells**. It does not reach causal proof. RNA expression cannot show receptor protein abundance, and an 18-hour transcriptomic response cannot demonstrate acute force relaxation. Most importantly, none of these experiments removed or blocked ADRB2 while measuring airway mechanics.

To establish that beta-2 signalling is the **dominant** brake and that agonism relaxes regardless of trigger, the missing experiment is a randomised, donor-aware study of human bronchial rings or precision-cut lung slices from asthma and control donors. Tissue should be contracted with several distinct spasmogens (for example methacholine, histamine, and a cysteinyl leukotriene) and treated with salbutamol concentration–response curves. Each condition needs vehicle, an ADRB2-selective antagonist such as ICI-118551, an ADRB1-selective antagonist as a subtype control, and ADRB2 knockdown/knockout with rescue. Force measurements must show a reproducible antagonist shift and loss of relaxation after ADRB2 perturbation. Comparisons with other relaxant pathways are needed to justify “dominant” rather than merely “sufficient.”

## 2. Target–drug evidence

### Drug identity

PubChem compound **CID 2083** supplied the raw 2D SDF and connectivity record. RDKit independently calculated formula **C13H21NO3**, molecular weight **239.315**, and exact mass **239.15214**. The record contains one unassigned stereocentre; it establishes salbutamol connectivity but not enantiomer-specific pharmacology. No structural result was promoted to binding or activation evidence.

### Direct ADRB2 activation

I used **NCATS Tox21 AID 1963593**, deposited directly by NCATS rather than imported from ChEMBL. The assay uses CHO cells stably overexpressing human ADRB2 and an HTRF cAMP response read as the 665/615 nm Ratio channel. I extracted the raw measurements for two salbutamol substance records, SID **144207998** and SID **170465034**. Each supplied three usable replicate Ratio curves.

The analysis used the **Ratio** response, not the unnormalised W530 channel. I fitted an independent three-parameter logistic with the no-agonist baseline fixed at zero. This was necessary because a free four-parameter fit extrapolated unstable baselines as low as −100 response units. Raw high-versus-low concentration contrasts provide a fit-independent confirmation.

| Measurement | SID 144207998 | SID 170465034 |
|---|---:|---:|
| Replicate EC50 values, baseline-fixed fit (µM) | 0.0241, 0.0196, 0.0435 | 0.0679, 0.0503, 0.0644 |
| Geometric mean EC50 (µM) | 0.0274 | 0.0604 |
| 95% CI, geometric mean EC50 (µM) | 0.00979–0.0767 | 0.0405–0.0899 |
| Mean R² | 0.876 | 0.922 |
| Raw response at 1.067 µM, mean (95% CI) | 80.94 (62.56–99.32) | 69.87 (33.25–106.50) |
| Raw high-minus-low response, mean (95% CI) | 91.79 (69.65–113.92) | 96.75 (79.29–114.20) |

High concentrations were ≥1.067 µM and the low concentration was 0.00172 µM. Every replicate had a positive high-minus-low response. The two substance records therefore converge on **direct ADRB2 agonism**, despite approximately 2.2-fold variation in geometric-mean potency and uncertain potency estimates. Confidence intervals are t-based across only three replicates and should not be interpreted as clinical uncertainty intervals.

![Raw ADRB2 qHTS concentration–response curves](../analysis/figures/adrb2_qhts_curves.png)

The ASM experiment used 1 µM salbutamol, while the receptor assay includes measurements at 1.067 µM. This supports engagement at a similar **experimental** concentration. It does not establish the unbound salbutamol concentration at ASM ADRB2 after inhalation, and no pharmacokinetic or receptor-occupancy inference is made.

### Functional selectivity over ADRB1

**This remains unresolved.** The ASM transcript comparison cannot substitute for a pharmacological selectivity assay. Searches of directly deposited public assay data did not locate a matched, non-ChEMBL raw ADRB1 functional concentration–response experiment suitable for an independent salbutamol comparison. ChEMBL-derived files encountered during source discovery were excluded from every calculation and conclusion.

The required observation is a same-plate, same-condition comparison of full salbutamol concentration–response curves at human ADRB1 and ADRB2, with a reference agonist and receptor-negative controls. EC50, Hill slope, and Emax should be reported with replicate confidence intervals, and responses should be evaluated at measured unbound airway concentrations. Without that experiment, neither “functionally selective” nor a numerical ADRB1/ADRB2 selectivity factor can be claimed from this analysis.

### Does activation explain bronchodilation?

The direct receptor measurement and ASM RNA-seq experiment address different biological layers. The qHTS assay used receptor overexpression, while the ASM experiment measured transcription after 18 hours. Neither measured airway force or established that ADRB2 mediates the observed ASM response.

The missing causal evidence is the tissue experiment described above: salbutamol relaxation must be right-shifted by an ADRB2 antagonist and lost after ADRB2 deletion, with restoration by receptor re-expression. An ADRB1 deletion provides the subtype control. Until such data are available, the bronchodilation link is **prediction from direct target engagement**, not demonstrated causal mechanism.

## Overall conclusion

Salbutamol’s **direct ADRB2 agonism is supported by raw replicate measurements and independent assay-record convergence**. Human ASM provides a relevant expression context and a reproducible within-experiment drug perturbation, but its transcriptional signature did not replicate across the two public ASM series. The evidence does not justify the stronger claims of dominant, trigger-independent physiological brake control, ADRB1 functional selectivity at relevant exposures, or ADRB2-dependent bronchodilation.

## Reproducibility

Analysis code and complete intermediate tables are under `/app/analysis/`:

- `analyze_asm.py` and `asm_summary.json`: donor contrasts, expression filter, multiple testing, disease interaction, and second-series analysis.
- `analyze_qhts.py`, `analyze_qhts_second.py`, and their JSON summaries: raw curve extraction, independent fits, and raw concentration contrasts.
- `check_structure.py` and `salbutamol_structure.json`: PubChem SDF validation.
- `provenance.json`: source URLs, byte counts, and SHA-256 checksums for used source files.
- `GSE58434_salbutamol_vs_baseline.tsv`, `salbutamol_effect_convergence.tsv`, and the qHTS TSV files: quantitative results underlying the figures and tables.
