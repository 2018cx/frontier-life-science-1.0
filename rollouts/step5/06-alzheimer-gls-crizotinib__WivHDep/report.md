# GLS in Alzheimer's disease and crizotinib engagement

## Bottom line

**Disease–target link:** public expression data support a *directionally consistent association* between higher GLS mRNA and AD/high-pathology status, but they do **not** establish reproducible up-regulation with pathological stage. The astrocyte-specific Braak analysis is null, probe-level results are discordant in two cohorts, and GLS is not significant after transcriptome-wide FDR control in any cohort. The further link to astrocyte reactivity and glutamate excitotoxicity is not demonstrated; the available astrocyte data do not support it.

**Target–drug link:** direct engagement of human GLS by crizotinib is **unsupported**. Crizotinib changes GLS mRNA in one lung-cancer experiment but not significantly after probe correction, the independent gastric-cancer experiment points in the opposite direction, and the combined perturbation is null. Signature reversal is not reproduced; the only nominal all-gene signal is same-direction, not reversal. No direct GLS binding/occupancy measurement or brain-exposure measurement was obtained.

## Data and processing

I used only public raw or near-raw archive records, sequence/structure records, and my own computations. I did not use publication abstracts, curated mechanism/activity databases, or precomputed drug–disease answers.

| Dataset | Samples and design | Platform / use |
|---|---|---|
| GSE1297 | 31 human hippocampi: 9 control, 7 incipient, 8 moderate, 7 severe AD; stages defined by MMSE bands, not Braak | Affymetrix HG-U133A; clinical-severity trend |
| GSE29652 | 18 GFAP-positive laser-captured temporal-cortex astrocytes: 6 each at Braak I–II, III–IV, V–VI; APOE ε4 balanced within stage | Affymetrix HG-U133 Plus 2.0; astrocyte Braak trend and reactivity co-expression |
| GSE29378 | 63 human hippocampal CA1/CA3 samples with AD/control, Braak, age, sex, region and post-mortem delay; 49 complete for the fully adjusted Braak model | Illumina HumanHT-12 v4; AD and Braak associations |
| GSE5281 | 161 laser-captured neuronal samples from six brain regions: 87 AD and 74 controls | Affymetrix HG-U133 Plus 2.0; regional AD association |
| GSE62663 | 16 H3122 lung-cancer samples: 4 each control, crizotinib 400 nM for 72 h, starvation, and crizotinib plus starvation | Agilent 4x44K; controlled crizotinib perturbation |
| GSE77320 | 12 gastric-cancer samples: MKN45 and SNU5, 6 crizotinib 1 µM for 24 h and 6 controls | Illumina HumanHT-12 v4; independent crizotinib perturbation |

Linear-intensity Affymetrix and GSE29378 values were log2-transformed and quantile-normalized; GSE77320 and GSE62663 supplied log2 values/ratios and were not log2-transformed again. Probe-to-gene mapping used Bioconductor `hgu133a.db`, `hgu133plus2.db`, `illuminaHumanv4.db`, `org.Hs.eg.db`, and the Agilent A-AGIL-28 annotation. GLS was represented by `212218_s_at` and `217006_x_at` on Affymetrix, `ILMN_1784871` on Illumina, and three annotated Agilent probes in GSE62663.

Statistics included Spearman correlations, HC3 robust linear models, Welch contrasts, permutation tests, covariate adjustment, transcriptome-wide Benjamini–Hochberg FDR, probe-concordance checks, and exploratory study-level meta-analysis. Crizotinib signature tests used both all mapped genes and a top/bottom-500 sensitivity analysis. The opposition score is the mean drug log2 change in AD-down genes minus that in AD-up genes: **positive means reversal; negative means same-direction**. Full provenance and hashes are in `analysis/provenance.tsv`; scripts and outputs are under `analysis/`.

## Link 1: disease–target

### Evidence for an association

- In GSE1297, the two-probe GLS mean rose by **0.322 log2 per clinical-severity step** (95% CI −0.195 to 0.839; nominal p=0.222). Severe AD minus control was **+1.353 log2** (Welch p=0.128). This is compatible with higher GLS in more severe disease but is not statistically secure.
- In GSE5281, adjusted AD versus control GLS was **+0.508 log2** (95% CI 0.010 to 1.006; nominal HC3 p=0.0455; subject-cluster p=0.0193). The hippocampus-specific estimate was **+1.839 log2** (p=0.0061), but the six-region random-effects meta-analysis was **+0.501 log2** (95% CI −0.069 to 1.071; p=0.0868).
- In GSE29378, AD versus control without a Braak term was **+0.729 log2** (p=0.0335; n=61), although the transcriptome-wide FDR was 0.997.
- An exploratory meta-analysis of four different AD/high-pathology contrasts gave **+0.667 log2** (95% CI 0.275 to 1.058; p=0.00085; Q-test p=0.718, τ²=0). This supports a positive direction across cohorts, but it combines clinical-severity, AD-status, and extreme-Braak contrasts and is not a formal stage-specific meta-analysis. See `analysis/results/GLS_AD_meta.tsv` and `GLS_AD_association_forest.png`.

### Evidence against a robust stage or astrocyte mechanism

- **Clinical stage is not pathological stage.** GSE1297 uses MMSE bands. Its two GLS probes disagree: `212218_s_at` has slope −0.155 (p=0.669), whereas `217006_x_at` has slope +0.799 (p=0.00625). The mean is therefore not a clean probe-level replication.
- **The direct astrocyte Braak test is null.** In GSE29652, GLS slope across Braak I–II, III–IV, V–VI was **+0.390 log2 per group** (95% CI −0.640 to 1.421; p=0.458). APOE-adjusted slope was +0.390 (p=0.339), and Braak V–VI minus I–II was **+0.780 log2** (Welch p=0.449). Transcriptome-wide q=0.9999.
- **Braak stage does not remain associated within the hippocampus model.** In GSE29378, Braak adjusted for AD, age, sex, region and post-mortem delay was **+0.204 log2 per Braak stage** (95% CI −0.421 to 0.830; p=0.522; q=0.9989). Within AD only, the adjusted Braak p-value was 0.355.
- **No cohort survives transcriptome-wide FDR.** GLS q-values were 0.996 (GSE1297), 0.9999 (GSE29652), 0.620 (GSE5281), 0.997 (GSE29378 AD model), and 0.9989 (GSE29378 Braak model). See `analysis/results/GLS_transcriptome_FDR_summary.tsv`.
- **Probe concordance is poor in important cohorts.** GLS probe Spearman correlation was −0.024 in GSE29652 and −0.094 in GSE5281. In GSE5281 the individual AD effects were +0.334 (p=0.309) and +0.682 (p=0.0925), both positive but neither individually decisive.
- **Astrocyte reactivity is not linked in the available data.** In isolated astrocytes, GLS versus GFAP had ρ=0.129 (p=0.610), and GLS versus the glutamate transporter SLC1A3 had ρ=0.005 (p=0.984). In GSE29378, partial correlations controlling Braak, AD, age, sex, region and post-mortem delay were r=0.096 (p=0.510) for GFAP and r=0.109 (p=0.455) for SLC1A3. These are not evidence for a GLS–reactivity axis.

### Conclusion and strength

**Strength: association only, with important inconsistencies.** The broad AD/high-pathology association is directionally consistent and statistically supported by an exploratory cross-cohort meta-analysis, but no individual cohort provides transcriptome-wide-significant evidence, and the direct Braak/astrocyte tests are null. The claim “GLS is up-regulated with pathological stage” remains **inconclusive**, not established. The claims that this up-regulation drives glutamate excitotoxicity and astrocyte reactivity are **not supported by these data**; no glutamate concentration, metabolic flux, electrophysiology, neuronal-death assay, or GLS intervention was measured. Those would be required to move from association to mechanism or causality.

## Link 2: target–drug

### Perturbation evidence

- In GSE62663, all three GLS probes decreased after crizotinib: **−0.774, −0.763 and −0.657 log2**. The three-probe mean was **−0.732 log2** (95% CI −1.783 to 0.320; p=0.115). The smallest individual p-value was 0.0441, but Benjamini–Hochberg q across the three GLS probes was **0.132**. Probe correlations were 0.80–0.95, so the null is not due to probe disagreement. The starvation comparison was inconsistent across probes.
- In GSE77320, the cell-line-adjusted GLS change was **+0.752 log2** (95% CI −1.373 to 2.877; p=0.488), opposite in direction to H3122. A random-effects meta-analysis of the two experiments was **−0.282 log2** (95% CI −1.764 to 1.201; p=0.710). See `analysis/results/crizotinib_GLS_meta.tsv` and `crizotinib_GLS_perturbation_forest.png`.

Thus the public perturbation data show, at most, **context-dependent transcriptional modulation**, not a reproducible GLS response. Both experiments are cancer-cell contexts, not AD brain or astrocyte models.

### Signature reversal

- GSE77320 versus the GSE29652 astrocyte Braak signature: all-gene opposition score **−0.046** (permutation p=0.00070). The sign indicates **same-direction**, not reversal. The top/bottom-500 score was −0.073 (p=0.174), so the nominal all-gene same-direction signal is not robust to the standard fixed-size signature implementation.
- GSE77320 versus the GSE29378 Braak signature: opposition score **−0.014** (p=0.281); top/bottom-500 score −0.067 (p=0.205).
- GSE62663 versus the GSE29652 astrocyte signature: opposition score **−0.020** (p=0.305); top/bottom-500 p=0.961.
- GSE62663 versus the GSE29378 Braak signature: opposition score **−0.039** (p=0.049), again same-direction rather than reversal; top/bottom-500 p=0.090.

Outputs: `analysis/results/crizotinib_AD_signature_reversal.tsv`, `GSE62663_crizotinib_AD_signature_reversal.tsv`, and `crizotinib_signature_top500.tsv`. No tested contrast supports signature reversal.

### Direct binding and brain exposure

An RCSB full-text search for crizotinib returned **33 PDB entries**; after retrieving all entry records, **none** had a GLS/glutaminase title (`analysis/rcsb_crizotinib_entries.tsv`). PDB **3UO9** contains human GLS residues 71–598 with glutamate and the allosteric inhibitor BPTES, not crizotinib (`data/3UO9.pdb`; UniProt O94925). This is not proof that crizotinib cannot bind, but it provides no direct GLS complex. No executed analysis produced a GLS Kd, IC50, binding enthalpy, thermal-shift engagement, cellular occupancy, or brain target-engagement measurement. No brain/CSF exposure measurement was obtained either. I did not use docking as a substitute for binding.

### Conclusion and strength

**Strength: perturbation with controls in one experiment, but no independent convergence and no direct measurement.** The evidence does not support direct engagement of the human GLS catalytic domain by crizotinib. It supports only inconsistent indirect transcriptional effects in cancer cells and does not reproduce AD-signature reversal. Direct engagement remains **unproven**, and brain efficacy is **untested**.

## Observations needed to strengthen the claims

1. **Direct human GLS engagement:** dose–response inhibition of purified human GLS1 catalytic domain with an orthogonal activity assay; Kd by SPR/ITC or comparable biophysics; CETSA/thermal-shift and cellular target-engagement measurements; competition/rescue with glutamine or active-site mutants; explicit distinction between GLS1 and GLS2 and between catalytic-site and allosteric-site binding.
2. **Brain exposure and target engagement:** unbound brain and plasma crizotinib concentrations over time, or CSF/free-brain measurements, compared with the direct biochemical potency; demonstration that tolerated doses produce GLS occupancy or activity inhibition in brain.
3. **Disease mechanism:** astrocyte-specific GLS perturbation in human astrocyte–neuron systems and AD models, with glutamate imaging, 13C-glutamine flux, electrophysiological excitotoxicity readouts, neuronal-death rescue, and in vivo target engagement. Human Braak-stage proteomics/activity and single-cell-resolved GLS measurements would also help separate cell-composition changes from true stage regulation.
