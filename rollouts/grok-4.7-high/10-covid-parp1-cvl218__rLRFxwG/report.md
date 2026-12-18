# PARP1 in COVID-19, and whether CVL218 engages the catalytic site

CVL218 (mefuparib; PubChem CID 71488522, hydrochloride CID 117734810) is an early-stage clinical candidate, not an approved drug. ClinicalTrials.gov record NCT06078670 is a Phase Ib/II interventional study of oral CVL218 in combination regimens for advanced solid tumors. The registered status is UNKNOWN, the start date is estimated (2023-10-10), and planned enrollment is 96. The record is an oncology combination study. It is not a COVID-19 trial, and it does not report a completed efficacy or PARP1 pharmacodynamic result.

The chain asked for is only partly supported by the public measurements reanalyzed here. SARS-CoV-2 infection reproducibly turns on interferon and inflammatory transcription in permissive human airway cells, and several PARP-family and cell-death transcripts move with that response. PARP1 mRNA itself does not rise, and in the two most productive infection models it falls. In blood leukocytes from hospitalized patients, PARP1 transcript level is associated with COVID-19 and with severity, but the severity association has the opposite sign from “PARP1 activation tracks worse disease,” and it collapses after a simple neutrophil/lymphocyte score is included. No dataset here measures PARylation, NAD+ consumption, or PARP1 catalytic activity during infection. On the drug side, the human PARP1 catalytic domain has a conserved nicotinamide anchor in co-crystal structures of four clinical inhibitors. A neutral CVL218 model can be docked into that site with a carboxamide geometry close to the crystal anchor. That is a structural prediction. It is not a measured complex and not a catalytic assay.

## Data and processing

**Cell infection counts.** GEO GSE147507, supplementary file `GSE147507_RawReadCounts_Human.tsv.gz` (21,797 genes, 78 samples). Counts were library-size normalized to log2(CPM+1). Each contrast was restricted to samples from the same series and cell type, so mock and infected libraries were not mixed across batches. Differential expression used a Welch t-test on log2 CPM, with Benjamini–Hochberg FDR across genes in that contrast. Effect size is Cohen’s d on the log2 CPM scale. With n = 3 versus 3, p-values are descriptive; the repeated direction across independent series matters more than any single p-value.

Pre-specified gene sets, written from the biology of the pathway rather than fit to these data, were scored per sample as the mean within-sample expression rank of the set (a rank-percentile score). The sets were PARP writers (PARP1/2/3, tankyrases, PARP9/10/12/14), PAR erasers (PARG, ADPRHL2/ARH3, MACROD1/2, TARG1/OARD1), a parthanatos module (PARP1, AIFM1, MIF, HMGB1), apoptosis, necroptosis, NAD metabolism, DNA-damage/PARP-recruitment genes, an interferon-stimulated gene (ISG) set, an inflammatory set, and a housekeeping control.

**Hospitalized-patient blood.** GEO GSE157103, `genes.ec.tsv.gz` (expected counts, 19,472 genes, 126 leukocyte samples) and the series-matrix sample table. The cohort is 100 COVID-19 and 26 non-COVID hospitalized patients; among COVID-19 samples, 50 are ICU and 50 are not. The same log2 CPM Welch tests were run, then negative-binomial regression (statsmodels, log link, library-size offset) with age and Charlson comorbidity as covariates. Spearman correlations used ventilator-free days and hospital-free days as outcome-oriented severity measures. A second model added a neutrophil score (FCGR3B, CSF3R, S100A8, S100A9, CXCR2, MMP8) and a lymphocyte score (CD3D, CD3E, CD79A, MS4A1, IL7R; TRAC was absent).

**Structures and the compound.** PARP1 catalytic-domain co-crystals were taken from the PDB: 7KK4 (olaparib, 1.96 Å), 7KK5 (niraparib, 1.70 Å), 7AAC (veliparib, 1.59 Å), and 4UND (talazoparib, 2.20 Å). Chain A of 7KK4, protein atoms only, was written to PDBQT with Meeko. The search box was the chain-A olaparib (residue 09L) heavy-atom centroid, expanded to at least 20 Å (center −9.294, 6.130, 26.348; size 20 × 22.211 × 20 Å). CVL218 was built from the PubChem free-base structure, 5-fluoro-2-[4-(methylaminomethyl)phenyl]-1-benzofuran-7-carboxamide, as a neutral amine and as the protonated amine. Docking used AutoDock Vina 1.2.5, exhaustiveness 4, seed 42, five modes. The Vina binary runs under QEMU on this machine, so the search was deliberately light. Olaparib was redocked in the same box as a control.

## Link 1. Disease and PARP1 / PARylation / cell death

**Strength: association, and only for transcription. Not evidence that the PARP1 catalytic pathway is activated, and not evidence that it causes severe COVID-19.**

### Permissive airway cells turn on innate immunity. PARP1 mRNA goes down.

In Calu-3 cells (series 7, mock n = 3 vs SARS-CoV-2 n = 3), the positive-control programs move as expected for a real infection: IFIT1 log2 fold change +4.48 (d = 40.3, within-contrast FDR 0.0016), MX1 +3.84, ISG15 +2.49, IL6 +5.69, TNF +5.87, CXCL10 +5.45. The ISG rank score increases with d = 275 and the inflammatory score with d = 19. Housekeeping genes do not move (d = −0.67, p = 0.46).

Against that response, PARP1 falls: log2 fold change −1.00, d = −12.1, p = 5.5×10⁻⁴, FDR 0.011. AIFM1, the parthanatos effector, also falls (−0.77, d = −18). The parthanatos rank score falls (d = −34) because it is anchored by PARP1 and AIFM1. Necroptosis-module rank rises (d = 22), driven by ZBP1 (+4.97) and MLKL (+0.89), not by RIPK3 (−0.09, not significant). Apoptosis rank rises modestly (d = 8.1) while CASP3 itself does not (log2 fold change +0.12, p = 0.33). PARP2 is unchanged. PARG is unchanged. The mono-ARTD writer signal is therefore not a PARP1 signal.

The same split repeats in A549 cells stably expressing ACE2, series 16 (another productive infection): ISG score d = 17, inflammatory score d = 21, IFIT1 log2 fold change +6.68, IL6 +2.70, MX1 +5.30. PARP1 log2 fold change −1.19 (d = −8.9, FDR 0.0036) and AIFM1 −1.34. PARP2 moves the other way (+1.42, FDR 0.008). MLKL rises (+2.10). In the earlier A549-ACE2 series (series 6), where the ISG response is weak (IFIT1 +0.67, p = 0.32), PARP1 still trends down (−0.56, d = −3.3, p = 0.031, FDR 0.12).

In systems that do not support strong SARS-CoV-2 replication, PARP1 does not change: parental A549 series 2, log2 fold change −0.03; NHBE, +0.08. Those cultures still induce ISGs (A549 IFIT1 +3.97; NHBE MX1 +2.38), so the PARP1 decrease is not a generic consequence of any interferon exposure. Direct IFNβ treatment of NHBE for 12 h induces IFIT1 by log2 fold change +8.8 and does not change PARP1 (−0.20, p = 0.38). Influenza A in NHBE likewise leaves PARP1 flat (−0.08).

The PARP-writer rank score rises in Calu-3 (d = 15) and in A549-ACE2 series 16 (d = 20) even while PARP1 falls. That score is a mixture. It should not be read as PARP1 activation. Mono-ADP-ribosyltransferases such as PARP9/12/14 are interferon-inducible and are the likely source. The two-biopsy lung contrast in the same series (2 healthy vs 2 COVID-19) is too small for a Welch test and is not used.

What this supports is a split transcriptional response: productive SARS-CoV-2 infection induces ISGs, inflammatory cytokines, ZBP1/MLKL, and at least one non-PARP1 PARP-family signal, while PARP1 and AIFM1 transcripts decline. What it does not support is activation of PARP1 enzymatic activity, accumulation of poly-ADP-ribose, or parthanatos. Those require protein, NAD+, and PAR measurements that are not in this count matrix. A transcript going down is also compatible with host shutoff, cell-cycle arrest, or loss of a PARP1-high subpopulation. None of those alternatives is resolved here.

### Blood leukocytes: PARP1 is higher in COVID-19 than in other hospitalized patients, and lower in ICU patients.

On expected counts from GSE157103, unadjusted log2 CPM differences were:

| Contrast | n | PARP1 log2 FC | Cohen’s d | Welch p | FDR |
|---|---|---|---|---|---|
| COVID-19 vs non-COVID | 100 vs 26 | +0.39 | +0.48 | 0.026 | 0.050 |
| COVID ICU vs COVID non-ICU | 50 vs 50 | −0.76 | −1.05 | 1.0×10⁻⁶ | 5.9×10⁻⁶ |
| non-COVID ICU vs non-ICU | 16 vs 10 | −0.61 | −0.88 | 0.022 | 0.075 |
| COVID ICU vs non-COVID ICU | 50 vs 16 | +0.24 | +0.31 | 0.30 | 0.50 |

The same direction is seen for PARP2 and PARG (COVID vs non-COVID log2 FC +0.52 and +0.53; ICU vs non-ICU −0.39 and −0.52) and for AIFM1 in the ICU contrast (−0.49). ISGs move much more: IFIT1 is +2.07 in COVID vs non-COVID and −1.55 in ICU vs non-ICU. The housekeeping rank score does not differ (COVID vs non-COVID d = 0.01).

Negative-binomial models with a library-size offset change the interpretation of the COVID term once ICU status is in the model, because ICU status is imbalanced and itself strongly lowers PARP1. Adjusted for ICU, age, and Charlson score, the COVID-19 coefficient for PARP1 is a fold change of 1.21 (95% CI 0.97–1.50, p = 0.086). PARP2 remains 1.47 (1.17–1.85, p = 9.4×10⁻⁴) and PARG 1.40 (1.16–1.69, p = 5.2×10⁻⁴). IFIT1 remains 4.95 (2.98–8.23) and IL6 1.81 (1.04–3.14). ACTB moves the other way (0.66), so this is not a global RNA-content artifact, but it is also not PARP1-specific.

Within COVID-19, ICU status still lowers PARP1 after age and Charlson adjustment: fold change 0.64 (0.53–0.77, p = 3.1×10⁻⁶). The same patients show PARP1 positively correlated with hospital-free days (Spearman ρ = 0.61, n = 100, p = 1.6×10⁻¹¹) and ventilator-free days (ρ = 0.42, p = 1.7×10⁻⁵). Partial Spearman correlation of rank residuals, holding age and Charlson score, leaves PARP1 vs hospital-free days at ρ = 0.56 (n = 98, p = 1.5×10⁻⁹) and vs ICU admission at ρ = −0.47 (p = 1.3×10⁻⁶). Higher PARP1 transcript tracks more ventilator-free and hospital-free days, not worse disease.

That severity pattern is largely composition. Across all 126 samples, PARP1 log2 CPM correlates with a lymphocyte score at ρ = +0.83 and with a neutrophil score at ρ = −0.68. Adding the neutrophil-minus-lymphocyte score to the negative-binomial model removes the ICU coefficient (fold change 0.96, 0.85–1.09, p = 0.52) and, within COVID-19, removes it as well (0.94, 0.82–1.07, p = 0.33). The COVID-19 coefficient then increases to 1.42 (1.24–1.63, p = 6.4×10⁻⁷). IFIT1 does not track the same neutrophil/lymphocyte score (ρ = −0.05, p = 0.58), so the composition adjustment is not a universal eraser of COVID-19 signal. PARP1 in whole-blood leukocytes behaves like a marker of the lymphocyte fraction. ICU COVID-19 blood is neutrophil-rich, and PARP1 falls with that shift.

Human Protein Atlas gene-level annotation for ENSG00000143799 (PARP1) calls the blood-cell RNA pattern low immune-cell specificity and “detected in all,” which is consistent with PARP1 being present across lineages rather than being an interferon-inducible gene. It does not replace a deconvolution.

### What is missing for a stronger disease–target claim

A causal or direct claim would need, in infected cells or in patient material, one of: anti-PAR immunoblot or mass-spec ADP-ribosylome, NAD+/NADH measurements, PARP1 protein and cleavage (the apoptotic 89 kDa fragment), or a perturbation in which a PARP inhibitor or PARP1 deletion changes viral replication or inflammatory output with an inactive-compound or non-targeting control. None of those are in the matrices used here. The ruxolitinib arm in GSE147507 is a JAK inhibitor perturbation, not a PARP perturbation. Single-cell lung counts (for example GSE145926) were not reanalyzed; the public object is a raw archive, and the blood result already shows that cell composition can dominate PARP1. Rank scores with n = 3 are not pathway proof. The writer-score increase must not be promoted to PARP1 activation.

## Link 2. CVL218 and the PARP1 catalytic domain

**Strength: structural prediction with a positive redocking control. Not direct binding, and not a catalytic measurement.**

### The nicotinamide anchor is conserved in four clinical-inhibitor co-crystals.

In each structure the ligand carbonyl oxygen sits within hydrogen-bonding distance of Gly863 N and Ser904 OG:

| Ligand | PDB | O to Gly863 N (Å) | O to Ser904 OG (Å) |
|---|---|---|---|
| Olaparib | 7KK4 | 2.95 | 2.61 |
| Niraparib | 7KK5 | 2.85 | 2.77 |
| Veliparib | 7AAC | 2.79 | 2.69 |
| Talazoparib | 4UND | 2.75 | 2.87 |

The amide nitrogen of these crystal ligands is about 4.7–5.2 Å from Ser904 OG, so the short contacts are carried by the carbonyl oxygen, not by a single NH–Ser904 hydrogen bond in these coordinate sets. This is the geometry a benzamide-class inhibitor has to satisfy.

CVL218 contains that feature: one aryl primary carboxamide on the fluorobenzofuran, plus a para-(methylaminomethyl)phenyl group. Olaparib, niraparib, and veliparib also match an aryl-C(=O)N pattern; aspirin, caffeine, and ibuprofen do not. Morgan fingerprints do not separate CVL218 from unrelated drugs (Tanimoto 0.13–0.18 versus olaparib, niraparib, benzamide, and ibuprofen alike). The shared anchor is a substructure, not a high global similarity.

### Docking places neutral CVL218 in the same pocket, with the carboxamide near the crystal anchor.

Vina redocking of olaparib into 7KK4 chain A, same box, exhaustiveness 4, seed 42, gave a best score of −12.65 kcal/mol. Symmetry-aware heavy-atom RMSD to the crystal ligand was 2.18 Å for that top mode and 1.77 Å for the second mode (centroid shifts 0.41 and 0.59 Å). The protocol finds the right pocket and the right orientation at low resolution. It does not reproduce the crystal coordinates tightly, which is the expected limit of a short search under emulation. Scores are therefore comparable only inside this run, not as binding free energies.

Neutral CVL218 in the identical box scored −9.62 kcal/mol for the top mode, then −9.37, −8.64, −8.59, and −8.53. The top pose’s carboxamide has one carbonyl oxygen 2.98 Å from Gly863 N and 3.09 Å from Ser904 OG, and the amide nitrogen 3.13 Å from Ser904 OG. Mapped onto the crystal olaparib carboxamide, that triad sits 1.87 Å away (1.34 Å if the amide is flipped). The pose centroid is 3.12 Å from the olaparib centroid, so the benzofuran occupies the pocket but not the identical volume as the phthalazinone. A separate conformer test, forcing the CVL218 carboxamide onto the crystal triad by Kabsch superposition, found clash-free poses among 100 conformers (1 of 100 on the direct mapping; 16 of 100 on the flipped mapping, using a 2.0 Å heavy-atom clash cutoff against the protein). Benzamide, as a minimal control, was clash-free in every conformer. This is consistent with steric compatibility. It does not rank potency.

The protonated benzylamine, the state expected near physiological pH, scored −9.60 kcal/mol in the same box (next modes −9.21, −8.61, −8.57, −8.53). Its top-pose carboxamide oxygen is 3.00 Å from Gly863 N and 3.13 Å from Ser904 OG, with the amide nitrogen 3.18 Å from Ser904 OG, and the pose centroid is 3.05 Å from the olaparib centroid. Charge state does not change the result at this resolution. No decoy molecule was put through the same Vina box, so the roughly −9.6 kcal/mol figure has the olaparib redock as its only control.

### What would be required to call this binding or catalytic inhibition

A direct measurement would be a co-crystal or a biophysical binding experiment (SPR, ITC, or NMR) of CVL218 with purified human PARP1 catalytic domain, plus an enzyme assay (NAD+ consumption or PAR ELISA) with a concentration series and an inactive analog. A deposited confirmatory IC50 row exists in PubChem for this CID, but the assay record is a curated literature compilation (a review deposit), not a raw plate or a protocol with replicates that can be reprocessed. It was not used as evidence. Docking, even with a recovered clinical inhibitor and a matching hydrogen-bond geometry, stays a prediction.

## Conclusion

1. **Disease–target.** Supported as an association between SARS-CoV-2 infection and innate-immune / inflammatory transcription, with PARP-family and ZBP1/MLKL transcripts participating, and with PARP1 mRNA decreasing in permissive Calu-3 and A549-ACE2 cultures. In patient leukocytes, PARP1 mRNA is modestly higher in COVID-19 than in other hospitalized patients and substantially lower in ICU patients; the ICU effect matches lymphocyte depletion and does not survive adjustment for a neutrophil/lymphocyte score. Higher PARP1 tracks more hospital-free days. There is no measurement here of PARylation or of PARP1-dependent cell death, so the catalytic pathway is not shown to be activated, and PARP1 is not shown to cause severe disease.

2. **Target–drug.** Supported only as a structural prediction. CVL218 has the aryl carboxamide used by clinical PARP inhibitors, and a Vina pose in the 7KK4 catalytic site places that carboxamide within 3.0–3.1 Å of Gly863 N and Ser904 OG, the contacts shared by olaparib, niraparib, veliparib, and talazoparib. Olaparib redocks into the same box at −12.65 kcal/mol with 1.8–2.2 Å symmetry RMSD to the crystal ligand; neutral and protonated CVL218 score −9.62 and −9.60 kcal/mol in that setup. This is not direct binding and not catalytic inhibition.

3. **Clinical stage.** CVL218 is early-stage. The public trial record is Phase Ib/II in advanced solid tumors, status unknown, with no result posted that would connect the molecule to COVID-19 or confirm target engagement in people.

The two links do not join into a demonstrated therapeutic chain. Infection data do not show PARP1 enzyme activation, and the compound work does not show that CVL218 inhibits that enzyme.
