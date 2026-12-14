# EGFR dependency in EGFR-mutant lung adenocarcinoma and osimertinib engagement

## Bottom line

The public data support both links, but not at the same evidentiary level.

| Link | Strongest evidence obtained | Strength | Boundary of the claim |
|---|---|---|---|
| EGFR exon 19 deletion/L858R → EGFR dependency in lung adenocarcinoma | CRISPR and RNAi perturbations with essential/nonessential controls, mutation-stringent cohorts, covariate adjustment, sensitivity analyses, and cross-modality convergence | **Moderate-strong perturbation-with-controls evidence; not causal proof** | The data show enriched EGFR dependency in mutant lines, but do not prove that introducing either mutation is sufficient or that removing it is necessary in an isogenic background. |
| Osimertinib → direct EGFR engagement | Exact-osimertinib protein co-crystals, pocket contacts, and an explicit C797 covalent linkage in the L858R structure | **Direct measurement: strong** | A co-crystal establishes a bound pose and, where recorded, a covalent bond; it does not measure affinity or kinetic selectivity. |
| Osimertinib preference for disease-relevant mutants over wild-type EGFR | Cellular PRISM dose-response selectivity, especially for exon 19 deletions, plus structural pocket comparison | **Moderate for exon 19 deletion; incomplete for clean L858R; not absolute** | The only L858R line with a PRISM curve also carries T790M; WT-like lines can respond, and WT EGFR is itself engaged in structures. Matched biochemical WT/ex19del/L858R potency and covalent kinetics are missing. |

No curated target, mechanism-of-action, or activity field was used to select or score evidence. For PRISM, compound and control selection used names, doses, and perturbation type only; structural selection used the exact ligand identity and PDB records.

## Data, cohort definitions, and processing

### Primary data

| Data | Raw files used | Purpose |
|---|---|---|
| DepMap 24Q4 and 23Q4 public releases | `Model.csv`, `OmicsSomaticMutations.csv`, `CRISPRGeneEffect.csv`, `CRISPRGeneEffectUncorrected.csv`, `AvanaGuideMap.csv`, `ScreenSequenceMap.csv`, `AvanaLogfoldChange.csv`, `AvanaRawReadcounts.csv`, expression and copy-number matrices, Achilles control files | Mutation calls, CRISPR dependency, guide-level replication, expression/copy-number covariates, and controls |
| DEMETER2 public release | `D2_combined_gene_dep_scores.csv`, score SDs, `sample_info.csv`, Hart positive/negative controls | Orthogonal RNAi dependency measurement |
| PRISM Repurposing 19Q4 | Primary and secondary collapsed log-fold-change matrices, secondary replicate-level log-fold-change matrix, treatment metadata, cell-line metadata | Osimertinib dose-response and plate-matched DMSO/bortezomib controls |
| RCSB PDB | mmCIF files for 4ZAU, 6JXT, 6JWL, 6JX0, 6JX4, 6LUD, and 7K1H; CCD record for YY3 | Direct structural engagement and construct/sequence checks |
| UniProt | P00533 sequence and record | Authoritative EGFR residue numbering and sequence comparison |

The DepMap, PRISM, and DEMETER files were obtained from public Figshare mirrors. All **47/47** files with source MD5s matched (`analysis/tables/download_checksums.json`), including the 237,567,060-byte PRISM replicate-level matrix. RCSB and UniProt files are recorded with SHA256 hashes in `analysis/tables/source_manifest.json`.

### Cohort and mutation rules

The cohort was restricted to Oncotree lung adenocarcinoma models with dependency data, somatic-mutation profiling, expression/copy-number data, and no engineered-model flag. One model per patient was retained. Classic EGFR mutants were called from raw mutation fields using allele fraction ≥0.10 and depth ≥20: inframe deletions touching residues 746–759 or protein change L858R. The stringent WT-like group had no detected EGFR variant and EGFR copy number <2.5. This is a practical WT-like definition, **not sequence proof of wild-type EGFR**; low-frequency or subclonal variants can be missed.

For Avana, I used the four EGFR guides marked `UsedByChronos`, QC-passing non-drug-treated Avana sequences, and raw read counts as a guide-abundance check. Per-model guide LFC is the median across observed guide-sequence measurements. Chronos is the copy-number-corrected gene effect; the uncorrected effect was retained to diagnose copy-number masking.

### Statistics and controls

For each primary comparison I report the median difference, a 10,000-resample bootstrap 95% interval, a 20,000-permutation two-sided label-randomization p-value, Mann–Whitney p-value, and an oriented AUC in which more negative dependency scores are more mutant-like. Adjusted models used HC3 robust standard errors and included EGFR expression, log2 EGFR copy number, sex, and the first three transcriptome-wide principal components. Sensitivity analyses included leave-one-mutant-out, high-copy-number exclusion, exclusion of the L858R/T790M line, and alternative WT-like definitions. P-values are nominal; no multiplicity correction was applied, so greater weight is placed on consistency across orthogonal assays than on any single p-value.

## Link 1 — Do classic EGFR mutations create an EGFR dependency?

### Primary perturbation results

Negative scores indicate stronger dependency/growth inhibition after EGFR perturbation.

| Assay | Classic mutant / WT-like n | Median mutant | Median WT-like | Difference | Bootstrap 95% CI | Permutation p | Mann–Whitney p | Oriented AUC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| DepMap 24Q4 Chronos CRISPR | 3 / 41 | -1.480 | -0.194 | -1.287 | [-2.672, 0.137] | 0.00975 | 0.1306 | 0.772 |
| Avana EGFR guide LFC | 3 / 37 | -2.367 | -0.0364 | -2.331 | [-7.596, -1.538] | 0.00770 | 0.000810 | 0.982 |
| DEMETER2 RNAi | 5 / 42 | -0.830 | -0.00055 | -0.829 | [-1.164, -0.332] | 0.00280 | 0.000147 | 0.952 |

The mutant composition matters. In the 24Q4 CRISPR cohort, the two exon 19 deletion lines were HCC-827 (`p.E746_A750del`) and PC-14 (`p.E746_A750del`); the sole L858R line was NCI-H1975, which also carries `p.T790M`. In the larger RNAi cohort there were three exon 19 deletion lines and two L858R lines, one clean L858R (NCI-H3255) and one L858R/T790M (NCI-H1975). RNAi medians were -1.050 for exon 19 deletion (n=3) and -0.822 for L858R (n=2).

All three classic mutants in the guide-level CRISPR analysis had at least three of four EGFR guides depleted, compared with five of 37 WT-like lines. This guide coherence supports a real perturbation signal, but the five WT-like lines show that the phenotype is not exclusive.

### Covariate adjustment and controls

The unadjusted separation is clear, but adjusted estimates are imprecise because there are very few mutant models:

| Assay | Adjusted n | Classic-mutant coefficient | 95% CI | HC3 p |
|---|---:|---:|---:|---:|
| Chronos 24Q4 | 42 | -1.973 | [-4.071, 0.125] | 0.0653 |
| Avana guide LFC | 40 | -4.730 | [-12.241, 2.781] | 0.217 |
| DEMETER2 RNAi | 47 | -0.678 | [-1.382, 0.027] | 0.0593 |

The assay controls behaved as expected. Chronos essential-control medians were -1.039 in mutants and -0.994 in WT-like lines (Mann–Whitney p=0.0868), while nonessential controls were 0.00342 and -0.00458 (p=0.1306). DEMETER2 Hart positive controls were -0.979 and -0.980 (p=0.5799), and negative controls were 0.000847 and -0.005998 (p=0.8541). Thus the mutant/WT-like difference is not a global shift in screen dynamic range.

The 23Q4 release reproduced the Chronos direction and magnitude: median difference -1.345, permutation p=0.00640, adjusted coefficient -1.984 [-4.050, 0.081], p=0.0597. Because the same three mutant models recur, this is temporal stability, not an independent patient cohort.

### Evidence against, discordance, and sensitivity

- **Copy-number masking:** HCC-827 has EGFR copy number 28.264. Its Chronos score is only -0.131, but its median guide LFC is -1.635 and uncorrected Chronos effect is -1.109. Copy-number correction can therefore conceal guide-level dependency in a highly amplified mutant line.
- **A strong WT-like CRISPR counterexample:** NCI-H1666 has no detected EGFR variant and copy number 1.161, yet Chronos is -1.563 and guide LFC is -3.268. Its RNAi score is +0.249, so the modalities disagree in this line.
- **Non-mutant dependencies exist:** WT-like RNAi scores include COR-L105 -0.911, NCI-H1435 -0.856, and NCI-H2126 -0.729.
- **L858R/T790M influences the CRISPR result:** removing NCI-H1975 leaves two exon 19 deletion lines with Chronos median -0.805 versus -0.194 in WT-like lines, difference -0.612 and oriented AUC 0.659.
- **Cross-modality agreement is moderate, not complete:** RNAi versus CRISPR guide LFC has Spearman ρ=0.401 over 41 overlapping models.

![CRISPR and RNAi dependency convergence](../analysis/figures/egfr_dependency_convergence.png)

*The Avana panel uses a symmetric-log scale so the NCI-H1975 guide-LFC outlier does not compress the remaining points.*

### Strength of Link 1

**Perturbation with controls plus independent convergence: moderate-strong for an EGFR-mutant-associated dependency.** The direction recurs in Chronos, raw guide LFC, and RNAi, and the controls support assay validity. It is **not causal proof** that exon 19 deletion or L858R creates the dependency: there is no matched knock-in/knockout/rescue experiment, the clean L858R CRISPR sample is absent, and the WT-like group is not sequence-proven wild type.

The missing observation is an isogenic LUAD experiment in which EGFR exon 19 deletion or L858R is introduced into an EGFR-independent background and then removed/rescued, with EGFR dependency and viability measured across multiple guides and rescue controls. That would distinguish mutation causality from lineage, copy-number, and co-mutation associations.

## Link 2 — Does osimertinib directly engage EGFR, and is mutant selectivity supported?

### Exact ligand identity and direct structural engagement

The exact ligand component in the principal structures is YY3. Its CCD formula is C28H33N7O2 and its InChIKey is `DUYJMQONPNNFPI-UHFFFAOYSA-N`; PDB 6LUD explicitly titles the ligand osimertinib. I excluded structures using the reduced-acrylamide analog Q6K from exact-osimertinib claims.

| PDB | Construct/context | Resolution (Å) | Protein contacts ≤4 Å | C797 SG–ligand distance (Å) | Covalent record | Sequence caveat versus UniProt |
|---|---|---:|---:|---:|---|---|
| 4ZAU | WT-designated EGFR + AZD9291 | 2.800 | 10 | 3.350 | None | S695M |
| 6JWL | L858R EGFR + AZD9291 | 2.551 | 12 | 1.801 | C797–YY3 | V599A and L858R |
| 6JXT | WT-designated EGFR + AZD9291 | 2.307 | 15 | 1.801 | C797–YY3 | V599A, E865A, E866A, K867A |
| 6LUD | L858R/T790M/C797S EGFR + osimertinib | 2.050 | 15 | Not applicable | None | Multiple construct changes including C797S |

In 4ZAU, osimertinib occupies the ATP pocket with M793 at 3.038 Å and C797 at 3.272 Å, but no covalent linkage is recorded. In 6JWL, the acrylamide carbon is 1.801 Å from C797 SG and the mmCIF file contains an explicit C797–YY3 covalent record. The C797S structure 6LUD retains 15 pocket contacts without a covalent bond, supporting noncovalent binding when the covalent residue is absent. T790M structures 6JX0 and 6JX4 also contain C797–YY3 covalent records at 1.795 and 1.811 Å, respectively.

These are **direct measurements of a bound pose and covalent linkage**, not docking predictions. They establish direct EGFR engagement strongly. They do not by themselves establish affinity, residence time, or mutant-over-WT potency.

### Structural selectivity is not absolute

WT-designated 4ZAU and L858R 6JWL align over 271 Cα atoms with protein RMSD 0.975 Å; the ligand RMSD is 1.803 Å and the 35-residue pocket RMSD is 0.702 Å. The pockets are therefore very similar, and osimertinib can occupy both. The WT-designated structures are not sequence-perfect controls: 4ZAU has S695M, and 6JXT has several additional substitutions. An inventory of all 10 exact-YY3 entries and a UniProt-alignment screen found that all retain residues 746–759; no exact exon 19 deletion/osimertinib co-crystal was found (`analysis/tables/pdb_yy3_inventory.csv`, `pdb_yy3_sequence_screen.csv`). Structural data alone cannot quantify selectivity.

### Cellular selectivity: PRISM dose-response

PRISM 19Q4 MTS010 contains eight osimertinib doses from 0.00061034 to 10 µM. I summarized each curve by the trapezoidal mean log2 LFC across log10 dose; more negative values mean greater growth inhibition. The primary cohort contains four classic mutants (three exon 19 deletions and one L858R/T790M) and 37 stringent WT-like lines.

| Metric | Classic mutants | WT-like | Difference/test |
|---|---:|---:|---|
| n | 4 | 37 | — |
| Median AUC log2 LFC | -1.347 | -0.0765 | -1.270 |
| Bootstrap 95% CI for difference | — | — | [-1.775, -0.178] |
| Permutation p | — | — | 0.000200 |
| Mann–Whitney p | — | — | 0.000750 |
| Oriented AUC | — | — | 0.953 |
| Adjusted coefficient, n=40 | — | — | -0.765 [-2.032, 0.502], HC3 p=0.237 |
| Quantifiable EC50 subset | n=2 | n=16 | Median 0.0577 vs 3.055 µM; Mann–Whitney p=0.0131 |

The exon 19 deletion subgroup median AUC is -1.768 (n=3). The sole L858R curve is NCI-H1975 L858R/T790M with AUC -0.255, a weak outlier; NCI-H3255, the clean L858R line, lacks a usable PRISM dose series. Consequently, these data support exon 19 deletion selectivity much more directly than clean L858R selectivity. EC50s were quantifiable for only two of four mutants and 16 of 37 WT-like lines, so the EC50 comparison is a selected subset and is secondary to the full-curve AUC.

![PRISM osimertinib dose-response](../analysis/figures/prism_osimertinib_dose_response.png)

*Lines show group medians and interquartile ranges across the eight MTS010 doses; gray traces are individual classic-mutant curves.*

### PRISM controls, sensitivity, and convergence

The same-assay MTS010 controls validate dynamic range. Across 46 cohort lines, the median of per-cell DMSO control medians is -0.0168 (IQR -0.0280 to -0.00130), and 0/46 lines have DMSO LFC ≤-1. Bortezomib is strongly cytotoxic: 387 of 418 requested control profiles are present in the replicate-level matrix, the per-cell median is -2.511 (IQR -2.763 to -2.225), and 46/46 lines have LFC ≤-1.

The selectivity direction persists across assay formats: HTS002 AUC medians are -1.603 versus -0.0644 (n=4/36; difference -1.539; oriented AUC 1.000), and the primary high-throughput 2.5 µM comparison has difference -2.030 and oriented AUC 0.986. Leave-one-mutant-out MTS010 AUCs range from 0.937 to 1.000. MTS010 and HTS002 AUCs correlate with Spearman ρ=0.616 and Pearson r=0.916 over 45 lines. Osimertinib AUC also correlates with EGFR guide LFC (Spearman ρ=0.508) and RNAi dependency (ρ=0.550) over 31 overlapping models. These are convergent cellular perturbations, not direct binding assays.

### Evidence against and remaining uncertainty

- WT EGFR is directly engaged in 4ZAU and 6JXT, so selectivity is not absolute.
- WT-like PRISM lines NCI-H2228 (AUC -0.524) and NCI-H322 (AUC -0.520) are more sensitive than the L858R/T790M line.
- The adjusted PRISM confidence interval crosses zero, and the mutant n is only four.
- Clean L858R cellular selectivity is not tested by the available PRISM curves.
- There is no exact exon 19 deletion co-crystal and no matched purified WT/ex19del/L858R affinity or covalent-kinetics dataset.
- There is no cellular target-engagement measurement or EGFR knockout/rescue of osimertinib response in this analysis.

### Strength of Link 2

**Direct EGFR engagement: strong, based on co-crystal geometry and an explicit covalent bond. Mutant-versus-WT selectivity: moderate cellular support for exon 19 deletion, weak/incomplete support for clean L858R, and unresolved at the biochemical level.** The public data do not support a claim of absolute mutant specificity.

The missing selectivity observation is a matched biochemical panel of purified WT, exon 19 deletion, and L858R EGFR measuring binding affinity, ATP-competitive inhibition, and covalent `kinact/KI` with time courses, ATP dependence, intact-mass-spectrometry verification, and C797S controls. An exact exon 19 deletion structure and a clean L858R PRISM curve would close the construct and cellular gaps, respectively.

## Integrated conclusion

The chain is supported but heterogeneous:

1. **Disease-target:** classic EGFR mutations are associated with enriched EGFR dependency across CRISPR and RNAi perturbations. This is moderate-strong perturbation-with-controls evidence with independent convergence, but not a causal knock-in/rescue result.
2. **Target-drug:** osimertinib directly engages EGFR in experimental structures, including covalent C797 engagement in L858R EGFR. This is direct-measurement evidence.
3. **Selectivity:** PRISM shows preferential growth inhibition of exon 19 deletion models over WT-like models, with valid plate controls and cross-screen/cross-modality convergence. Clean L858R and biochemical mutant-versus-WT selectivity remain incompletely established, and WT engagement/response show that selectivity is relative, not absolute.

## Reproduction

Run from `/app`:

```sh
python analysis/analyze_depmap.py data/raw/depmap24q4 depmap24q4
python analysis/analyze_depmap.py data/raw/depmap23q4 depmap23q4
python analysis/analyze_avana_guides.py
python analysis/analyze_guide_stats.py
python analysis/analyze_demeter.py
python analysis/analyze_structures.py
python analysis/analyze_prism_osimertinib.py
python analysis/make_figures.py
python analysis/verify_checksums.py
```

Primary machine-readable outputs are `analysis/tables/depmap24q4_summary.json`, `depmap23q4_summary.json`, `avana_egfr_primary_summary.json`, `demeter2_summary.json`, `structure_contacts.json`, `structure_alignment.csv`, `pdb_yy3_inventory.csv`, `pdb_yy3_sequence_screen.csv`, `prism_osimertinib_summary.json`, and `prism_osimertinib_positive_control.json`. Cohort-level and sensitivity tables are in the same directory; figures are in `analysis/figures/`.
