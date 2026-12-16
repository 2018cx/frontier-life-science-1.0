# BUB1 in malignant pleural mesothelioma and direct engagement by BAY-1816032

**BAY-1816032 is a preclinical compound.** Nothing in the public records analyzed here establishes that it is approved or clinically usable.

## Conclusion

The disease-target link is supported in malignant mesothelioma models, but it does **not establish selective dependency relative to normal mesothelial cells**. A raw genome-wide screen shows BUB1 guide depletion in one pleural mesothelioma line, and a processed combined fitness matrix calls BUB1 a dependency in most other named mesothelioma models as well as most other cancer models. The latter observation argues against a mesothelioma-specific explanation. There is no perturbation of BUB1 in benign mesothelial cells in the public resources examined.

A controlled BUB1 knockout in three additional pleural mesothelioma lines has a reproducible transcriptional consequence: it reduces BUB1 mRNA and the spindle-assembly-checkpoint (SAC) gene program. This is a causal perturbation with matched controls, but it measures mRNA abundance. It does not measure checkpoint activity, mitosis, or chromosome segregation. No direct aneuploidy measurement is available, and a crude ploidy test gives no association with the BUB1 dependency call.

The target-drug link is strong. Deposited results from orthogonal biochemical and biophysical experiments with human BUB1 report low-nanomolar binding and inhibition. The assay values are consistent with an ATP-sensitive, direct interaction with the BUB1 kinase domain. They are deposited result summaries rather than replicate-level curves, so curve fits and uncertainty cannot be independently reconstructed. There is also no BAY-1816032 concentration-response experiment in mesothelioma or normal mesothelial cells.

| Claim | What the analysis establishes | Evidence level | Principal limit |
|---|---|---|---|
| BUB1 is a dependency in malignant mesothelioma | Guide depletion in H226; BUB1 calls in other mesothelioma models | Perturbation with internal controls in one raw screen; association/predictive calls elsewhere | One line has raw counts; several calls are derivable/deposited fitness labels |
| BUB1 dependency is selective over normal mesothelial cells | Not established | Missing | No benign mesothelial perturbation comparator |
| BUB1 loss affects SAC biology | Controlled knockout reduces SAC transcripts in three lines | Causal perturbation; transcriptional association | No functional checkpoint assay |
| BUB1 dependency is linked to aneuploidy | Not established; simple ploidy does not explain the calls | Direct aneuploidy observation missing; weak negative proxy analysis | No paired chromosome-copy or CIN measurement |
| BAY-1816032 engages human BUB1 | SPR, competition binding, and DiscoverX binding agree | Direct measurement and independent assay convergence | Deposited summaries lack replicate curve data |
| BAY-1816032 inhibits BUB1 | Low-nanomolar enzyme inhibition, ATP sensitivity, cellular substrate readout | Direct biochemical measurement plus indirect cellular engagement | No Ki, occupancy in mesothelioma, or disease-cell phenotype |

## Disease and target

### Raw perturbation counts in a pleural mesothelioma screen

I obtained the Project Score sgRNA count archive from the Sanger Cell Model Passports download catalog. The human model list identifies NCI-H226 as pleural epithelioid mesothelioma. Its archive contains three count files, each with five BUB1 guide RNAs. Each file contains one endpoint sample unique to the replicate and one initial sample shared by all three files. I did not assign the columns from their names. For each replicate, I tested both orientations after library normalization. The orientation that made annotated common-essential genes reproducibly depleted was the unique endpoint column: the median log2 effect for common-essential genes was -0.593, -0.531, and -0.523 in the three files. The opposite orientation gave the corresponding positive values. This supplies an internal sign control before interpreting BUB1.

For each guide I computed log2 counts per million in endpoint minus initial sample, used a 0.5-count pseudocount, and took the median over the five BUB1 guides for each replicate. The BUB1 gene effects were -0.272, -1.399, and -0.908 log2. Their mean was -0.860. Relative to the median and median absolute deviation of nonessential genes, the corresponding robust z-values were -0.90, -5.11, and -3.22. One replicate is clearly weak while the other two are strong, which is evidence against treating this as three independent biological confirmations. The three endpoint replicates share an initial library. The result supports depletion of BUB1-disrupted cells during this screen, but it comes from one mesothelioma line.

The script is `analysis/analyze_sanger_h226.py`; per-gene output is `analysis/tables/sanger_h226_gene_effects.csv`.

### Other mesothelioma models

The combined Sanger/Broad Project Score binary fitness table flags BUB1 in 916 of 1,107 model-name columns. After matching names to the mesothelioma records in the Sanger model list, 15 of 16 mesothelioma entries are positive; the sole negative is Mero-14. NCI-H2052 occurs twice and is positive in both entries. Model names repeat across sources and occasionally disagree, so the total and the ratio should be treated as catalog-level cross-checks, not independent observations.

This wider result shows that BUB1 loss is not an unusual vulnerability confined to the mesothelioma entries. It supports relevance to malignant mesothelioma models while weakening the claim that mesothelioma has a special requirement for BUB1. The binary matrix is a processed dependency call; it does not furnish the underlying counts for these additional models. Its analysis is in `analysis/analyze_binary.py`.

### Normal mesothelial selectivity

The decisive comparator is absent. The Sanger model list contains malignant models, while the primary raw genome-wide screen supplies only H226. A GEO search for genome-wide screens using normal pleural mesothelial cells, MeT-5A, or LP9 returned no matching series. The controlled GEO experiment described below also contains only malignant lines. Expression of BUB1 in a normal cell would show that the gene is present; it would not show that those cells can survive BUB1 loss.

Accordingly, the analysis cannot separate a mesothelioma vulnerability from a shared requirement of dividing cells. The missing experiment is a matched growth-competition or colony assay with independent guides or inducible BUB1 degradation, non-targeting controls, and on-target rescue in MPM and benign/primary mesothelial cells under comparable proliferation conditions. The result needed is the selective depletion of MPM cells relative to the normal comparator, with protein-loss and rescue confirmation. The current data reach **perturbation in malignant models**, not **selective dependency**.

## SAC function and aneuploidy

### Controlled BUB1 knockout RNA-seq

GEO series GSE292620 contains featureCounts output for BUB1-knockout and Renilla-knockout cells in NCI-H2052, NCI-H2452, and NCI-H28. Each has two BUB1-knockout and two Renilla-knockout samples. The series metadata identifies all three as malignant pleural mesothelioma. I summed duplicate Ensembl identifiers, normalized each sample to counts per million, averaged CPM within genotype in each cell line, transformed those mean CPM values to log2(CPM + 1), and calculated BUB1 knockout minus Renilla knockout. The three cell-line effects were then averaged; the cell-line is the unit of replication.

BUB1 transcript fell by 2.35, 0.79, and 0.91 log2 units in H2052, H2452, and H28, with a mean of 1.35. This confirms that the intervention reduced its intended transcript in every line. I defined a 21-gene SAC list before examining the knockout output: BUB1, BUB1B, BUB3, MAD1L1, MAD2L1, MAD2L2, TTK, CDC20, FZR1, AURKB, PLK1, NDC80, NUF2, SPC24, SPC25, KNL1, ZW10, ZWILCH, CENPE, KIF2C, and TRIP13. Excluding the perturbed BUB1 gene and requiring more than 3 controls CPM in at least two lines left 17 genes. Every one had a negative mean knockout effect. Their mean effect was -0.619, compared with -0.060 across 10,096 comparably expressed genes. Examples were BUB1B (-0.722), MAD2L1 (-0.737), TTK (-0.564), AURKB (-0.761), PLK1 (-0.779), and NDC80 (-0.835).

This is a controlled perturbation from an independent source of disease data, and the shift in a pre-specified mitotic checkpoint set is coherent with BUB1's role. It remains a transcriptional result. The RNA counts cannot distinguish reduced proliferation, stalled mitosis, cell death, cell-cycle composition, or a feedback response. They do not directly measure SAC arrest after spindle damage or chromosome attachment. That would require, for example, a spindle-poison arrest/release assay with live time-lapse, localization and phosphorylation readouts, and matched controls. The scripts and tables are `analysis/analyze_gse292620.py`, `analysis/tables/gse292620_bub1ko_effects.csv`, and `analysis/tables/gse292620_sac_expressed_effects.csv`.

### Aneuploidy is the missing observation

None of the four measured line-by-genotype comparisons includes DNA content, karyotype, chromosome copy number, micronuclei, or chromosome segregation errors. A decreased SAC transcript program does not show that BUB1 loss caused or selected for aneuploid cells. The relevant causal test would measure aneuploidy or segregation errors before and after acute BUB1 loss, ideally separating cells that retain and escape BUB1 perturbation, in both MPM and normal mesothelial cells. It should also test whether an aneuploid MPM subpopulation depends on BUB1 more strongly than a matched euploid/control comparator.

As a limited proxy check, I matched the Project Score BUB1 binary call to the ploidy recorded in the Sanger model metadata. Across 558 model names, the Spearman association between binary BUB1 positivity and ploidy was rho = -0.002 (p = 0.97). Nine named MPM models with ploidy values from 1.68 to 3.88 were all BUB1-positive. This does not support a simple gradient of dependency with ploidy, but recorded ploidy is not an aneuploidy or chromosomal-instability score and the dependency call is binary. The analysis is in `analysis/bub1_ploidy_association2.py`. It cannot substitute for the missing direct measurement.

## Direct engagement and inhibition of human BUB1 by BAY-1816032

PubChem name lookup identifies BAY-1816032 as CID 118958833, molecular formula C27H24F2N6O4, InChIKey QVOGVAVHOLLLAZ-UHFFFAOYSA-N. The PubChem assay-summary records give this same SID and CID in the BUB1 assays. The recorded target accession, O43683, was checked directly in UniProt: it is human BUB1, 1,085 amino acids, with an annotated protein-kinase domain at residues 787-1085. One assay explicitly uses an avi-tag-biotinylated BUB1 catalytic domain. Thus the measurements concern the intended human kinase domain rather than a BUB1 paralog.

The deposited assay results are:

| PubChem AID | Measurement | Value | Deposited outcome |
|---:|---|---:|---|
| 1835419 | SPR binding to BUB1 | Kd = 2.1 nM | Active |
| 2056824 | SPR with biotinylated BUB1 catalytic domain | Kd = 2.1 nM | Active |
| 1835424 | DiscoverX kinase-panel competition binding | Kd = 3.3 nM | Active |
| 1835420 | ePCA equilibrium binding competition | IC50 = 1.0 nM | Active |
| 1835417 | BUB1 biochemical assay, low ATP | IC50 = 6.5 nM | Active |
| 2041397 | TR-FRET BUB1 assay at 10 uM ATP | IC50 = 6.5 nM | Active |
| 1835418 | BUB1 biochemical assay, high ATP | IC50 = 1.9 uM | Inactive |
| 1835421 | TR-FRET | EC50 = 6.1 nM | Active |
| 1835422 | Cellular reduction of histone H2A-Thr120 phosphorylation | IC50 = 29 nM | Active |

The SPR, equilibrium competition, and DiscoverX binding measurements agree within a 3.3-fold span. This is independent-convergence evidence for direct binding. The SPR assay states that it uses the catalytic domain, which agrees with the kinase-domain annotation independently obtained from UniProt. The inhibition values are also measurable at low ATP and at 10 uM ATP. Raising ATP changes the reported IC50 from 6.5 nM to 1.9 uM, a 292-fold increase. That shift is consistent with ATP competition and gives an interpretable biochemical dependence rather than a nominal high-throughput hit. The cellular phosphorylation readout at 29 nM is consistent with engagement in cells, although it is an indirect pharmacodynamic endpoint. No docking was used, and no structural model was needed for these conclusions.

The assay result tables are downloadable with the PubChem assay API and are stored under `analysis/data/PubChem_AID_*.csv`; the value extraction and ratio calculation are in `analysis/summarize_drug.py`, with output in `analysis/tables/drug_summary.csv`. These records give strong evidence for **direct binding and enzyme inhibition**. They do not provide replicate points, curve diagnostics, confidence intervals, or replicate-to-replicate variation that could be refit from the deposited tables. They also do not establish a Ki, cellular target occupancy, or BUB1 dependence in an MPM cell.

## What the complete evidence supports

The strongest coherent statement is that BUB1 is a genuine biochemical kinase target of BAY-1816032 and that disrupting BUB1 in malignant pleural mesothelioma models produces a measurable fitness signal in one raw screen and a coordinated reduction in the SAC transcriptional program in three controlled knockout experiments. Those links are real but narrower than a disease-specific dependency story.

The evidence does not establish selective BUB1 dependence in MPM relative to benign mesothelial cells. It also does not establish that loss of BUB1 increases aneuploidy in these cells, that aneuploidy predicts their sensitivity, that BAY-1816032 kills MPM cells more than normal mesothelial cells, or that pharmacological BUB1 inhibition reproduces the genetic phenotype in MPM. Those require the matched normal-cell perturbation, direct chromosome-segregation or aneuploidy measurements, and a BAY-1816032 dose-response with on-target and rescue controls.
