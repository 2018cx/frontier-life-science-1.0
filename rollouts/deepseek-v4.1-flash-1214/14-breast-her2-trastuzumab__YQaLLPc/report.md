# ERBB2 in HER2-overexpressing breast cancer and engagement by trastuzumab

## Conclusions by link

| Link | Finding from the measurements | Strength |
|---|---|---|
| **ERBB2 amplification/overexpression defines a breast-cancer subset** | Across 1,064 primary TCGA-BRCA tumours, an unsupervised RNA mixture identified 85 high-ERBB2 tumours. All 85 had inferred total copy number at least 5; 82 of 85 had total copy number at least 10. High RNA tumours also had much higher measured HER2 protein and HER2 pY1248 than the rest of the tumours. | **Independent convergence and strong association** across DNA, RNA, and protein. This defines the molecular subset without an outcome-based cut-off. |
| **The subset grows through ERBB2 signalling** | In Sanger raw CRISPR counts from 16 breast lines, five-guide ERBB2 knockout depleted HER2-high cells much more than HER2-low cells. A larger combined Sanger/Broad binary dependency matrix reproduced the enrichment. | **Perturbation with positive/negative controls, replicated in an external dependency call.** The raw matched result has only two HER2-high lines, so it supports model-level growth dependence but does not prove dependence in every amplified patient tumour. |
| **Trastuzumab directly binds HER2** | The deposited 2.52 Å X-ray structure `1N8Z` contains HER2 and the Herceptin Fab. Independent contact and solvent-accessibility calculations give a substantial, two-chain antibody interface. | **Direct measurement of a physical complex.** This is stronger than docking or sequence complementarity. It does not itself give an affinity constant, cellular occupancy, or specificity against related receptors. |
| **The antitumour effect is attributable to HER2 engagement** | Trastuzumab and a second trastuzumab biosimilar induced highly concordant transcriptional responses in ERBB2-high SKBR3 cells, while ERBB2 knockout selectively depleted ERBB2-high lines. The two product responses agreed closely. | **Contextual perturbation and independent convergence, short of causal attribution.** The RNA experiment has no isotype/vehicle control and no growth endpoint, and no ERBB2-null or binding-defective rescue was measured. |

Taken together, the public measurements establish the molecular subset, model-level target dependence, and direct receptor binding convincingly. They do not close the final causal step that a specific physical engagement event, rather than exposure to the preparation, produces the antitumour growth effect.

## Disease–target evidence

### Patient tumours: copy number, RNA, and protein converge

I queried the TCGA-BRCA GDC datasets through the UCSC Xena GDC hub and analysed only primary-tumour barcodes (sample type `-01`). The analysis used STAR gene counts and TPM, ASCAT2 inferred total gene copy number, and RPPA HER2 abundance and HER2 pY1248. There were 1,064 tumours with both RNA and copy number. TPM was represented as `log2(TPM + 1)`.

Without using copy number or an outcome, I fitted a two-component Gaussian mixture to tumour ERBB2 RNA. It separated a low component (component mean 6.73; weight 91.9%) from a high component (mean 10.83; weight 8.1%). The equal-density boundary was 9.51, placing 85 of 1,064 tumours (8.0%) in the high component. As a comparison with non-neoplastic breast, 113 TCGA normal samples had median RNA 6.383 (interquartile range 5.421–6.862), whereas high-component tumours had median 11.000 (Mann–Whitney two-sided `P = 2.64 × 10^-33`). Low-component tumours had median 6.834.

ASCAT `total_cn` was interpreted as inferred gene-level copy number. I used `total_cn >= 10` as a high-level amplification definition and checked lower cut-offs. ERBB2 RNA and copy number correlated (Spearman `rho = 0.555`, `P = 5.01 × 10^-87`). With `total_cn >= 10` as truth and the RNA mixture as prediction:

- sensitivity was 82/100 (82.0%), specificity 961/964 (99.7%), positive predictive value 82/85 (96.5%), and negative predictive value 961/979 (98.2%);
- RNA AUC for total copy number at least 10 was 0.992;
- all 85 RNA-high tumours had `total_cn >= 5`, and 82 had `total_cn >= 10`;
- the high-copy/high-RNA table was 82, versus 18 high-copy/low-RNA, 3 low-copy/high-RNA, and 961 low-copy/low-RNA (Fisher `P = 2.07 × 10^-100`).

The threshold was not the source of the result. At `total_cn >= 6`, every RNA-high tumour met the copy-number definition, although 76 of 161 copy-number-positive tumours had low-component RNA. This shows both the sharp core and the imperfect boundary: polysomy or low-level gains can raise inferred total copy number without producing the high RNA state.

RPPA provided an independent protein measurement in 851 of the tumours. RNA and HER2 protein correlated (`rho = 0.610`, `P = 1.03 × 10^-87`), as did copy number and protein (`rho = 0.512`, `P = 5.86 × 10^-58`). In the 72 high-RNA tumours with RPPA, median HER2 protein was 2.845 versus 0.029 in the remaining tumours (`P = 5.07 × 10^-38`), and median HER2 pY1248 was 2.123 versus 0.143. RNA and pY1248 correlated (`rho = 0.573`, `P = 1.74 × 10^-75`). These measurements establish amplification-associated overexpression at mRNA and protein levels and an association with measured HER2 phosphorylation. Bulk RPPA does not establish signalling flux in an individual cell, and tumour phosphorylation is not a growth outcome.

### Perturbation: ERBB2 knockout is selectively depleting in HER2-high models

The primary perturbation evidence is the Sanger Project Score raw per-guide count archive. I retrieved 45 endpoint screens covering 16 breast cell lines (two or three screens per line). Every screen had five ERBB2 guides, plasmid counts, endpoint counts, and `CTRL` guides. For every guide I computed

`log2((endpoint + 1)/(plasmid + 1))`,

subtracted the screen median for `CTRL` guides, took the median of the five ERBB2 guides, and then took the median over replicate screens. Sanger's `common_essential` flag provided a positive-control gene set. Results with pseudocounts 0.5 and 2 were essentially unchanged.

HER2 status came from a separate CCLE breast-line RNA dataset, avoiding use of the dependency outcome. A two-component mixture over 56 breast lines separated 12 high-expression lines from 44 lower lines, with a gap between 392.2 and 869.7 RPKM. The 16 lines covered by raw screens comprised two high-expression lines and 14 lower-expression lines. HER2-high lines had median ERBB2 knockout score −3.245 and HER2-low lines −0.455; the difference was −2.791 (`P = 0.00833`, exact one-sided Mann–Whitney). With only two high lines this is the smallest attainable rank-test `P`, so the effect is large and rank-separated but its statistical generalization is correspondingly limited.

The score in the two high lines remained strongly negative at pseudocounts 0.5 and 2 (medians −3.260 and −3.216; low-line medians −0.455 and −0.453). Common-essential control genes were depleted in the high-line screens (median −1.131), showing that the plasmid-to-endpoint comparison detects known effects. The moderate-RNA JIMT-1 line had an intermediate ERBB2 score of −1.21; it was not used to define the high group.

As an independent replication, I analysed the combined Sanger/Broad Project Score binary call matrix. After matching to CCLE RNA and collapsing duplicate platform rows, 34 unique breast models remained: six in the RNA-high mixture and 28 in the low mixture. Calling a line ERBB2-dependent if either available platform gave a selective dependency, 5/6 high-RNA and 5/28 low-RNA lines were dependent (Fisher OR 23.0, `P = 0.00465`). This joint condition is permissive toward the high group. Positive controls behaved as expected at the record level: RPL5 and MYC were called dependent in all 52 matched records, while ERBB4 and VIM were called dependent in one of 52. The high enrichment was not unique to ERBB2 within the ERBB family: ERBB3 was also enriched, consistent with the known physical HER2–HER3 receptor pair, whereas ERBB4 and the unrelated VIM were not. The binary matrix is processed evidence, so it is replication rather than a replacement for the raw-guide result.

**Evidence against or limiting this link:** the TCGA measurements are observational and bulk-tumour based; copy number and expression do not form a perfect two-class partition; the raw CRISPR design is non-isogenic and compares different cell lines; and only two high-expression lines matched the raw archive. Knockout shows a requirement for the ERBB2 protein and cannot by itself separate its signalling activity from receptor-level structural or scaffold functions; the pY1248 association likewise does not establish that signalling causes growth. No experiment here changes ERBB2 copy number or expression in an otherwise matched patient tumour and measures growth. The strongest warranted statement is that the measurements identify a coherent amplification/overexpression subset and that ERBB2 is selectively required for growth in high-expression cancer-cell-line models within that state.

## Target–drug evidence

### Direct HER2–trastuzumab complex

I downloaded RCSB mmCIF `1N8Z` and analysed its coordinates directly. Its deposition title identifies the structure as the extracellular domain of human HER2 complexed with Herceptin Fab. The mmCIF entity records identify chain C as ERBB2, chain A as Fab light chain, and chain B as Fab heavy chain. The experimental method is X-ray diffraction at 2.52 Å; the deposited refinement statistics are `Rwork = 0.22205` and `Rfree = 0.28425`.

Using all non-hydrogen standard-residue atoms in the deposited coordinates, I counted receptor–Fab contacts with a 4 Å heavy-atom cut-off. There were 107 atomic contacts spanning 32 receptor–Fab residue pairs, with 17 HER2 residues and 14 Fab residues involved. Both antibody chains contributed: 51 contacts involved the light chain (A) and 56 the heavy chain (B).

For buried surface, I used a 1.4 Å solvent probe and 960 Shrake–Rupley surface points. Removing all non-complex chains and recomputing accessible surface showed a total accessible-area loss of 1,546 Å² across the two partners. Thus, the deposited experiment directly visualises a close, antibody-wide interface; this conclusion comes from the measured crystal coordinates and does not depend on docking or predicted contacts.

**Limitations:** crystallographic co-occupancy establishes that the two proteins can form a direct complex, but the file contains no solution dissociation constant, kinetic association/dissociation rates, cellular receptor occupancy, or cross-reactivity measurements. The complex also does not prove that occupancy causes cell death. A binding assay with a matched non-target IgG and a binding-deficient trastuzumab variant would be needed for those claims.

### Antibody exposure changes the transcriptome in a HER2-high line

GEO `GSE284388` supplied RSEM expected counts from eight untreated, eight Herceptin-treated, and eight ApoTras-treated SKBR3 cultures. The protocol applied 4 μg/mL antibody on day 0, refreshed medium on days 1 and 4, and collected RNA on day 7. SKBR3 is in the CCLE ERBB2 RNA-high component (ERBB2 RPKM 1,098), and its broad binary dependency record marks ERBB2 as selective. This connects the treatment context to both HER2 overexpression and HER2 dependence.

I applied median-of-ratios library normalization, transformed to `log2(normalized count + 1)`, tested 14,085 expressed genes with Welch tests, and controlled FDR by Benjamini–Hochberg. Using FDR below 0.05 and absolute log2 fold change at least 1:

- Herceptin versus untreated produced 122 changes, 105 higher and 17 lower;
- ApoTras versus untreated produced 124 changes, 95 higher and 29 lower;
- 86 changes were shared, and all 86 had the same direction;
- the genome-wide treatment-effect vectors correlated closely (Pearson `r = 0.866`, Spearman `rho = 0.889`);
- no gene differed between the two antibody preparations at the stated threshold.

This reproducible response across two separately manufactured trastuzumab products argues that it is not an artefact of a single preparation. It does not, by itself, isolate the receptor-binding event as the cause. The untreated cultures received no treatment, while antibody cultures received protein in PBS. Therefore PBS/formulation and generic antibody effects are not controlled. The raw archive contains RNA measurements, not cell counts or viability, and there is no ERBB2-null, ERBB2-restored, or binding-defective-antibody arm. The finding is an exposure-associated transcriptional effect in a HER2-dependent high-expression line, reinforced by direct structural engagement outside the cell, rather than a causal growth experiment.

## What is still missing

For disease–target, the missing decisive observation is a perturbation that changes ERBB2 amplification/overexpression in an otherwise matched tumour model and measures growth, ideally with restoration of expression. Comparing wild-type rescue with binding-dead and signalling-dead rescue would then distinguish a general requirement for the receptor protein from a specific requirement for HER2 signalling. The existing CRISPR data perturb ERBB2 protein function in already different cell lines; that supports a target dependency but does not prove that the amplification/expression state or signalling activity causes it in patients.

For target–drug effect attribution, the missing decisive observation combines four elements in one experiment: an isotype-matched antibody in the same vehicle, a direct growth or survival endpoint, a receptor-null or binding-defective condition that removes the effect, and restoration of receptor expression that restores it. Measuring occupancy alongside the effect would connect the structural complex to the cellular outcome. Without that epistasis/rescue result, the final step remains supported by convergence rather than causal measurement.

## Reproducibility and source boundary

Scripts are in `/app/analysis/scripts/`, derived tables in `/app/analysis/derived/`, and key checksums and source locations in `/app/analysis/MANIFEST.md` and `/app/analysis/SHA256SUMS`. Quantitative values in this report are printed by the corresponding scripts or analysis commands retained in the trajectory.

The report uses primary or near-primary measurements from GDC/TCGA, Sanger Cell Model Passports/Project Score, RCSB coordinates, and GEO counts. Published prose conclusions and the prohibited curated target/drug resources were not used to establish any link.
