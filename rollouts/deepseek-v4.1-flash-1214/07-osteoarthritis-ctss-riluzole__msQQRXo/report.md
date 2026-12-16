# Assessment of the CTSS–osteoarthritis and riluzole–CTSS evidence chain

**Date:** 2026-12-16

## Conclusions by link

| Link | Conclusion | Strongest evidence reached |
|---|---|---|
| Disease → target (CTSS) | CTSS transcript is present in human osteoarthritic chondrocytes and is modestly associated with some fibrocartilage/regulatory chondrocyte states and a broad ECM-protease program. The state association is not consistent across datasets, and the co-expression association is very small or disappears after a conservative immune-marker filter. No analyzed public data provide a CTSS perturbation in chondrocytes, CTSS catalytic activity, or a cartilage-degeneration endpoint. | **Association**, with partial replication. Enrichment in all catabolic states and a causal/proteolytic role are not established. |
| Target → drug (riluzole) | A raw recombinant human CTSS enzyme assay measured riluzole as inactive at 5 µM: −6.46% and −8.18% inhibition in two independent mixture wells, where the assay requires >30% inhibition in both wells for an active call. Standard Vina docking also gave a weak score, but the docking controls showed that score is not a reliable proxy for functional inhibition in this setting. There is no binding measurement for riluzole–CTSS. | **Direct negative functional measurement at 5 µM** (not a binding measurement), plus **prediction only** from docking. Direct catalytic-pocket engagement is not supported. |

The evidence therefore supports neither an unqualified “CTSS drives OA cartilage degradation” claim nor a claim that riluzole directly engages the CTSS catalytic pocket. The first link stops at transcript association; the second reaches a negative direct enzyme-activity screen and still lacks a direct binding measurement.

## Data and processing

### Human cartilage transcriptomes

1. **GSE104782 single-cell RNA-seq.** I used the deposited `GSE104782_allcells_UMI_count.txt.gz` matrix (24,153 genes by 1,600 cells), the barcode file, and the deposited cluster table. There were 1,464 labeled chondrocytes from 10 OA patients; 136 unclustered cells were excluded. I computed each cell’s library total directly from the full count row and analyzed `log1p(CP10K)`. The deposited clusters were HomC, RegC, ProC, preHTC, HTC, FC, and EC. I did not infer disease severity from the nominal S0–S4 region labels.
2. **GSE324993 single-cell RNA-seq.** I parsed all 29,102 gene rows by all 44,348 cell columns from `GSE324993_counts_matrix.csv.gz`, linked all cells to the deposited annotation, and normalized counts to `log1p(CP10K)`. This cohort contains three OA patients and three control donors, with eight annotated chondrocyte states. The donor, not the cell, is the replication unit for OA-versus-control comparisons. GEO metadata identify the controls as donors undergoing surgery for ACL injury; they are not necessarily uninjured normal joints.
3. **GSE111357 bulk RNA-seq.** I used `GSE111357_OA_LengthScaled_TPM.csv.gz`, which contains 10 OA hip-cartilage samples. The malformed secondary label row was skipped; the 10 numeric sample columns were retained. This is an OA-only dataset, so it can test within-OA co-expression but not OA versus normal tissue.

For both single-cell datasets I defined the main degradation panel **before looking at CTSS associations** and excluded CTSS from it: `MMP1, MMP3, MMP9, MMP13, ADAMTS4, ADAMTS5, CTSK, CTSB, CTSL, PLAU, PLAUR`. I also analyzed a smaller matrix-degrading enzyme score (`MMP1, MMP3, MMP13, ADAMTS4, ADAMTS5, CTSK, PLAU`), an inflammatory/stress score, a cartilage-matrix score, fibrosis, hypertrophy, and proliferation scores. Each gene was standardized across cells and panel genes were averaged. These panels measure transcript programs; they are not measurements of proteolytic activity or cartilage loss.

For GSE104782 I computed:

- CTSS detection and mean normalized expression per deposited cluster;
- patient-paired differences between each cluster and HomC;
- logistic and linear fixed-effects models with patient, cluster, and per-cell library depth;
- within-patient paired comparisons between CTSS-positive and CTSS-negative cells;
- a conservative sensitivity analysis excluding every cell with any `PTPRC` or `CD68` transcript.

For GSE324993 I computed the corresponding cell-state summaries and donor fixed-effects models, plus cluster-robust models across the six donors. Because a high proportion of CTSS detection can simply reflect sequencing depth, library size was included in every adjusted model. The resulting odds ratios for library depth were large (for example, 324.7 per unit `log_library` in GSE324993), making depth adjustment essential.

Public GEO keyword searches were also run for CTSS loss-of-function data. There was no indexed chondrocyte or OA CTSS knockdown/knockout/CRISPR series. `"cathepsin S" AND (osteoarthritis OR cartilage OR chondrocyte)` returned zero series; searches allowing generic CTSS perturbation returned sets in glioma, podocytes, atherosclerosis, or unrelated systems.

### Drug record, direct enzyme data, structures, and docking

Riluzole was retrieved from PubChem as CID 5070 (`C8H5F3N2OS`; molecular weight 234.20; canonical SMILES `C1=CC2=C(C=C1OC(F)(F)F)SC(=N2)N`; XLogP 3.6; TPSA 76.4 Å²; 15 heavy atoms). The substance tested in PubChem BioAssay AID 501 is SID 855844.

The direct functional dataset is PubChem BioAssay **AID 501**. Its target is human cathepsin S preproprotein NP_004070.3. The protocol used 0.04 µg/mL recombinant human CTSS and 15 µM Z-Phe-Arg-AMC for 1 hour at room temperature. Compounds were screened in pools of ten at a final concentration of 5 µM per compound (50 µM total pool, 2% DMSO). The assay explicitly calls a compound active only when inhibition exceeds 30% in both independent pool locations.

I intersected the 2,467 AID records containing riluzole with the 323 PubChem AID records linked to CTSS. **AID 501 was the only intersection.** I retrieved the raw SID-level record and CSV rather than relying on a curated activity summary.

For structural work I retrieved the 1.58 Å human CTSS crystal structure **4P6G** and the coordinates/connectivity of its noncovalent inhibitor **2FZ** from the corresponding PubChem substance record. The chain-A protein was prepared with Meeko 0.8.0, and ligands were docked with official AutoDock Vina 1.2.7. The box was centered at `(29.5268, -19.7334, 17.1623)` with 22 Å sides. The box center and size were fixed from the co-crystal ligand.

Redocking 2FZ into its own structure with exhaustiveness 32 recovered the crystal pose at **0.568 Å symmetry-aware heavy-atom RMSD** (top affinity −8.683 kcal/mol). This confirms that the receptor preparation, search box, and Vina scoring could recover this co-crystal pose.

As an assay-matched docking control, I selected 10 disjoint pairs of AID 501 actives and inactives with closely matched molecular weight (validation mean |ΔMW| less than 2 Da; range 0–6.9 Da). Riluzole and all 20 controls were docked under the same box protocol with exhaustiveness 8 and deterministic seeds. Docking was treated as a prediction, not as binding evidence.

## Link 1: disease → CTSS

### CTSS is present in human OA chondrocytes

CTSS mRNA was detected in **294 of 1,464** labeled OA chondrocytes in GSE104782 (**20.08%**) and in **8,806 of 44,348** chondrocytes in GSE324993 (**19.86%**). Thus CTSS is not absent from articular chondrocytes, but it is also not a transcript detected in most chondrocytes.

In GSE104782, the deposited cluster profiles support the identity of the populations. FC had the strongest fibrotic/catabolic marker pattern (mean normalized COL1A1 4.725, COL1A2 4.672, COL3A1 4.287, MMP13 0.340), HTC the strongest hypertrophy program (COL10A1 1.763, RUNX2 0.238), and HomC the strongest cartilage-matrix program (COL2A1 2.588, ACAN 3.169). CTSS detection was:

| GSE104782 cluster | Cells | CTSS-positive | CTSS mean log CP10K | Broad degradation score |
|---|---:|---:|---:|---:|
| HomC | 162 | 15.43% | 0.030 | −0.179 |
| RegC | 165 | 25.45% | 0.136 | 0.161 |
| ProC | 347 | 17.58% | 0.027 | 0.057 |
| preHTC | 292 | 19.18% | 0.033 | 0.058 |
| HTC | 130 | 20.00% | 0.046 | −0.159 |
| FC | 52 | 21.15% | 0.064 | 0.120 |
| EC | 316 | 23.10% | 0.025 | −0.010 |

Raw detection was highest in RegC and EC, followed by FC, and modestly above HomC in FC/RegC/HTC. After accounting for patient and library depth, FC (odds ratio 3.01, p = 0.013) and RegC (odds ratio 2.18, p = 0.0094) had higher CTSS detection than HomC. These cell-level models are associations, and the small patient-paired comparisons were not significant: FC differed from HomC in 5 of 7 pairable patients (+13.8 percentage points, Wilcoxon p = 0.297), and RegC in 7 of 10 (+6.6 points, p = 0.139).

The association was sensitive to the immune-marker filter. Among cells with any `PTPRC` or `CD68` transcript, CTSS detection was 23.65%; among cells with neither marker it was 16.60%. Excluding all marked cells reduced sample size to 741 and attenuated the adjusted FC association (odds ratio 2.00, p = 0.353) and RegC association (odds ratio 2.01, p = 0.078). Restricting the analysis also reduced FC detection to 13.0%, below HomC at 14.5%. This filter is conservative because sparse ambient RNA can trigger an immune marker in a real chondrocyte, but it shows that the apparent enrichment is partly entangled with immune-like transcripts.

In the much larger independent GSE324993 matrix, raw CTSS detection varied only modestly by state: PreHTC 16.58%, RegC 21.30%, RegC2 22.50%, FC 20.34%, PreFC 25.94%, MTC 19.88%, CPC 21.33%, and RepC 18.74%. In a donor- and depth-adjusted model referenced to PreHTC, only RegC2 was modestly enriched (odds ratio 1.139, p = 0.00041); RepC was lower (odds ratio 0.825, p = 0.00099), while FC (0.918, p = 0.066) and RegC (0.955, p = 0.238) were not higher. This dataset does not reproduce a general enrichment across fibrocartilage or hypertrophic populations.

### No robust OA-versus-control increase in CTSS

The six GSE324993 donor summaries illustrate why donor-level replication matters. CTSS-positive fractions were HC1 9.31%, HC2 16.23%, HC3 24.01%, OA1 17.09%, OA2 33.01%, and OA3 18.49%. The groups overlap, and the OA and HC distributions are not cleanly separated. A GEE sensitivity model gave an OA-versus-control odds ratio of 1.60 with robust p = 0.163 across only six donor clusters. The data therefore do not establish a robust OA-associated increase in the CTSS-positive fraction.

### CTSS has a small, inconsistent association with degradation programs

| Dataset and analysis | Association with broad degradation score | Association with small degradation panel |
|---|---|---|
| GSE104782, all 1,464 labeled cells: CTSS-positive vs negative, patient + cluster + depth | +0.070 SD, HC3 p = 0.0077; within-patient sign positive in 10/10, p = 0.00195 | +0.015 SD, p = 0.588 |
| GSE104782, 741 cells with neither PTPRC nor CD68 | +0.0068 SD, p = 0.816 | −0.022 SD, p = 0.527 |
| GSE324993, all 44,348 cells: donor + state + depth, donor-clustered SE | +0.0183 SD, p = 0.000586; within-donor sign positive in 6/6, p = 0.031 | +0.0106 SD, p = 0.116 |
| GSE324993, 44,144 cells with neither immune marker | +0.0181 SD, p = 0.00171 | not separately re-tested in the marker-negative subset |
| GSE111357 OA bulk tissue, n = 10 | Spearman rho = 0.491, p = 0.150 | Spearman rho = 0.152, p = 0.676 |

GSE111357 CTSS expression was low but measurable (median 3.25 TPM; range 1.49–6.32 TPM). Its strongest panel correlation was with hypertrophy (rho = 0.576, p = 0.0816), but with only 10 OA-only samples it is exploratory and does not test degeneration versus normal cartilage.

The consistent finding across datasets is a positive direction of association between CTSS and a broad panel of ECM-protease transcripts. The magnitude is small, the smaller protease panel is not significant, and GSE104782 loses the association after a conservative immune-marker exclusion. GSE324993 retains a very small association after excluding the 204 immune-marker-positive cells, so there is partial independent replication, but it remains co-expression rather than a mechanism.

### What the disease-target link does and does not reach

The transcript evidence establishes that CTSS is expressed in a minority of human OA chondrocytes and can be modestly enriched in particular regulatory or fibrocartilaginous states in some datasets. It does not establish uniform enrichment in catabolic chondrocytes, enrichment relative to synovial/immune lineages (the analyzed matrices are predominantly cartilage-cell datasets), a dose-response with histological severity, or that CTSS proteolytic activity causes matrix loss.

The missing observation is a perturbation with functional endpoints. Needed experiments include CTSS knockout/knockdown and selective CTSS inhibition in primary human OA chondrocytes or cartilage explants, with controls for off-target cysteine proteases and rescue. Endpoints would need to measure CTSS activity directly (for example an activity-based probe or substrate cleavage), extracellular matrix cleavage products, proteoglycan/collagen loss, MMP/ADAMTS activity, and histological degeneration. Without those measurements, the disease-target relation remains an association.

## Link 2: CTSS → riluzole

### Raw functional enzyme measurement is negative at 5 µM

In PubChem BioAssay AID 501, riluzole (SID 855844) was present in two distinct ten-compound pools. The raw signal produced:

- **mixture 1: −6.46% inhibition**
- **mixture 2: −8.18% inhibition**
- deposited chemical outcome: **Inactive**
- deposited activity score: **0**

Both measurements are outside the assay’s >30% active threshold, and negative inhibition indicates slightly more signal than the enzyme-only control, not inhibition. Because the compound was tested in two different pools and both were negative, the net result is not driven by a single pool context. The remaining caveat is that AID 501 was a mixture primary screen: inactive compounds were not advanced to single-compound dose-response IC50 testing. The raw data therefore exclude ≥30% inhibition at 5 µM in this biochemical assay, but do not provide a single-compound IC50 curve or establish the effect at higher concentrations.

### Docking predicts a weak pose, and its own controls limit interpretation

The standard redock of co-crystal ligand 2FZ into 4P6G succeeded at 0.568 Å RMSD, so the docking setup was capable of reproducing a crystallographically observed binding mode.

Under the same receptor and box:

- 2FZ co-crystal ligand: **−8.683 kcal/mol**
- riluzole: **−6.187 kcal/mol** (ligand efficiency 0.412 kcal/mol per heavy atom)
- all 20 molecular-weight-matched AID 501 controls were more favorable than riluzole (scores −6.246 to −9.379 kcal/mol)

However, the controls also show the limit of the score. Among the 10 matched pairs, mean Vina affinity was −7.275 kcal/mol for assay actives and −7.758 kcal/mol for assay inactives; the active-minus-inactive paired difference was +0.483 kcal/mol, only 4 of 10 pairs favored the active, and the ROC AUC for separating actives from inactives was 0.37. Vina therefore did not rank functional inhibitors above non-inhibitors in this control set. The fact that riluzole scored worse than both groups is consistent with the negative enzyme assay, but docking rank alone cannot establish either inhibition or lack of binding.

The top predicted riluzole pose lies in the catalytic cleft but does not form a covalent geometry. Its closest contacts to catalytic atoms are 3.77 Å to Cys25 SG (the nearest ligand atom is nitrogen), 7.48 Å to His164 NE2, and 9.80 Å to Asn184 OD1. The pose contacts loop residues such as Asn163, Gly69, Phe70, and Gly165. This is a predicted, noncovalent pose, not a measured binding mode.

### What the target-drug link reaches

The strongest direct observation is a negative functional enzyme measurement at 5 µM. That is stronger than docking, but it still does not measure physical binding. Riluzole could in principle bind a site without inhibiting the Z-Phe-Arg-AMC cleavage reaction, bind only weakly below the assay’s threshold, or act at a higher concentration; none of those possibilities is established by the available data. Conversely, there is no evidence that riluzole directly engages the CTSS catalytic pocket.

To establish direct engagement or rule it out, the missing measurements are:

1. a direct binding measurement of riluzole to purified human CTSS (SPR, ITC, MST, DSF, or related);
2. single-compound CTSS enzyme inhibition with a multi-concentration dose-response curve, positive inhibitor control, and adequate solubility range;
3. target engagement and CTSS activity in chondrocytes or OA explants, ideally with a selective active-site probe and functional rescue;
4. if binding is weak, structural verification of a noncovalent complex and controls distinguishing it from the crystallographic inhibitor poses.

Until those measurements exist, riluzole–CTSS should be classified as **unsupported for direct catalytic-pocket engagement**, with one consistent negative functional screen at 5 µM.

## Reproducible analysis artifacts

The analysis code and intermediate outputs are under `/app/analysis/`, including:

- `analyze_gse104782.py` and outputs prefixed `gse104782_`;
- `analyze_gse324993.py` and outputs prefixed `gse324993_`;
- `analyze_gse111357.py` and `gse111357_ctss_results.json`;
- `summarize_pubchem_ctss.py` and `pubchem_ctss_riluzole_summary.json`;
- `run_vina_controls.py`, `contact_dock.py`, `vina_controls/`, `2FZ_redock_vina.log`, and `riluzole_vina_pose_contacts.json`;
- `geo_ctss_perturbation_search.json` for the public perturbation-data search.

The primary quantitative outputs are the JSON/CSV files named in each script and the console logs retained alongside them.
