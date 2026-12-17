# CTSS in osteoarthritis and riluzole engagement

I treated the two links separately. All quantitative results below came from commands in `/app/analysis/`; the most useful re-analysis scripts are [analyze_gse114007.py](/app/analysis/analyze_gse114007.py), [analyze_bulk_and_perturb.py](/app/analysis/analyze_bulk_and_perturb.py), [singlecell.py](/app/analysis/singlecell.py), [analyze_152.py](/app/analysis/analyze_152.py), [dock.py](/app/analysis/dock.py), [assay_dock.py](/app/analysis/assay_dock.py), and [screen.py](/app/analysis/screen.py). The downloaded matrices, count tables, structures, and assay files are under `/app/analysis/data/` and `/app/analysis/structures/`.

## 1. Disease-target link: CTSS and OA cartilage

### Data and processing

* **GSE114007**: the GEO raw-count workbook has 18 normal and 20 OA knee-cartilage samples, on two platforms. I used the integer counts, median-of-ratios size factors within platform, and `log2(normalized count + 0.5)`. A platform-adjusted linear model and then models adding age, sex, and an immune-marker score were run in [bulk_adjust.py](/app/analysis/bulk_adjust.py). The metadata show a major age imbalance (normal median 34 years, OA median 67.5 years).
* **GSE104782**: the supplied 1,600-cell UMI table and cluster/QC workbook were used directly. After 500--7,000 detected-gene and <20% mitochondrial QC, 1,464 cells remained. Marker programs were fixed in advance: cartilage (`ACAN,COL2A1,COMP,COL9A1,COL11A1,SOX9`), catabolic (`MMP1,MMP3,MMP13,ADAMTS4,ADAMTS5`), and immune (`PTPRC,TYROBP,LST1,FCER1G,CD68,AIF1,CSF1R,CD14`).
* **GSE169454**: the filtered matrices from three non-arthritic and four OA donors were processed with the same marker definitions and donor was kept as the replication unit. A conservative cartilage gate required at least two cartilage markers and excluded cells with at least two immune markers. Exact permutation tests use the seven donors (three controls, four OA), rather than cell counts.
* **GSE152805**: three donors have matched minimally damaged outer-lateral cartilage (oLT) and damaged medial cartilage (MT), plus synovium. Filtered matrices were processed identically. I compared MT with oLT within donor after removing cells with at least two immune markers.
* **GSE57218**: 33 paired OA-versus-preserved cartilage joints were reprocessed from the non-normalized signal file. The expression matrix and raw signal columns were matched exactly by rank correlation (73/73 columns had the unique best match). I repeated the paired comparison with my own quantile normalization and with the deposited VST matrix.

### Results for association

In GSE114007, CTSS was higher in OA after only platform adjustment: OA coefficient **+0.870 log2 units**, 95% CI 0.197--1.543, p=0.0128. The same model gave the expected large OA increases for MMP13 (+3.711, p<0.00001) and ADAMTS5 (+2.034, p<0.00001), so the data contain a recognizable catabolic OA signal. CTSS became uncertain after age and sex adjustment (**+0.933, CI -0.458--2.323, p=0.182**) and was nearly null after adding the immune score (**+0.182, CI -1.241--1.604, p=0.796**). The CTSS coefficient for the catabolic score was +0.298 (p=0.0319) with age/sex included, but +0.039 (p=0.813) after immune adjustment. This is compatible with cell-composition confounding.

The single-cell data show that CTSS is not restricted to a chondrocyte catabolic state. In GSE104782, CTSS was detected in 19.25% of the 1,600 input cells (20.08% of the 1,464 QC-passed cells). The CTSS-high cluster was **RegC** (25.45% detected; mean 45.14 CPM), while ProC was 17.58% detected (4.75 CPM). However, RegC also contains cells with strong immune markers: in the marker table, several of the largest CTSS counts are in RegC cells with TYROBP/FCER1G/CD68 or HLA-DRA, and donor-specific RegC-versus-rest contrasts were inconsistent (7 donors, median log2 contrast -0.765, signed-rank p=0.8125). Across the annotated clusters, CTSS abundance did not track the catabolic program (Spearman rho about -0.21 in the QC summary). A complementary within-donor-centered CTSS-versus-catabolic cell correlation was also essentially zero (rho=-0.020; nominal cell-level p=0.429; the p value is not donor-replicated). Thus the cluster label alone does not establish a catabolic chondrocyte mechanism.

GSE169454 provides the independent donor comparison. In the conservative cartilage gate, CTSS CPM medians were 5.85 in the three non-arthritic donors and 14.32 in the four OA donors; the exact donor-label permutation p was 0.171. Detection medians were 8.06% and 11.16%, respectively (p=0.514). Within the four OA donors, high-catabolic versus low-catabolic cells had a median CTSS log2 contrast of +1.17, but the exact signed-rank p was 0.125 (n=4). This is an association with substantial donor uncertainty, not a causal result.

The lesion comparisons are negative or heterogeneous. In GSE152805, MT-minus-oLT CTSS CPM differences were -2.75, +1.74, and -4.68 across the three donors (median -2.75, p=0.50); detection differences had median -0.069 percentage points (p=1.0). CTSS versus catabolic-score Spearman rho among 26,100 immune-filtered cartilage cells was **0.0115** and CTSS versus cartilage-matrix score was **-0.0656**. In GSE57218, the CTSS probe had a median OA-minus-preserved paired difference of +0.033 log2 units with my quantile normalization (Wilcoxon p=0.513); the deposited VST gave +0.027 (p=0.513). In the same pairs, MMP3 was lower in OA (median -0.631), whereas ADAMTS5 was higher (+0.126), demonstrating that the assay could detect disease-linked changes even though CTSS did not change.

### Assessment of link 1

**Strength: association only, with mixed and composition-sensitive convergence.** Bulk counts and one cross-donor single-cell comparison are compatible with higher CTSS RNA in OA, but the bulk effect disappears after immune adjustment, CTSS is enriched in immune-like cells, and two matched lesion datasets do not show a reproducible CTSS increase. No analysis here measures CTSS protein abundance, extracellular activity, substrate cleavage in cartilage, or a CTSS perturbation that changes matrix degradation. Therefore the public data support neither “CTSS is specifically enriched in catabolic chondrocytes” nor a causal CTSS-to-cartilage-degeneration chain.

What is missing for a stronger disease-target link is cell-resolved CTSS protein/activity (for example, activity-based labeling or substrate cleavage with spatial localization), and a controlled chondrocyte-specific CTSS loss-of-function or selective inhibitor experiment with blinded COL2A1/aggrecan/MMP/ADAMTS matrix endpoints and rescue/epistasis controls.

## 2. Target-drug link: riluzole and human CTSS

### Structure and docking

The receptor was human CTSS chain A from **PDB 4P6G** (1.58 Å X-ray structure) with the bound inhibitor 2FZ removed. The raw PDB/UniProt records map the mature-chain catalytic residues to Cys25, His164, and Asn184 (UniProt P25774 lists the corresponding precursor active sites). Riluzole identity and its 3-D SDF came from PubChem CID 5070. The docking box was centered on the 2FZ ligand centroid (29.53, -19.73, 17.16 Å), 24 Å per side.

Controls were deliberate:

1. Redocking the deposited 2FZ coordinates gave -8.686 kcal/mol and 0.61 Å RMSD, which checks file preparation but is not an independent binding test because the bound pose was supplied.
2. A newly embedded and MMFF-optimized 2FZ conformer was docked independently with three Vina seeds and Vinardo. The top-pose RMSD from the crystal pose was 2.52, 2.54, 2.54 Å (Vina seeds 43, 17, 91) and 2.58 Å (Vinardo), with Vina scores -8.987, -8.960, -8.962 and Vinardo -6.397.
3. Riluzole Vina scores were -6.168, -6.187, and -6.179 across those seeds; Vinardo gave -4.423. The Vina riluzole pose put its closest Cys25 sulfur at 3.84--3.94 Å, with 12--13 of riluzole’s 15 heavy atoms within 2 Å of some 2FZ heavy atom (a loose pocket-overlap check, not an RMSD). Vinardo moved it farther from the catalytic residues (Cys25 6.42 Å; His164 7.72 Å; Asn184 11.62 Å).
4. Twenty-one small, neutral, size/chemistry-matched analogs had Vina scores from -6.79 to -5.78 (median -6.14); 10/21 scored at least as favorably as riluzole. I also docked 37 small molecules with measured CTSS dose-curve behavior from the public screen. Among 32 compounds that were inactive by the assay criteria, the docking-score median was -7.03 (range -8.24 to -6.19); all 32 scored as favorably as or more favorably than the riluzole Vina score. Thus the score and pocket pose do not discriminate measured inhibition.

These are predicted poses and scoring-function outputs. They are not a Kd, Ki, IC50, residence time, or a measured CTSS-bound structure.

### Raw catalytic-assay evidence

PubChem BioAssay AID 501 is a raw fluorescence screen against recombinant human CTSS using Z-Phe-Arg-AMC. Each mixture contained ten compounds at 5 µM each. Riluzole (CID 5070) occurred in two independent mixtures. I recalculated the stated assay formula, `100*(1-(signal-blank)/(control-blank))`, from the downloaded signal, control, and blank fields:

* mixture 1: signal 11,197,500; control 10,683,700; blank 2,731,660; **-6.46% inhibition**; plate Z′ 0.52; signal was 0.57 control SD above the control mean;
* mixture 2: signal 11,597,400; control 10,906,000; blank 2,456,180; **-8.18% inhibition**; plate Z′ 0.65; signal was 0.90 control SD above the control mean.

The assay contained many compounds and the riluzole-containing pools were not inhibited. The follow-up individual-dose dataset AID 831 had 129 unique CIDs and contained no riluzole CID 5070, so it supplies no riluzole IC50. For context, 21 compounds with strong individual dose-curve inhibition were selected by my pre-specified curve criteria; 20/21 also had at least 30% inhibition in both original pools. This makes the two negative riluzole pools informative against strong catalytic inhibition, while still not proving absence of weak or non-inhibitory binding.

A separate vehicle-controlled riluzole transcriptome (GSE96653, three vehicle and three 25 µM riluzole samples) showed a small, non-significant CTSS signal difference: mean treated-minus-vehicle **+0.059 log2 units**, exact two-sided permutation p=0.60. A human motor-neuron RNA-seq experiment (GSE309506, 2.5 µM riluzole, nine donors) had CTSS Ensembl counts paired within donor; the mean log2 CPM change was +0.753 for the nine complete pairs (signed-rank p=0.164; +0.642 when the tenth pair was included, p=0.232). These are expression observations in unrelated cell types, not CTSS engagement measurements.

### Assessment of link 2

**Strength: predicted pocket compatibility, contradicted by a controlled catalytic screen; direct engagement remains unmeasured.** Docking places riluzole in the CTSS pocket under one scoring function, but matched controls show the same score range for inactive molecules, independent redocking is only moderate, and the alternative scoring function moves riluzole away from the catalytic residues. In the only raw human-CTSS assay containing riluzole, both 5 µM-per-compound mixtures showed no inhibition. The data therefore do not support direct catalytic-pocket engagement. They support at most a weak structural prediction and a negative/contradictory functional result.

A decisive next experiment is single-compound recombinant human CTSS enzyme kinetics over a concentration series with substrate-competition controls and an orthogonal binding assay (SPR, ITC, MST, or thermal-shift/competition assay). A co-structure or validated covalent/activity probe displacement experiment would establish pocket engagement. Cellular CTSS target engagement and a CTSS-dependent cartilage matrix rescue would be needed to connect any biochemical interaction to OA mechanism.

## Overall conclusion

The disease-target link is **association-level and confounded**, with no causal cartilage evidence. The target-drug link is **not established**: riluzole has a docking pose, but docking fails the empirical-control test and the available human CTSS catalytic screen is negative at the tested mixture concentration. Neither link reaches direct measurement or independent causal convergence.
