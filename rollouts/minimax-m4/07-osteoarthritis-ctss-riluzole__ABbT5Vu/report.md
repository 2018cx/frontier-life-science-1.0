# CTSS in osteoarthritis and riluzole engagement

## Overall assessment

The full chain is **not supported by the public primary data I could reconstruct**.

1. **Disease–target link: weak and partly contradictory.** CTSS is strongly enriched in macrophage/monocyte populations, not in chondrocytes. It is not increased in OA versus non-OA cartilage, either in all cells or in chondrocytes, and it is not higher in paired weight-bearing than non-weight-bearing OA cartilage. Within chondrocytes there is a reproducible but modest increase in a collagen-I/MMP2/TNC fibrocartilage-like state and a very small within-donor association with a predefined catabolic-expression score. Those associations do not extend to CTSS increasing with the encoded OA stage, to MMP13 or ADAMTS5, or to CTSS protein detection in an OA-cartilage degradomics dataset. No public dataset here measures CTSS enzymatic activity in cartilage or perturbs CTSS in chondrocytes, so causality and activity are not established.

2. **Target–drug link: direct engagement is not established, and the available functional measurement argues against CTSS inhibition.** Riluzole was inactive in a deposited primary human-CTSS enzyme screen at 5 µM per compound, giving −6.46% and −8.18% inhibition in two independent ten-compound mixtures. Docking places riluzole in the catalytic pocket in three human CTSS structures, but its score is weak and not exceptional: 48 of 50 property-matched compounds experimentally inactive in the same screen received at least as favorable a Vina score. Co-crystal ligand redocking validates the pocket and pose search, but docking remains prediction. There is no measured riluzole–CTSS binding constant, competition experiment, dose-response inhibition curve, or structure.

## Evidence tiers

| Question | Best evidence obtained | Tier | Assessment |
|---|---|---:|---|
| CTSS localization in cartilage | Donor-matched pseudobulk comparison of macrophage/monocyte and chondrocyte states | Association with repeated-donor control | Strongly macrophage-enriched; contradicts chondrocyte enrichment |
| CTSS in OA versus control | 11-donor pseudobulk; 8 OA and 3 control donors | Association | Null |
| CTSS and cartilage damage site | Paired WB versus NWB cartilage from 8 OA donors | Association | Null |
| CTSS in catabolic chondrocytes | Data-driven states and within-donor catabolic score | Association | Small/mixed; state-specific, not stage-linked |
| CTSS and OA progression | 10 donors × 5 encoded stages, donor fixed effects | Association | Null for CTSS |
| CTSS protein/activity in OA cartilage | OA degradomics search results | Direct proteomic observation, but absence only | CTSS not identified; activity not measured |
| CTSS causality in cartilage | No suitable CTSS perturbation dataset found | Missing | Not established |
| Riluzole inhibition of human CTSS | Raw PubChem AID 501 enzyme-assay row | Direct functional measurement | Inactive at 5 µM in two mixtures |
| Riluzole binding to CTSS | Vina poses in three crystal structures | Prediction | Pocket pose plausible; score weak and non-discriminating |
| Riluzole–CTSS physical binding | None | Missing | Not established |

## Data and processing

### Human OA and control cartilage single-cell data

I used GSE255460 because its GEO metadata provide raw 10x UMI matrices for 19 human knee-cartilage samples: three non-OA control donors and eight OA donors, with NWB and WB samples paired within each OA donor. I downloaded all 57 barcode, feature, and matrix files. The matrices contained 151,600 cells. My independent QC required at least 300 detected genes, at least 500 total UMIs, and less than 20% mitochondrial UMIs; 148,176 cells passed.

The three control samples used two Cell Ranger reference versions. I intersected all feature files at 34,805 Ensembl IDs and used majority-vote gene symbols. For cell-state discovery, I selected the 3,000 most variable genes across the normalized data plus 76 predeclared marker genes. To keep memory use bounded, I randomly sampled at most 2,500 QC-passing cells per sample with a fixed seed, yielding 46,571 cells. I normalized each cell against its full-library UMI total, log-transformed, performed PCA, corrected sample effects with Harmony for clustering only, built a 30-neighbor graph, and clustered with Leiden. Raw target-gene counts were retained separately for all 148,176 cells. Condition and state comparisons used raw-count pseudobulks, with the donor as the biological unit; they did not use Harmony-corrected values.

The principal inferential outputs are in:

- [GSE255460 pass-1 QC](/app/analysis/results/GSE255460_pass1.txt)
- [cluster annotations and markers](/app/analysis/results/GSE255460_cluster_summary.txt)
- [cluster-8 immune/stromal subclusters](/app/analysis/results/GSE255460_cluster8_subcluster.txt)
- [donor-level analysis](/app/analysis/results/GSE255460_donor_analysis.txt)
- [all-148,176-cell donor analysis](/app/analysis/results/GSE255460_all148176_donor_analysis.txt)

The analysis scripts are [gse255460_pass1_fast.py](/app/analysis/scripts/gse255460_pass1_fast.py), [gse255460_build_subsample.py](/app/analysis/scripts/gse255460_build_subsample.py), [gse255460_cluster_manual.py](/app/analysis/scripts/gse255460_cluster_manual.py), and [gse255460_donor_analysis.py](/app/analysis/scripts/gse255460_donor_analysis.py).

### Human OA-stage single-cell data

I used GSE104782 as an independent cohort. Its 34 TPM matrices contain 1,600 cells in a balanced design of 10 donors, five encoded stages (S0–S4), and 32 cells per donor-stage. GEO does not define the stage labels in the sample characteristics, so I treated them only as an ordered variable. The primary analysis retained 1,535 cells with at least 1,000 detected genes; thresholds from 300 to 2,000 genes gave the same CTSS-stage conclusion. I formed donor-stage pseudobulks and used donor fixed effects, HC3 robust standard errors, a categorical-stage joint test, and a Friedman test. The primary catabolic score was the mean of standardized log-expression for MMP13, ADAMTS5, ADAMTS4, MMP1, MMP3, IL1B, CXCL8, CCL2, PTGS2, NOS2, TNFAIP6, LIF, OSM, CXCL1, and CXCL2; CTSS was not included.

Outputs are in [GSE104782 analysis](/app/analysis/results/GSE104782_analysis.txt), [stage tests](/app/analysis/results/GSE104782_stage_tests.tsv), [CTSS gene models](/app/analysis/results/GSE104782_ctss_gene_models.tsv), and [quality-adjusted models](/app/analysis/results/GSE104782_quality_adjusted_models.tsv). The code is [analyze_gse104782.py](/app/analysis/scripts/analyze_gse104782.py), [gse104782_models.py](/app/analysis/scripts/gse104782_models.py), and [gse104782_gene_models.py](/app/analysis/scripts/gse104782_gene_models.py).

### OA-cartilage proteomics

I downloaded the two aggregate mzIdentML search results from PRIDE PXD028060, a human OA-cartilage degradomics project. I parsed the XML directly for UniProt P25774 rather than searching protein-description text in a publication. The TAILS result contained 3,377 database sequences, 110,004 peptides, and 110,004 rank-one pass-threshold spectrum identifications. The pre-TAILS result contained 1,382 sequences, 96,342 peptides, and 96,342 rank-one pass-threshold identifications. P25774/CTSS was absent from both. This is evidence of non-detection in these searches, not proof of absence, because low abundance, lysis, enrichment, and database-search settings can all limit sensitivity.

The raw outputs are [PXD028060 CTSS parse](/app/analysis/results/PXD028060_CTSS_proteomics.txt), [TAILS depth](/app/analysis/results/OA_TAILS_All-SIX.mzid.gz.depth.json), and [pre-TAILS depth](/app/analysis/results/N-OA_all-six_preTAILS.mzid.gz.depth.json). The parser is [parse_mzid_ctss.py](/app/analysis/scripts/parse_mzid_ctss.py).

## Disease–target results

### CTSS is primarily an immune-cell marker in this cartilage atlas

The main clusters were chondrocyte-like and expressed COL2A1, ACAN, COMP, DCN, and LUM. A separate mixed non-chondrocyte cluster was subdivided using immune, endothelial, pericyte, and stromal markers. The macrophage/monocyte subclusters expressed LST1, TYROBP, FCER1G, C1QA/B/C, and CD68 and had mean log1p CTSS expression of approximately 0.8–2.1. Chondrocyte clusters had mean log1p CTSS of approximately 0.01–0.06.

The donor-level result is decisive for localization. Requiring at least five cells per donor-cell-type pseudobulk, eight OA donors had both macrophage/monocyte and chondrocyte groups. Macrophage/monocyte CTSS exceeded the matched chondrocyte value by 6.974 log2(CPM+1) units, approximately 126-fold. All eight differences were positive; the paired t-test p was 3.70×10^-8 and the exact two-sided sign-flip p was 0.007812, the smallest possible value for eight paired donors. Mean CTSS detection was 0.796 in macrophage/monocyte groups and 0.051 in chondrocyte groups. The donor-by-donor differences are in [macrophage versus chondrocyte differences](/app/analysis/results/GSE255460_macrophage_chondrocyte_differences.tsv).

This supports a strong **cell-composition association**, but it contradicts the specific claim that CTSS is enriched in chondrocytes. It also means bulk-cartilage CTSS can reflect immune infiltration rather than chondrocyte production.

### CTSS is not increased in OA or in more damaged OA cartilage

Using all 148,176 QC-passing cells, the mean donor log2(CPM+1) was 3.314 in eight OA donors and 3.180 in three controls, a difference of 0.134. The exact two-sided permutation p was 0.879; Mann–Whitney p was 0.776. OA donor OA6 was a high outlier. Excluding OA6 changed the difference to −0.249, with exact permutation p=0.450, so the conclusion does not depend on retaining that donor. The sensitivity result is in [OA6 sensitivity](/app/analysis/results/GSE255460_OA6_sensitivity.txt).

Within the stratified clustering subset, the chondrocyte-only comparison was also null: OA mean 2.809 versus control mean 3.213, difference −0.404 log2 units, exact permutation p=0.370. Thus the data do not support OA-associated CTSS induction in chondrocytes.

The paired damage-site comparison was also null. Using all cells, WB minus NWB was +0.119 log2 units across eight donors; paired t p=0.373, Wilcoxon p=0.461, exact sign-flip p=0.391. In the chondrocyte subset, WB minus NWB was −0.271 log2 units, exact sign-flip p=0.125. The labels NWB and WB come directly from the GEO sample titles; no histological grade was inferred.

### Chondrocyte-state evidence is narrow and mixed

One cluster was distinguished by COL1A1, COL1A2, COL3A1, MMP2, TNC, and related stromal genes and was labeled fibrocartilage-like. In nine donors with at least 20 cells in both states, its CTSS pseudobulk was 1.100 log2 units above homeostatic chondrocytes, approximately 2.14-fold, with exact sign-flip p=0.003906. A COL10A1/IBSP/SPP1 hypertrophic-like state was lower by 1.214 log2 units, approximately 0.43-fold, across 11 donors, exact sign-flip p=0.003906.

An MMP3/INHBA/BMP2 activated cluster had very low CTSS and was almost entirely derived from OA donor OA1. Only two donors met the minimum-cell criterion for a matched comparison; the difference was 0.321 log2 units with sign-flip p=1.0. This cluster cannot support a general OA catabolic-state claim.

As a cluster-independent test, I compared the top and bottom quartiles of the predefined catabolic score within each donor. Ten of 11 donors had higher mean CTSS in the high-score quartile. The mean difference was only 0.0159 log1p units; paired t p=0.00244, Wilcoxon p=0.00488, exact sign-flip p=0.003906. Within-donor Spearman correlations were consistently positive but small, with mean rho 0.058 and range 0.019–0.090. Across donors, mean CTSS and mean catabolic score were not positively associated: Spearman rho −0.50, p=0.117. This is a weak within-donor association, not evidence that CTSS drives catabolism.

### CTSS does not track the encoded OA stage

In GSE104782, donor-stage CTSS mean log1p expression changed by −0.068 per stage, p=0.198; categorical-stage joint p=0.594; Friedman p=0.780. CTSS detection changed by −0.022 per stage, p=0.201. Adjusting for mean detected-gene count gave p=0.110 for expression and p=0.079 for detection, still without a positive trend. The result was also null at every QC threshold from 300 to 2,000 genes.

Within donor-stage pseudobulks, CTSS was associated with the composite catabolic score after controlling for donor and stage (coefficient 0.234, p=0.00502), and remained modest after additional adjustment for detected-gene count (coefficient 0.205, p=0.0462). The ECM score association was negative but not robust (p=0.0615 before and p=0.0930 after quality adjustment).

Gene-level models show why the composite result should not be promoted to “ECM degradation.” Controlling for donor and stage, CTSS was positively associated with CXCL8 (FDR 6.47×10^-8) and CXCL2 (FDR 3.75×10^-5), negatively associated with MMP3 (FDR 0.0129), and positively associated with PRG4 (FDR 0.0386). CTSS was not associated with MMP13 (p=0.294) or ADAMTS5 (p=0.863). COL2A1 and COMP had nominal negative associations but did not pass FDR. The coherent signal is therefore inflammatory/remodeling rather than a canonical MMP13/ADAMTS5 cartilage-degradation program.

### Disease–target conclusion

The public data support the following limited statement: **CTSS is present in human OA cartilage mainly in macrophage/monocyte populations, with a small relative increase in a fibrocartilage-like chondrocyte state and a weak within-donor association with inflammatory/catabolic expression.** They do not support CTSS enrichment in chondrocytes generally, CTSS induction in OA, or a link between CTSS and cartilage degeneration through MMP13/ADAMTS5. No result reaches perturbation, enzymatic-activity, or causal evidence. The disease–target link is therefore **weak/inconclusive, with the proposed cell-localization component contradicted**.

The missing observations are: CTSS protein abundance and activity in paired OA/control cartilage; a chondrocyte-specific CTSS loss- or gain-of-function experiment with matrix-degradation readouts; rescue experiments; and human genetic or longitudinal evidence connecting CTSS variation or activity to cartilage loss.

## Target–drug results

### Expression modulation was not reproduced in OA cells

The GEO searches for “riluzole chondrocyte,” “riluzole osteoarthritis,” and “riluzole cartilage” returned zero series. The broader riluzole RNA-seq hits concerned neural, infectious-disease, or cancer models rather than cartilage. I therefore found no raw OA-chondrocyte experiment in which riluzole-induced CTSS expression modulation could be reproduced or separated from direct target engagement. The search output is [GEO riluzole search](/app/analysis/results/geo_riluzole_search.txt).

### Primary human-CTSS enzyme screen

PubChem AID 501 is a deposited primary screen from the Penn Center for Molecular Discovery using recombinant human cathepsin S and Z-Phe-Arg-AMC substrate. The raw protocol states that each compound was present at 5 µM in a ten-compound mixture, with 0.04 µg/mL enzyme and a one-hour endpoint. I obtained the raw CSV from the PubChem FTP BioAssay archive, not from a curated target/activity database.

The AID contained 62,029 substance results: 33 active, 61,728 inactive, and 268 inconclusive. Riluzole was CID 5070, SID 855844. Its raw row reported:

- mixture 1: −6.46% inhibition; signal 11,197,500 FU, control mean 10,683,700, blank mean 2,731,660, Z′=0.52;
- mixture 2: −8.18% inhibition; signal 11,597,400 FU, control mean 10,906,000, blank mean 2,456,180, Z′=0.65.

I recomputed percent inhibition from the raw signal, control, and blank values and obtained −6.4612% and −8.1824%, exactly matching the deposited values. The riluzole signals were 0.57 and 0.90 control standard deviations above the control means, so the assay showed slightly more, not less, substrate cleavage. The same screen detected 33 active compounds, with median pooled inhibition values of 49.04% and 60.71%, demonstrating that the assay could detect inhibitors.

The raw record is [AID 501 riluzole row](/app/analysis/results/pubchem_AID501_riluzole_row.txt); recomputations are in [recomputed values](/app/analysis/results/pubchem_AID501_riluzole_recomputed.json) and [signal z-scores](/app/analysis/results/pubchem_AID501_riluzole_signal_z.json). The exact SID intersection is in [AID 501 SID mapping](/app/analysis/results/pubchem_AID501_riluzole_sids.json). Querying PubChem returned 306 AIDs mapped to CTSS and 2,467 AIDs containing riluzole; their only intersection was AID 501.

This is a **direct functional measurement**, but it is not a binding measurement and it is not a dose-response assay. The pooled format could mask or distort activity, although riluzole was tested in two different mixtures and both were negative. The defensible conclusion is no detectable CTSS inhibition at 5 µM under the deposited conditions, not proof that riluzole cannot bind CTSS.

### Structural docking and controls

I used three high-resolution human CTSS crystal structures with non-covalent ligands:

- 4P6G, 1.58 Å, ligand 2FZ;
- 2HHN, 1.55 Å, ligand GNQ;
- 6YYO, 1.50 Å, ligand Q1K.

I reconstructed missing atoms and added hydrogens at pH 6.5 with PDBFixer, parameterized receptors and ligands with Meeko, and docked with AutoDock Vina 1.2.7 in a 24 Å cube centered on each crystallographic ligand. The primary runs used exhaustiveness 32 and 20 modes.

The crystallographic positive controls validated the procedure:

- 4P6G/2FZ: top score −8.682 kcal/mol and top-pose symmetry-aware heavy-atom RMSD 0.827 Å;
- 6YYO/Q1K: top score −6.526 and top-pose RMSD 0.686 Å;
- 2HHN/GNQ: top score −8.243 and top-pose RMSD 2.081 Å; the second pose had RMSD 1.294 Å.

Thus two structures reproduced the crystal pose well, while the 2HHN top pose was slightly above a conventional 2 Å redocking threshold even though a near-native pose was present among the top two.

Riluzole top scores were similar across structures: −6.185, −6.150, and −6.069 kcal/mol. Its top poses were 3.77–4.29 Å from the catalytic Cys25 sulfur and 7.45–7.66 Å from His164; there was no covalent geometry. These distances are compatible with a non-covalent pocket pose but do not demonstrate binding. The small Q1K co-crystal ligand scored only 0.46 kcal/mol better than riluzole in its structure, showing directly that a favorable Vina score cannot distinguish a crystallographically bound ligand from a predicted pose.

To calibrate the score against experimental outcomes, I generated 3D conformers and docked riluzole, all 33 AID 501 actives, and the 50 inactive AID 501 compounds nearest to riluzole in standardized molecular weight, logP, hydrogen-bond donors/acceptors, rotatable bonds, aromatic rings, fraction sp3, formal charge, and fluorine count. All 84 compounds were docked under the same 4P6G protocol at exhaustiveness 16.

The results were:

- riluzole: −6.12 kcal/mol;
- matched inactives: median −7.282, mean −7.234, range −8.567 to −5.899;
- AID 501 actives: median −7.781, mean −7.858, range −10.259 to −5.644.

Forty-eight of 50 matched inactives scored at least as favorably as riluzole. The bootstrap 95% interval for that fraction was 0.90–1.00. The nearest ten actives had a median score of −7.80. Raw Vina score separated actives from matched inactives only modestly (ROC AUC 0.672), and score was strongly size-dependent among the inactives (Pearson r=−0.590, p=6.49×10^-6). Therefore the docking score is not a validated binding or inhibition measurement.

The main outputs are [docking control analysis](/app/analysis/results/docking_control_analysis.txt), [control scores](/app/analysis/results/docking_control_scores.tsv), [structure scores](/app/analysis/results/docking_structure_scores.tsv), [riluzole pose distances](/app/analysis/results/riluzole_pose_catalytic_distances.json), and [co-crystal pose distances](/app/analysis/results/cocrystal_catalytic_distances.json). The scripts are [select_docking_controls.py](/app/analysis/scripts/select_docking_controls.py), [dock_controls_parallel.sh](/app/analysis/scripts/dock_controls_parallel.sh), [analyze_docking_controls.py](/app/analysis/scripts/analyze_docking_controls.py), and [pose_distances.py](/app/analysis/scripts/pose_distances.py).

### Target–drug conclusion

The evidence does **not** establish direct riluzole engagement of human CTSS. The strongest observation is the negative primary enzyme screen, which is direct functional evidence against inhibition at 5 µM under the tested conditions. The docking result is only a prediction and is weaker than the scores of almost all property-matched inactive controls. No public measurement here supports a riluzole–CTSS binding constant or direct physical interaction.

The link is therefore **unsupported, with functional evidence against the proposed inhibitory mechanism**. This does not exclude weak binding, binding without inhibition, an allosteric site, or activity at concentrations not tested. Establishing engagement would require a purified-CTSS dose-response curve with an orthogonal assay, direct binding by SPR/ITC/DSF/NMR or another biophysical method, competition against a known CTSS inhibitor, and ideally a co-crystal or covalent-adduct experiment. A chondrocyte experiment showing that CTSS knockdown or a known CTSS inhibitor abolishes a riluzole phenotype would also be needed to connect the drug phenotype to this target.

## Limitations and provenance

- Single-cell RNA measures transcript, not secreted or lysosomal enzyme activity. Dropout is substantial for CTSS in chondrocytes.
- GSE255460 has only three control donors, and controls are not matched to OA donors by age, sex, or procedure in the GEO sample characteristics. Donor-level exact tests are consequently low-powered.
- Cell-state discovery used a stratified 46,571-cell subset; all-cell CTSS condition tests used all 148,176 QC-passing cells. Chondrocyte-state and macrophage-versus-chondrocyte tests used the labeled subset.
- The GSE104782 stage labels are encoded in cell names but are not defined in GEO sample metadata. They were treated as ordinal, not as a specific histological grade.
- Proteomic non-detection is not protein absence.
- AID 501 used mixtures and a single concentration. It does not provide an IC50 or a binding measurement.
- Vina scores are size-dependent and were not calibrated against a broad prospective set. The matched controls reduce, but do not eliminate, that limitation.
- I did not use ChEMBL, BindingDB, DrugBank, DGIdb, Open Targets, STRING, KEGG/Reactome, PubMed/Europe PMC conclusions, or the backing publication to obtain these conclusions.
