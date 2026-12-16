# CTSS in osteoarthritis and engagement by riluzole

## Verdict

| Link | Assessment | Highest evidence level reached |
|---|---|---|
| **Disease–target: CTSS in OA cartilage** | **Weak and partly contradictory.** CTSS is expressed by a small subset of OA chondrocytes and has a modest association with an inflammatory score in one ten-patient dataset. It is not enriched in chondrocytes relative to myeloid cells, does not consistently mark catabolic chondrocyte states, and is lower in damaged medial cartilage in two independent datasets. No direct ECM-degradation or causal perturbation evidence was found. | **Association, with patient-aware controls and negative replication.** No causal or direct activity measurement. |
| **Target–drug: riluzole–CTSS** | **Prediction only.** Riluzole has a reproducible predicted pose near the CTSS catalytic residues after successful redocking of a measured inhibitor. No deposited CTSS–riluzole structure or usable direct binding/inhibition measurement was found. Docking and expression modulation do not establish engagement. | **Structural prediction with redocking and surface controls.** No measured binding or inhibition. |

**The full proposed chain is not supported by the public evidence examined.** The data do not justify promoting CTSS as a chondrocyte-specific OA driver or riluzole as a directly measured CTSS inhibitor.

## Data and processing

| Data | Use and processing |
|---|---|
| **GSE104782**, human OA chondrocytes | Raw UMI matrix: 1,600 cells, ten patients. After filtering (200 genes/cell; three cells/genes), 1,597 cells and 18,880 genes remained. Counts were library-normalized to 10,000 and log1p-transformed. I independently clustered with 30 PCs, 20-neighbor graphs, and Leiden resolution 0.6. Mitochondrial transcripts were absent from the supplied matrix, so mitochondrial QC could not be applied. |
| **GSE152805**, paired OA cartilage and synovium | Nine raw 10x matrices: three synovial, three minimally damaged outer lateral cartilage (oLT), and three damaged medial cartilage (MT) libraries from the same three patients. Cells required 200 genes and <20% mitochondrial counts. The integrated object contained 36,827 cells. I used 1,500 variable genes, 40 PCs, Harmony across all nine patient × compartment libraries, and Leiden clustering. Chondrocytes were identified using ACAN, COL2A1, and cartilage origin. The final cartilage-only object contained 24,133 cells; nine chondrocyte states were then clustered. Harmony converged for the integrated object but reached its iteration limit for the chondrocyte object, so state labels have some clustering uncertainty. |
| **GSE98460**, paired medial/lateral cartilage microarrays | Quantile-normalized Affymetrix Human Gene 2.0 ST matrix. I joined transcript clusters to Entrez IDs using the platform annotation package and NCBI gene identity records, selected the highest-mean probe per gene, and analyzed 23 patient pairs. Region differences were medial minus lateral on the normalized log2 scale. |
| **GSE117999**, non-OA/OA cartilage | The supplied normalized matrix contained 20 of the 24 GEO samples: ten non-OA arthroscopic meniscectomy controls and ten OA samples. I compared groups using OLS with age, sex, and BMI covariates and HC3 standard errors. These controls are not healthy volunteers. |
| **PDB 2HHN and UniProt P25774** | The 1.55 Å human CTSS structure contains the non-covalent inhibitor GNQ on chain B. The mature-enzyme catalytic residues are Cys25, His164, and Asn184. |
| **PubChem CID 5070 and public assay records** | Riluzole identity was checked as InChIKey `FTALBRSUTCGOEG-UHFFFAOYSA-N`, formula C8H5F3N2OS, molecular weight 234.20. Its 3D SDF was used for docking. I also searched GEO for riluzole cartilage/OA perturbation series and PDB for riluzole-containing structures. |

For single-cell scores, the **catabolic score** used MMP1, MMP3, MMP9, MMP12, MMP13, MMP14, ADAMTS4, ADAMTS5, IL1B, CXCL8, CCL2, and PTGS2. The **homeostatic score** used ACAN, COL2A1, SOX9, PRG4, COMP, MATN3, MATN4, COL9A1/2/3, and CHAD. **CTSS was excluded from both scores.** Bulk scores were means of gene-wise z-scores using the same gene sets.

Single-cell associations used log-normalized expression, a patient random intercept, log library size, and cluster fixed effects. The three-patient region comparison also used raw CTSS counts and library sizes for paired pseudobulk values. These models reduce patient and depth confounding but cannot eliminate zero inflation, cell-state misspecification, or small-sample uncertainty.

## Link 1: CTSS in OA cartilage

### Chondrocyte enrichment is not supported

In GSE152805, cluster-level marker patterns identified a myeloid population using CD68, LYZ, AIF1, and FCGR3A, and chondrocytes using ACAN, COL2A1, and cartilage origin. Weighted mean log-normalized CTSS expression was:

| Population | Cells | CTSS mean |
|---|---:|---:|
| Myeloid | 1,469 | **1.8265** |
| T/NK | 297 | 0.3904 |
| Endothelial | 451 | 0.2274 |
| Fibroblast | 9,848 | 0.1597 |
| Chondrocyte clusters | 24,185 before the final cartilage-only filter | **0.0328** |

In the final cartilage-only chondrocyte object, CTSS was detected in **6.01%** of cells (mean 0.0326). Thus CTSS log-normalized expression was much higher in the OA myeloid population than in chondrocytes. This argues against a simple claim of CTSS enrichment in chondrocytes and leaves open a myeloid contribution to CTSS abundance in OA tissue.

Source: [cluster cell-type summary](../analysis/GSE152805/cluster_celltype_summary.csv), [chondrocyte cell table](../analysis/GSE152805/chondrocyte_cells.csv.gz).

### Catabolic association is dataset-dependent and does not establish ECM degradation

In GSE104782, the patient-aware model gave a positive CTSS–catabolic-score association (coefficient **0.1868**, 95% CI 0.140–0.233, p = 3.79×10⁻¹⁵) and a negative association with the homeostatic score (coefficient **−0.0664**, 95% CI −0.095 to −0.038, p = 5.0×10⁻⁶). However, sensitivity analyses weakened a broad “catabolic marker” interpretation:

- CTSS was detected in only **19.3%** of cells.
- The median within-patient Spearman correlation between CTSS and the catabolic score was **0.046**; correlations were positive in 8/10 patients.
- Mean CTSS was higher in the upper than lower catabolic quartile in 9/10 patients, but detection-based cluster enrichment was inconsistent.
- After cluster and patient adjustment, none of MMP3, MMP13, ADAMTS4, or ADAMTS5 was significantly associated with CTSS (all BH q ≈ **0.918**).

GSE152805 did not reproduce the score association. Across the nine chondrocyte states, CTSS detection ranged from **4.4% to 13.3%**, and the state-adjusted catabolic coefficient was **0.0058** (95% CI −0.006 to 0.018, **p = 0.347**). Pre-specified ECM models were also null after multiple-testing correction: MMP3 q = 0.0650, MMP13 q = 0.699, ADAMTS4 q = 0.771, and ADAMTS5 q = 0.568.

These results support, at most, a sparse inflammatory association in some OA chondrocytes. They do **not** show that CTSS causes MMP/ADAMTS expression or ECM cleavage.

Sources: [GSE104782 mixed models](../analysis/GSE104782/CTSS_mixed_catabolic.csv), [ECM models](../analysis/GSE104782/ECM_marker_mixed_models.csv), [patient sensitivity](../analysis/GSE104782/patient_sensitivity.csv), [GSE152805 states](../analysis/GSE152805/state_summary.csv), [GSE152805 ECM models](../analysis/GSE152805/ECM_marker_mixed_models.csv).

### Disease-severity comparisons argue against enrichment in damaged cartilage

Two independent comparisons produced the opposite direction to a simple disease-enrichment claim:

1. **GSE98460, 23 paired patients.** CTSS was lower in medial than lateral cartilage: mean difference **−0.848 log2 units** (95% CI −1.576 to −0.119; paired p = 0.0245; Wilcoxon p = 0.0163), with 17/23 patients lower in medial. In contrast, MMP13 was higher medially (**+1.165**, 95% CI 0.515–1.814; paired p = 0.00120), with 19/23 patients higher. CTSS change was not positively correlated with MMP13 change (Pearson r = 0.095, BH q = 0.747). CTSS change was inversely correlated with homeostatic-score change (r = −0.854, q = 1.3×10⁻⁶). The aggregate catabolic score itself did not differ between regions (p = 0.982).

2. **GSE152805, three paired patients.** Medial-minus-lateral pseudobulk CTSS differences were **−0.652, −0.442, and −0.941 log1p CPM**, so all three patients had lower CTSS in damaged medial cartilage. Mean cell-level detection was 4.76% medially versus 6.84% laterally. Three patients are insufficient for a robust population-level significance claim, but the direction agrees with GSE98460.

The non-OA comparison in GSE117999 also showed no CTSS enrichment: adjusted OA coefficient **−0.506** (95% CI −1.528 to 0.517, p = 0.332).

Sources: [23-pair results](../analysis/GSE98460/paired_region_results.csv), [change correlations](../analysis/GSE98460/CTSS_change_correlations.csv), [paired single-cell pseudobulk](../analysis/GSE152805/pseudobulk_region_paired.csv), [non-OA comparison](../analysis/GSE117999_OA_vs_nonOA.csv).

### Disease–target conclusion

The strongest defensible statement is: **CTSS is present in OA tissue and has a modest, dataset-dependent association with inflammatory cell states, but it is not generally enriched in chondrocytes or damaged cartilage, and its expression does not establish a matrix-degrading mechanism.** The data are consistent with an immune-associated source of CTSS and with loss of homeostatic programs, but they do not establish CTSS as a causal chondrocyte target.

## Link 2: Does riluzole directly engage CTSS?

### Controlled docking result

I removed GNQ from the CTSS chain used in the measured complex, added hydrogens at pH 7.4 with PDBFixer, and used a rigid receptor with AutoDock Vina 1.2.7. The same 24 × 24 × 24 Å box and scoring function were used for the catalytic-site comparisons. Riluzole's PubChem conformer had two active torsions.

The essential control was **redocking the measured GNQ inhibitor**. Its top pose had a **0.555 Å heavy-atom RMSD** from the crystallographic pose, supporting the receptor preparation and search for this site. This is pose validation, not affinity validation.

| Ligand | Catalytic-site top score | Exposed-surface top score | Catalytic-site preference* |
|---|---:|---:|---:|
| GNQ, measured-pose control | −9.084 kcal/mol | −6.930 kcal/mol | 2.154 kcal/mol |
| Riluzole | **−6.317 kcal/mol** | **−5.003 kcal/mol** | **1.314 kcal/mol** |

\*Surface score minus catalytic-site score; a positive value favors the catalytic site. The surface control was a solvent-exposed patch centered 21.8 Å from the measured ligand, on the same protein. It is a geometry control, **not an experimentally validated nonbinding site**. Scores are not free energies, Ki values, or IC50 values, and scores between ligands of different sizes should not be interpreted as affinity ratios.

Four additional riluzole seeds gave top scores from **−6.326 to −6.309 kcal/mol**, showing search reproducibility. The predicted top pose had nearest heavy-atom distances of **4.30 Å to Cys25 SG** and **3.34 Å to His164 N**. These distances describe a predicted catalytic-pocket neighborhood; they are not measured contacts or hydrogen bonds.

Sources: [docking summary](../analysis/docking/docking_summary.csv), [validation](../analysis/docking/validation_summary.json), [pose contacts](../analysis/docking/riluzole_contacts.csv), [docking controls figure](../analysis/docking/docking_controls.png).

### Direct experimental evidence remains unavailable

- An exact InChIKey search returned **eight riluzole-containing PDB entries**, covering ion channels, Notum, and SARS-CoV-2 nucleoprotein. **None overlapped the 68 CTSS entries.** Absence of a deposited complex is not proof of nonbinding, but no structural measurement of CTSS–riluzole engagement was found.
- PubChem assay **501** is explicitly a human cathepsin S biochemical screen and lists riluzole (SID 855844). Its description reports mixture screening and confirmatory testing, but the available record supplied **no compound-level activity value for riluzole**, and the raw-data endpoint returned no usable signal. Therefore this record cannot be used quantitatively for or against engagement. I did not use curated activity labels as evidence.
- GEO searches returned no riluzole OA/cartilage perturbation series that could be reanalyzed. Even a reproduced change in CTSS RNA after riluzole treatment would be target-expression modulation, not direct engagement.

**Target–drug conclusion:** the evidence reaches a **reproducible docking prediction with a validated redocking control**, not direct engagement. Riluzole may occupy the CTSS catalytic neighborhood in this calculation, but direct human CTSS binding or inhibition remains unmeasured in the usable public data.

## What observations are missing?

For the disease link, the missing observations are:

1. CTSS protein and catalytic activity localized specifically to chondrocytes versus synovial myeloid cells in paired lesional and preserved cartilage.
2. A direct link between that activity and specific ECM cleavage products or matrix release in cartilage explants.
3. A controlled CTSS perturbation (selective inhibitor, CRISPR, or rescue experiment) showing that altering CTSS changes cartilage degeneration, with off-target and viability controls. Correlation with MMP3, MMP13, or ADAMTS transcripts is insufficient.

For the drug link, the missing observations are:

1. A recombinant human CTSS dose–response assay with riluzole, reporting Ki or IC50, substrate and enzyme concentrations, time dependence, and a known CTSS inhibitor as positive control. An inactive analog and aggregation and redox controls would address nonspecific effects.
2. An orthogonal direct-binding method such as SPR, ITC, MST, or a cellular thermal-proteome-profiling experiment with appropriate target controls.
3. Ideally, a catalytic-site competition experiment or a CTSS–riluzole crystal/cryo-EM structure to test the predicted pose.

Until at least the enzyme assay and an orthogonal binding experiment are available, **riluzole engagement of CTSS should be labeled hypothetical**.

## Reproducibility index

The main executed pipelines are [GSE104782 analysis](../analysis/cartilage_GSE104782.py), [GSE152805 pipeline](../analysis/cartilage_GSE152805.py), [GSE98460 analysis](../analysis/bulk_GSE98460.py), [non-OA comparison](../analysis/healthy_GSE117999.py), [docking](../analysis/run_docking.py), [surface control](../analysis/run_surface_docking.py), and [contact analysis](../analysis/analyze_contacts.py). Logs and intermediate tables are under `/app/analysis/`; the primary single-cell figure is [chondrocyte states](../analysis/GSE152805/umap_chondrocytes.png), and the paired bulk figure is [CTSS, MMP13, and catabolic score](../analysis/GSE98460/paired_CTSS_MMP13_catabolic.png).
