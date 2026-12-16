# TNIK in idiopathic pulmonary fibrosis and rentosertib engagement

## Executive conclusion

The public raw data support **part of the proposed chain, but not the full chain**.

For the disease–target link, TNIK is **not consistently elevated in IPF lung tissue**. A random-effects summary of seven whole-lung cohorts gives a lower IPF-versus-control log2 expression difference of **−0.378** (95% CI **−0.572 to −0.184**, `p=1.37e-4`, `I²=63.5%`). The result remains negative after leaving out the most influential cohort. In contrast, the fibroblast evidence is heterogeneous: one 43-sample primary-fibroblast RNA-seq cohort shows higher TNIK in IPF (`log2FC=0.955`, BH-adjusted `p=0.00415`), while a smaller regional cohort is null in both apical and basal regions and two microarray cohorts are null or lower. A donor-paired single-cell analysis provides a narrower activation-state signal: within IPF lungs, myofibroblasts contain more TNIK than PLIN2+ fibroblasts (`p=0.00254`, BH-adjusted `p=0.0254`), but the myofibroblast-versus-fibroblast comparison and the IPF-versus-control myofibroblast comparison do not survive correction. Across seven independent proxies of fibrosis severity, the pooled effect is essentially zero (`−0.029`, 95% CI `−0.261 to 0.202`, `p=0.805`). No analyzed public dataset perturbs TNIK itself in IPF cells or lung tissue, so the disease link remains **association**, not causation.

For the target–drug link, the evidence is much stronger. PDB **8ZML** is a 2.489 Å X-ray structure of the human TNIK kinase domain containing two full-occupancy copies of the RCSB chemical component **A1D8H**, named rentosertib. PubChem CID **164938183** and A1D8H have the same formula, exact mass, and InChIKey. Deposited electron density supports the ligand, and superposition onto adenosine- and AMPPNP-bound TNIK places rentosertib in the ATP pocket. This is **direct structural binding evidence**. It strongly supports an ATP-site, mutually exclusive binding mode, but it does not by itself establish catalytic inhibition or ATP-competitive enzyme kinetics. RCSB contains no binding-affinity record for 8ZML, and no allowed raw ATP-shift or concentration-response enzyme data were identified in the sources searched. The appropriate label is therefore **direct binding plus strong structural prediction of ATP competition**, not measured ATP-competitive inhibition.

## Evidence rules and scope

The analysis used GEO raw counts, FPKM matrices, processed microarray intensities, single-cell raw counts and metadata; PubChem compound identity and SDF records; RCSB coordinates, structure factors and validation data; and UniProt sequence and domain annotations. The conclusions were calculated from those inputs.

No conclusion or numerical value was taken from the backing publication, PubMed, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL, BindingDB, Wikipedia, or a chat assistant. PubChem BioAssay records were not used because their provenance was BindingDB, ChEMBL, or the backing article. The report uses PubChem only for compound identity and structure.

The functional drug-data search covered the public structural archive, GEO, and PubChem identity/structure records. It did not use patents or literature tables as substitutes for the excluded assay databases.

## Disease–target data and methods

### Whole-lung cohorts

The whole-lung analysis used seven GEO cohorts:

| Cohort | Independent unit used | Data and model |
|---|---:|---|
| GSE92592 | 39 lungs | Raw counts; PyDESeq2 `~ disease` |
| GSE53845 | 48 lungs | Agilent log2 intensities; Welch tests and sex-adjusted OLS |
| GSE24206 | 17 patients | RMA log2 values; repeated lobes averaged within patient |
| GSE124685 | 16 donors | Regional FPKMs averaged within donor before testing |
| GSE83717 | 11 lungs | `log2(FPKM+1)`; Welch test |
| GSE199949 | 21 subjects | Raw counts; central and peripheral sites analyzed separately; within-subject site model |
| GSE99621 | 6 donors | Multiple regions summed to donor-by-appearance pseudobulk before PyDESeq2 |

For raw-count data, PyDESeq2 estimated size factors, dispersions, log2 fold changes, Wald statistics, and BH-adjusted p-values. Repeated regions were not treated as independent patients. GSE24206 was collapsed to patient means; GSE124685 to donor means; GSE99621 to donor-by-appearance pseudobulk; and GSE199949 paired site analyses included subject fixed effects.

### Fibroblast and perturbation cohorts

The fibroblast analysis used GSE301181 (43 primary fibroblast samples), GSE185492 (24 apical/basal fibroblast samples), GSE44723 (14 cultured fibroblast donors), GSE71351 (12 IPF rapid/slow/normal fibroblast donors), and GSE209929 (paired fibrotic/non-fibrotic-area fibroblasts from three IPF patients). Microarray probes were analyzed separately with BH correction across the TNIK probe family. The primary probe was prespecified where possible: the RefSeq-mapped Agilent probe `A_24_P350576`, the Affymetrix exemplar probe `211828_s_at`, or the sole platform probe.

GSE301181 and GSE185492 did not expose donor identifiers in their GEO metadata. Their samples were therefore treated as the independent units supplied by the archive, and GSE185492 apical and basal regions were analyzed separately rather than as a paired model. This is a limitation of those two cohorts.

Four TGF-β perturbation datasets were analyzed:

- GSE102674: one donor, four replicates per condition, 24 hours;
- GSE178518: one donor, three vehicle/media and three vehicle/TGF-β samples, 24 hours;
- GSE272972: one donor, three CRISPR-control samples per condition, 24 hours;
- GSE1724: nine donor lines, paired medium/TGF-β samples, 4 hours.

The first three used raw-count PyDESeq2 models. GSE1724 used paired log2 intensities. ACTA2, COL1A1, COL1A2, COL3A1, CTGF/CCN2, POSTN, and CTHRC1 were used as activation controls.

### Single-cell analysis

GSE135893 contained a 33,694-by-220,213 sparse matrix with **338,061,955 nonzero entries**. The matrix was streamed once and only a prespecified 13-gene panel was retained. Author cell-type annotations were used; they were not independently reclustered. The IPF/control subset contained **89,326 cells from 22 donors**.

To avoid cell-level pseudoreplication, counts and total UMIs were summed into donor-by-cell-state pseudobulk. Cell states with fewer than five cells in a donor were excluded from paired state tests. IPF-versus-control comparisons used donor-level `log1p(CP10K)`. Within-donor myofibroblast-versus-fibroblast and myofibroblast-versus-PLIN2+ fibroblast comparisons used paired tests. BH correction was applied across the ten target-level single-cell tests.

### Exploratory synthesis

DerSimonian–Laird random-effects summaries were calculated across one prespecified contrast per cohort. Cohorts were assumed independent by GEO accession because public metadata did not permit cross-study patient deduplication. These summaries are exploratory and are reported with heterogeneity, prediction intervals, and leave-one-out or scope-restricted sensitivities.

## Disease–target results

### Whole-lung TNIK is lower, not higher, in IPF

| Dataset | Contrast | log2 effect | p or adjusted p | Interpretation |
|---|---|---:|---:|---|
| GSE92592 | IPF vs control | −0.420 | BH `p=0.00255` | Lower in IPF |
| GSE53845 | IPF vs control, RefSeq probe | −0.369 | BH `p=2.97e-4` across two probes | Lower in IPF |
| GSE24206 | IPF vs healthy, exemplar probe | −0.052 | `p=0.752` | Null |
| GSE124685 | Donor-mean IPF vs control | −0.279 | `p=0.0846` | Lower direction, imprecise |
| GSE83717 | IPF vs control | −0.204 | `p=0.540` | Null |
| GSE199949 | Peripheral IPF vs peripheral control | −1.080 | BH `p=4.39e-6` | Lower in IPF |
| GSE99621 | Scarred IPF vs healthy, donor pseudobulk | −0.270 | BH `p=0.627` | Lower direction, low power |

The random-effects result across all seven cohorts was **−0.378** (95% CI `−0.572 to −0.184`, `p=1.37e-4`, `I²=63.5%`, prediction interval `−0.945 to 0.190`). Leaving out GSE199949 reduced heterogeneity to zero and still gave **−0.320** (95% CI `−0.425 to −0.214`, `p=3.25e-9`). Leaving out GSE53845 also retained a negative result (`−0.384`, 95% CI `−0.650 to −0.117`, `p=0.00482`).

The negative tissue result is not explained by a failed disease signal. In GSE92592, for example, IPF lungs had much higher COL1A1 (`log2FC=3.64`), COL3A1 (`3.45`), CTHRC1 (`3.30`), POSTN (`2.53`), and ACTA2 (`1.21`), all with small adjusted p-values, while TNIK was lower. GSE53845 similarly showed higher COL1A1, COL1A2, COL3A1, CTHRC1, and POSTN in IPF. These controls establish that the cohorts capture fibrosis but do not show a tissue-wide TNIK increase.

This is evidence against a simple model in which higher total lung TNIK tracks IPF. It does not rule out increased TNIK in a small cell population whose contribution is diluted or opposed by changes in other cell types.

### Fibroblast evidence is heterogeneous

| Dataset | Contrast | log2 effect | p or adjusted p | Interpretation |
|---|---|---:|---:|---|
| GSE301181 | IPF vs control primary fibroblasts | +0.955 | BH `p=0.00415` | Higher in IPF |
| GSE185492 | Basal IPF vs control | −0.124 | BH `p=0.910` | Null |
| GSE185492 | Apical IPF vs control | +0.059 | BH `p=1.00` | Null |
| GSE44723 | Fibrosis vs normal, exemplar probe | −0.401 | `p=0.251` | Null/lower direction |
| GSE71351 | IPF vs normal | −0.050 | `p=0.943` | Null |

The four-cohort fibroblast random-effects estimate was **+0.121** (95% CI `−0.555 to 0.797`, `p=0.726`, `I²=75.8%`). Restricting to the three explicitly IPF cohorts gave **+0.308** (95% CI `−0.518 to 1.134`, `p=0.465`, `I²=76.9%`). Thus, the large GSE301181 result is real within that dataset but is not independently reproduced by the other cohorts.

GSE301181 also showed higher COL3A1 (`log2FC=1.44`, BH `p=0.00122`) and COL1A2 (`0.710`, BH `p=0.0427`) in IPF fibroblasts, supporting a fibrotic expression phenotype. However, ACTA2 and CTHRC1 were not higher in that contrast, so the cohort is not a uniform myofibroblast-activation model.

### Single-cell data support a restricted activation-state signal

Among mesenchymal annotations, myofibroblasts had the highest average TNIK abundance: **1,009 cells from 21 donors**, 15.6% TNIK-positive, mean 0.391 CP10K. Fibroblasts had 292 cells from 20 donors, 7.5% positive, mean 0.161 CP10K; PLIN2+ fibroblasts had 1,173 cells from 11 donors, 8.5% positive, mean 0.137 CP10K. HAS1-high fibroblasts had 179 cells but came from only one donor and were not used for inference.

The donor-aware target tests were:

| Contrast | Effect on `log1p(CP10K)` | Raw p | BH p | Result |
|---|---:|---:|---:|---|
| IPF vs control, all mesenchymal cells | +0.034 | 0.338 | 0.423 | Null |
| IPF vs control, myofibroblasts | +0.116 | 0.0909 | 0.227 | Trend only |
| IPF vs control, fibroblasts | −0.046 | 0.567 | 0.630 | Null |
| IPF myofibroblast vs fibroblast, paired | +0.186 | 0.02397 | 0.104 | Nominal, not corrected |
| IPF myofibroblast vs PLIN2+ fibroblast, paired | +0.195 | 0.00254 | 0.0254 | Supported |
| Control myofibroblast vs fibroblast, paired | +0.030 | 0.791 | 0.791 | Null |
| IPF minus control state response | +0.156 | 0.240 | 0.400 | Not demonstrated |
| IPF state-level correlation with activation score | Spearman ρ=0.341 | 0.0313 | 0.104 | Nominal, not corrected |

The cell-state labels behaved as expected: in IPF donors, myofibroblasts exceeded paired fibroblasts in ACTA2 (`+1.43`, `p=3.88e-4`), COL1A1 (`+1.70`, `p=6.68e-4`), COL1A2, COL3A1, CTGF, POSTN, and CTHRC1. This supports the annotation quality. The TNIK result is nevertheless modest: one corrected state contrast is positive, while the disease interaction is not significant. The single-cell evidence therefore supports **association with a fibrogenic fibroblast state**, not a general IPF-versus-control increase.

### TNIK does not track fibrosis severity in the available cohorts

| Dataset | Severity proxy | log2 effect | p or adjusted p |
|---|---|---:|---:|
| GSE24206 | Advanced vs early IPF, patient means | −0.081 | `p=0.526` |
| GSE53845 | Explant/transplant vs biopsy | −0.065 | `p=0.596` |
| GSE199949 | Peripheral vs central IPF, paired | −0.129 | BH `p=0.716` |
| GSE99621 | Scarred vs normal-appearing IPF, donor paired | −0.071 | BH `p=1.00` |
| GSE44723 | Rapid vs slow fibrosis fibroblasts | −0.769 | probe-BH `p=0.166` |
| GSE71351 | Rapid vs slow IPF fibroblasts | +0.262 | `p=0.714` |
| GSE209929 | Fibrotic vs non-fibrotic-area fibroblasts | +0.307 | probe-BH `p=0.121`, only 3 pairs |

The seven-cohort random-effects estimate was **−0.029** (95% CI `−0.261 to 0.202`, `p=0.805`, `I²=69.3%`). Excluding the three-pair GSE209929 study gave **−0.102** (95% CI `−0.247 to 0.043`, `p=0.170`, `I²=0`). The available data therefore do not support a monotonic relationship between TNIK expression and fibrosis severity.

These severity proxies are imperfect. “Advanced,” “peripheral,” “scarred,” “rapid,” and “explant” are not identical biological quantities, and several cohorts have small donor counts. The conclusion is not that severity cannot matter; it is that the public datasets analyzed do not demonstrate it.

### TGF-β perturbation is strongly context dependent

| Dataset | Time | TNIK log2FC | p or adjusted p |
|---|---:|---:|---:|
| GSE102674 | 24 h | +0.847 | `2.60e-16` |
| GSE178518 | 24 h | −0.325 | `0.00881` |
| GSE272972 | 24 h | +0.300 | `0.01896` |
| GSE1724 | 4 h | −0.951 | paired `p=0.00728` |

All three 24-hour experiments strongly induced canonical activation markers. For example, GSE102674 increased ACTA2 by 5.75 log2 units and CTHRC1 by 2.04; GSE178518 increased ACTA2 by 2.36 and CTHRC1 by 3.48; GSE272972 increased ACTA2 by 6.17 and CTHRC1 by 2.46. Despite successful activation, TNIK moved in opposite directions.

The four-study random-effects estimate was **−0.004** (95% CI `−0.667 to 0.659`, `p=0.990`, `I²=96.6%`). Restricting to 24 hours gave **+0.274** (95% CI `−0.423 to 0.971`, `p=0.441`, `I²=97.0%`). These experiments perturb TGF-β, not TNIK. They show that TNIK is responsive to profibrotic stimulation in some contexts, but they do not establish that TNIK is required for activation or that its response is consistently positive.

### Disease–target verdict

The disease link is **partial and heterogeneous**:

- Tissue-wide IPF association: **not supported as an increase**; independent cohorts converge on lower or null TNIK.
- Fibroblast activation association: **supported in one primary-fibroblast cohort and one corrected single-cell state contrast**, but not reproduced consistently across all cohorts.
- Severity association: **not supported** by seven public severity proxies.
- Causality: **not established**; no IPF-specific TNIK loss-of-function, degradation, or rescue dataset was found in the GEO search.

The missing observation is a donor-aware IPF experiment that directly perturbs TNIK in fibroblasts or lung tissue, with non-targeting controls, rescue, and fibrotic readouts. Protein abundance and kinase activity are also missing from the disease analysis; all disease evidence here is transcriptomic.

## Target–drug data and methods

### Chemical identity

PubChem CID 164938183 is titled `Ins018_055`, includes `Rentosertib` among its synonyms, and has formula `C27H30FN7O`, exact mass 487.2495868, and InChIKey `ZVDNXHUSIKGTSF-UHFFFAOYSA-N`. The RCSB component A1D8H is named `Rentosertib` and has the same formula, exact mass, and InChIKey. Their canonical SMILES differ only in the tautomeric representation of an imidazole; the InChIKey and formula match.

RCSB chemical-component search found exactly one entry containing A1D8H: **8ZML**. A UniProt-based search found 12 public human TNIK structures, so the rentosertib complex has no independent crystallographic replicate in the archive.

### Structural analysis

PDB 8ZML was parsed directly from the mmCIF coordinates. The polymer maps to human UniProt **Q9UKE5**; all 301 modeled residues in chain A and all 300 in chain B matched the UniProt sequence at their author residue numbers. UniProt annotates the protein kinase domain at residues 25–289 and ATP-binding sites at residues 31–39 and 54.

The analysis measured:

- all protein–ligand atom contacts within 4 Å;
- polar contacts within 3.5 Å;
- ligand occupancy, B factors, and copy-to-copy reproducibility;
- superposition of 8ZML onto AMPPNP-bound 7XZR, adenosine-bound 8WM0, and inhibitor-bound 5D7A;
- deposited 2mFo-DFc and mFo-DFc density at every ligand heavy atom;
- RCSB ligand and model validation metrics.

No docking or molecular dynamics was used.

## Target–drug results

### Rentosertib is directly observed in the human TNIK kinase domain

PDB 8ZML is an X-ray structure at **2.489 Å**, with `Rwork=0.2556` and `Rfree=0.3263`. It contains two rentosertib copies, one in each kinase-domain chain:

| Copy | Heavy atoms | Occupancy | Mean ligand B | Mean protein B | Contact residues ≤4 Å |
|---|---:|---:|---:|---:|---:|
| Chain A | 36 | 1.0 | 48.83 Å² | 67.48 Å² | 23 |
| Chain B | 36 | 1.0 | 52.20 Å² | 71.72 Å² | 22 |

The two copies are internally consistent. After superposing 296 common Cα atoms, the ligand heavy-atom RMSD was **1.384 Å**, the pocket-residue Jaccard overlap was **0.875**, and 20 pocket residues were shared. This is copy reproducibility within one crystal, not an independent structural replicate.

The deposited 2mFo-DFc map strongly supports the ligand. The map was calculated from the deposited `FWT/PHWT` coefficients; the difference map used `DELFWT/PHDELWT`. Each map was normalized to zero mean and unit RMS over the unit cell. Across 72 ligand heavy atoms in the two copies, mean 2mFo-DFc density was **2.18σ**, 91.7% of atoms were at least 1σ, and 61.1% were at least 2σ. For comparison, 75.6% of protein atoms were at least 1σ and 35.0% were at least 2σ. Mean mFo-DFc difference density at ligand atoms was 0.032σ. Chain A had 97.2% of ligand atoms at ≥1σ; chain B had 86.1%.

RCSB ligand validation independently gave rentosertib real-space correlation coefficients of **0.930** and **0.903**, RSR values of **0.089** and **0.119**, complete occupancy, complete atom coverage, and zero intermolecular clashes. The model overall had clashscore 1.01, 0.68% Ramachandran outliers, 1.92% rotamer outliers, and 99.89% diffraction completeness.

There is an important structural limitation: both rentosertib copies have **12 Mogul bond outliers and 7 angle outliers**, with bond RMSZ values of 2.71 and 2.70. The ligand is well supported by density, but its local geometry is not ideal. Fine contact distances should therefore be interpreted cautiously.

### The binding site is the ATP pocket

The rentosertib pocket contains residues 31, 33, 34, 39, and 54, all within or at the UniProt-annotated ATP-binding regions. Repeated polar contacts in both copies were:

- Cys108 backbone N to ligand O01: 3.04 Å in chain A and 3.19 Å in chain B;
- Lys54 NZ to ligand N27: 3.37 Å and 3.40 Å;
- Met105 SD to ligand N19: 3.44 Å and 3.45 Å.

The first two are plausible polar interactions; the sulfur–nitrogen contact is listed as a polar contact rather than asserted as a hydrogen bond.

Superposition provides independent structural convergence:

| Reference | Ligand | Protein Cα RMSD | Ligand centroid distance | Rentosertib atoms within 3 Å | Pocket Jaccard |
|---|---|---:|---:|---:|---:|
| 7XZR | AMPPNP | 1.287 Å | 4.345 Å | 50.0% | 0.464 |
| 8WM0 | Adenosine | 1.088 Å | 1.561 Å | 50.0% | 0.500 |
| 5D7A | Different inhibitor | 1.806 Å | 1.448 Å | 72.2% | 0.520 |

The larger AMPPNP centroid distance reflects its phosphate tail; the adenosine centroid is only 1.56 Å from rentosertib. The shared pockets include the ATP-site residues and the region around Met105, Cys108, and Asp171. Rentosertib extends beyond the adenosine footprint into adjacent pocket space, explaining why only half its atoms are within 3 Å of adenosine.

These observations establish that rentosertib occupies the ATP-binding site in the crystal and would be sterically incompatible with ATP bound in the same pose. That is strong structural support for an ATP-competitive binding mode.

### What is not established

The structure does not measure catalysis, inhibition constant, binding affinity in solution, or the ATP dependence of inhibition. RCSB has no binding-affinity record for 8ZML. No allowed raw dataset was identified in the sources searched that:

- measures TNIK activity across multiple rentosertib concentrations and ATP concentrations;
- fits competitive, noncompetitive, and mixed-inhibition models;
- shows an ATP-dependent shift in IC50;
- measures direct solution binding by SPR, ITC, DSF, or a related method;
- demonstrates cellular target engagement in IPF fibroblasts or lung tissue.

Accordingly, “rentosertib binds TNIK directly” is a **direct structural measurement**. “Rentosertib is ATP-site” is **direct structural localization with independent ATP-analog convergence**. “Rentosertib produces ATP-competitive inhibition” is a **strong mechanistic prediction**, not a demonstrated kinetic result from the allowed public data.

## Integrated chain verdict

| Link | Verdict | Evidence level | Reason |
|---|---|---|---|
| TNIK is elevated in IPF lung tissue | Not supported as a general increase | Association; independent convergence | Seven-cohort pooled effect is negative |
| TNIK is associated with fibroblast activation | Partially supported | Association; donor-paired single-cell state test | One primary-fibroblast cohort and one corrected state contrast are positive; other cohorts are heterogeneous |
| TNIK tracks fibrosis severity | Not supported | Association across seven proxies | Pooled effect is near zero |
| TNIK is causal in IPF fibrosis | Not established | Missing perturbation | No IPF-specific TNIK loss-of-function or rescue data |
| Rentosertib binds human TNIK kinase domain | Supported | Direct X-ray measurement | Two density-supported ligand copies in human TNIK |
| Rentosertib occupies the ATP site | Supported | Direct structural localization plus independent convergence | Overlap with adenosine/AMPPNP pockets and UniProt ATP-site residues |
| Rentosertib is ATP-competitive | Strongly predicted, not kinetically established | Structural prediction | No raw ATP-shift or enzyme-kinetic measurement analyzed |
| Full disease–target–drug chain | Incomplete | Mixed evidence | Strong target engagement, partial disease rationale, no causal or severity link |

## What would close the gaps

For the disease link, the decisive missing evidence is a donor-aware perturbation experiment in primary IPF fibroblasts, precision-cut lung slices, or an IPF lung model that compares TNIK knockdown/CRISPR loss or selective degradation with non-targeting controls, includes rescue with wild-type or kinase-dead TNIK, and measures collagen deposition, ACTA2, matrix stiffness, and viability. A spatial protein/phosphoprotein study that relates TNIK abundance or activity to fibroblastic foci, microCT/histologic fibrosis, FVC, and DLCO would directly test severity.

For the drug link, the missing experiment is a purified human TNIK kinase assay across a rentosertib concentration series and multiple ATP concentrations, with global fits to competitive, noncompetitive, and mixed models. A direct solution-binding measurement and an orthogonal cellular target-engagement assay would separate binding from inhibition. A higher-resolution independent co-crystal with improved ligand geometry would also address the geometry-outlier limitation.

## Reproducibility

The code is under `/app/analysis/`; the execution map is in `/app/analysis/README.md`. Key outputs are:

- `/app/analysis/tables/rnaseq_analysis_summary.tsv`
- `/app/analysis/tables/microarray_analysis_summary.tsv`
- `/app/analysis/tables/GSE135893_donor_aware_results.tsv`
- `/app/analysis/tables/meta_analysis_inputs.tsv`
- `/app/analysis/tables/meta_analysis_results.tsv`
- `/app/analysis/tables/meta_analysis_sensitivity.tsv`
- `/app/analysis/tables/rentosertib_chemical_identity.json`
- `/app/analysis/tables/8ZML_target_identity.json`
- `/app/analysis/tables/8ZML_structural_analysis.json`
- `/app/analysis/tables/8ZML_rentosertib_contacts_4A.tsv`
- `/app/analysis/tables/8ZML_rentosertib_polar_contacts_3p5A.tsv`
- `/app/analysis/tables/8ZML_ligand_density_summary.json`
- `/app/analysis/tables/8ZML_RCSB_ligand_validation.tsv`
- `/app/analysis/tables/raw_data_manifest.tsv`

Command outputs and API responses are in `/app/analysis/logs/`. Package versions are recorded in `/app/analysis/environment.txt`.
