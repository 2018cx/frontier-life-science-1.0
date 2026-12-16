# HRH1 in allergic rhinitis and chlorphenamine engagement

## Scope and evidence grades

I rebuilt the two links from public records under `/app/analysis/raw/` and processed them with scripts under `/app/analysis/scripts/`. I did not use drug labels, pharmacopoeias, mechanism/activity records from the excluded pharmacology databases, or docking scores. The evidence labels below are deliberately different:

- **Association:** RNA or genotype distribution differs or localizes across groups.
- **Prediction:** an estimate from a QTL instrument or an exposure-ratio calculation.
- **Perturbation with controls:** an intervention is compared with a vehicle/control state.
- **Direct measurement:** the receptor–ligand measurement or functional response was assayed.
- **Independent convergence:** different data types point to the same component, without proving the complete causal chain.

The gene is HRH1 (Ensembl ENSG00000196639, chr3:11,137,093–11,263,731 on GRCh38; UniProt P35367, 487 amino acids). PubChem CID 2725 is chlorphenamine/chlorpheniramine, formula C16H19ClN2, molecular weight 274.79, InChIKey `SOYKEARSMXGVTM-UHFFFAOYSA-N`. The downloaded 3D SDF and the Secondary Pharmacology Database (SPD) drug identity agree on that InChIKey and structure.

## Data and processing

| Record | What was retrieved | What was computed |
|---|---|---|
| GEO GSE197289 | Human trigeminal-ganglion snRNA raw counts (`dgCMatrix`, 32,214 genes × 38,028 nuclei), metadata, and three human donors | Sparse HRH1 counts extracted directly; normalized to log2(CP10k + 1) using each cell's `colSums`; summaries by neuronal/non-neuronal class, annotated subtype, and donor |
| GEO GSE207083 | Deposited log-normalized matrices for FACS-sorted human nasal endothelial cells from two donors (one male, one female) | HRH1 row retained without re-scaling; positive fraction and distribution calculated separately per donor |
| GEO GSE207084 | Mouse nasal endothelial-cell matrices from an allergic-rhinitis model and control, with matching GEO processing | Hrh1 row extracted for the within-dataset AR comparison |
| GEO GSE43523 | Non-normalized Illumina HumanRef-8 v3 intensities for 12 nasal epithelial samples, probe annotation GPL6883, and the submitter's processed series matrix | HRH1 probe `ILMN_1673953` compared in 5 controls versus 7 seasonal-AR samples with Welch and Mann–Whitney tests; raw signal/detection probabilities and the processed matrix were checked separately |
| GEO GSE288682 | Raw count matrix for 36 primary nasal basal-cell samples (6 control and 6 AR donors; fresh, cultured, and Der p1-treated) | Row sums across all 60,650 genes gave library sizes; counts converted to CPM and log2(CPM + 1); within-genotype paired Der p1-versus-culture Wilcoxon tests and control-versus-AR tests |
| GTEx v8 and GWAS Catalog GCST90476021 | GTEx HRH1 single-tissue cis-eQTL table, and the harmonized PheCode 476 allergic-rhinitis summary-statistics interval retrieved with the published tabix index (92,310 cases and 311,377 controls) | rs4684757 was harmonized to the C allele. A one-SNP Wald ratio was calculated as outcome log-OR divided by GTEx normalized effect size; delta-method SE included uncertainty in both terms |
| Zenodo SPD record 7378746 | `Dataset_S1.xlsx`, `SI_tables_release.xlsx`, and the Supplementary Table S2 assay metadata | Chlorphenamine HRH1 binding, agonist, and antagonist results extracted; assay formats verified; secondary compiled peak concentration compared with assay potency |
| ClinicalTrials.gov, RCSB, PubChem | Study and protocol records, protein-structure search, and compound structure (excluding mechanism conclusions from PubChem) | Checked whether a human clinical concentration time course or deposited HRH1–chlorphenamine structure was available |

The processed outputs are in `/app/analysis/processed/`, including `gse197289_hrh1.json`, `gse207083_two_donors_hrh1.json`, `gse43523_hrh1.json`, `gse288682_hrh1.json`, `mr_single_rs4684757_hrh1.json`, and `drug_target_hrh1.json`.

## Link 1: disease to HRH1

**Answer:** The data support receptor availability in human trigeminal sensory neurons and a subset of nasal vascular endothelial cells, including enrichment in particular neuronal states. They do not establish that histamine acting through those cell types causes sneezing, rhinorrhoea, or itch in human allergic rhinitis. This is an **association plus biological convergence**, not a causal result.

### Receptor distribution

In GSE197289, HRH1 was detected in 2,346 of 38,028 human trigeminal nuclei (6.17%). Detection was more frequent in cells annotated as neurons than non-neurons: 541/3,873 (13.97%) versus 1,805/34,155 (5.28%). This is a descriptive cell-level comparison and is not treated as an independent-sample test because multiple nuclei come from three donors. The donor-level HRH1-positive fractions were similar: 6.10% (929/15,233), 5.70% (1,052/18,465), and 8.43% (365/4,330).

The neuronal signal was strongly subset-dependent rather than pan-neuronal. In small annotated subsets, HRH1 was detected in 117/137 SST cells (85.4%; median 11.56 CP10k) and 111/174 NP cells (63.8%; median 6.36 CP10k). In larger populations it was much less frequent: 145/1,017 PEP cells (14.3%), 47/1,089 NF2 cells (4.3%), and 5/144 TRPM8 cells (3.5%). The SST and NP enrichments appeared in both donors with substantial numbers of those cells; donor 3 had only 3 SST and 4 NP cells, so that donor adds little precision. The result supports a capacity for histamine sensing in a neuronal subset, not a uniform or uniquely pruriceptive/nasal-sneeze population.

The human nasal endothelial dataset GSE207083 contained 10,818 sorted endothelial cells across the two donors analyzed. HRH1 was above zero in 1,991 cells (18.40% overall): 866/6,055 cells (14.30%; mean deposited log-normalized value 0.120) in the male donor and 1,125/4,763 cells (23.62%; mean 0.201) in the female donor. Every donor had median zero and a long zero-inflated distribution. This establishes an endothelial *RNA* pool capable of expressing HRH1, but it does not show endothelial protein or a histamine-evoked permeability response.

In the mouse nasal endothelial model GSE207084, Hrh1 was sparse in both the control matrix (48/6,829 positive, 0.70%; mean 0.0056) and the AR-model matrix (27/5,732 positive, 0.47%; mean 0.0033). These are cell-level descriptive statistics from one control and one AR matrix, so I did not treat cells as independent biological replicates. They provide no evidence of endothelial Hrh1 induction in that model.

### Nasal epithelium and AR status

The epithelial data argue against a large, disease-induced epithelial receptor pool. In GSE43523, the annotated HRH1 probe was nominally detected (`detection p < 0.05`) in only 1/5 nonallergic controls and 0/7 seasonal-AR samples. Mean raw signal was 3.16 in controls and 3.17 in AR (AR-minus-control 0.011; Welch p = 0.995; Mann–Whitney p = 0.755).

As an assay-processing control, I repeated the comparison with the submitter's normexp-background-corrected, quantile-normalized, log2 series matrix. HRH1 remained essentially at the array floor: mean 4.0447 in controls versus 4.0449 in AR (difference 0.0002; Welch p = 0.921; Mann–Whitney p = 1.0). Across all 24,526 probes, HRH1's cross-sample mean was 4.0448 compared with a global minimum of 4.0415 and global median of 4.0615. Thus the null result is not an artifact of choosing only the non-normalized table.

In GSE288682, HRH1 was present at low counts in cultured nasal basal cells. Median CPMs were 1.95 (fresh), 6.84 (cultured), and 6.35 (Der p1) in control cells, versus 2.80, 6.53, and 6.05 in AR cells. AR did not differ significantly from control within any treatment (Mann–Whitney p = 0.630, 1.00, and 1.00; Welch p = 0.747, 0.800, and 0.775). Paired Der p1-versus-culture differences were also nonsignificant in controls (p = 0.3125) and AR (p = 0.15625). The culture shift is expected from the design and is not a disease effect.

### Genetic prediction

GTEx v8 contained 144 significant HRH1 cis-eQTL rows across eight tissues. The strongest nerve-tibial row was rs4684757 (chr3:11,080,662, C allele) with normalized effect size 0.1453 and p = 2.37×10⁻¹¹; its derived instrument F statistic was 44.6.

In the GCST90476021 allergic-rhinitis summary statistics, rs4684757 was null: OR 1.0064 (95% CI 0.9940–1.0186), p = 0.297. The single-SNP Wald prediction was OR 1.045 per one-SD higher tibial-nerve HRH1 expression (95% CI 0.960–1.138), p = 0.309. I calculated `ratio = beta_outcome / beta_exposure` and `SE_ratio = |ratio| × sqrt((SE_outcome/beta_outcome)^2 + (SE_exposure/beta_exposure)^2)`, after matching the C allele. This is a **prediction with weak/null support**, not evidence against every possible HRH1 effect: there is one instrument, the exposure tissue is tibial nerve rather than nasal tissue, and no colocalization, pleiotropy sensitivity analysis, or independent instruments were available.

### What is established and what is missing

The evidence is compatible with HRH1 availability in trigeminal sensory neurons and nasal vascular endothelium. The missing causal observations are:

1. nasal-projecting identity of the HRH1-positive trigeminal neurons (the atlas contains ganglion cell bodies, not nasal nerve endings);
2. compartment-resolved HRH1 protein in human nasal neurons and endothelium;
3. a perturbation showing that histamine changes human trigeminal firing or nasal endothelial permeability through HRH1; and
4. a control-matched human perturbation showing that losing or blocking HRH1 in those compartments changes sneezing, rhinorrhoea, or itch.

The human epithelial data add a contrary observation: HRH1 is very sparse and is not induced by AR or Der p1 in the epithelial samples examined. Together, these results reach **independent convergence for a plausible disease mechanism** but not **causal proof**.

## Link 2: chlorphenamine to HRH1

**Answer:** Chlorphenamine binds human HRH1 and functionally antagonizes it in vitro, with no agonist activity detected. Public exposure information puts a secondary compiled free peak below the functional AC50, so the same data do not establish full receptor blockade in patients or in nasal tissue.

### Direct receptor engagement and function

The SPD record provides orthogonal human HRH1 assays:

| Assay | Format and target | Chlorphenamine result | Interpretation |
|---|---|---|---|
| HRH1 Binding, assay group 49102 | Human HRH1; in vitro filtration assay with radioactivity readout | AC50 = 33 nM (`=`, one summarized curve) | Direct HRH1 binding measurement |
| HRH1 antagonist, assay group 17008 | Human HRH1; cell-based assay with fluorescence-imaging plate-reader intensity readout | AC50 = 56 nM (`=`, one summarized curve) | Functional antagonism measurement |
| HRH1 agonist, assay group 15226 | Human HRH1; the same general cell/FLIPR format for agonist detection | AC50 > 30,000 nM | No agonist response detected at the tested upper bound |
| HRH2 Binding, assay group 13013 | Human HRH2 | AC50 = 412 nM | About 12.5-fold less potent than the HRH1 binding result |
| HRH3 Binding, assay group 49103 | Human HRH3 | AC50 = 11,000 nM | Much weaker in this panel |

The binding and cell-functional measurements are **direct in vitro measurements** and are orthogonal in readout. The agonist result is a useful mode control: the functional effect is antagonism, not partial or full agonism. These results do not establish selectivity across the whole proteome, and the public files contain one summarized curve per assay rather than replicate-level concentration-response points.

No deposited HRH1–chlorphenamine structure was found. An RCSB full-text query returned zero entries for both spelling variants, whereas the positive-control query “doxepin” returned 3RZE, the human HRH1/doxepin structure. Thus 3RZE is a reference H1-receptor structure but does not itself prove chlorphenamine binding. I did not convert a docking pose into binding evidence.

### Clinical exposure comparison

The open SPD supplement contains human peak concentration and plasma-protein-binding fields, but the source columns state “Pharmapendium” for both. The accompanying resource methods say Pharmapendium Cmax values were summarized as a third quartile across heterogeneous records, including different doses and study types. This is therefore a **secondary exposure compilation**, not a reconstructed raw human concentration-time profile.

The extracted values were:

- total Cmax = 44.8 nM;
- plasma protein binding = 71.5%;
- derived free Cmax = 44.8 × (1 − 0.715) = 12.768 nM.

At this compiled free peak, `free Cmax / AC50` is 0.228 for functional antagonism and 0.387 for binding. Equivalently, the functional AC50 is 4.39-fold above the compiled free peak and the binding AC50 is 2.58-fold above it. If one makes the deliberately simple single-site assumption that AC50 approximates occupancy potency, peak fractional engagement would be 18.6% for the functional AC50 and 27.9% for the binding AC50. That calculation is illustrative only: an antagonist AC50 is not a Kd, no Hill slope or Emax was supplied, and the nasal tissue free concentration, active-enantiomer contribution, histamine competition, and time above threshold are unknown.

This comparison supports **quantitative overlap and partial engagement as a prediction** at the compiled peak, but not full clinical antagonism. Even the compiled total plasma peak (44.8 nM) is below the functional AC50 (56 nM); plasma-protein-bound drug does not remedy that comparison.

The directly relevant ClinicalTrials.gov record NCT00837837 registered a single-dose pharmacokinetic study in 36 children and adolescents with 12 plasma samples from predose through 72 hours, but its API record has no results section. Thus public registry data establish that a clinical concentration-time experiment exists, while not providing the concentrations needed to calculate free exposure.

### What is established and what is missing

Direct in vitro engagement and functional antagonism are strong. What is missing for the clinical claim is a public human concentration-time profile at a defined dose linked to the free fraction, and ideally a direct pharmacodynamic measurement in humans. The strongest available design would measure:

1. total and unbound chlorphenamine over time after a defined AR dose;
2. histamine-evoked HRH1 signaling or receptor occupancy at matched unbound concentrations; and
3. nasal target engagement or symptom blockade in the same participants.

Without those observations, “chlorphenamine functional antagonism at clinical exposure” remains a **prediction** from in vitro potency and a secondary exposure summary.

## Integrated conclusion

| Link | Evidence level | Conclusion |
|---|---|---|
| HRH1 RNA in human trigeminal neurons | Association | Present, especially in SST/NP annotated subsets; not pan-neuronal and not nasal-ending-specific |
| HRH1 RNA in human nasal endothelium | Association | Present in a sparse subset of sorted endothelial cells in two donors; no protein/permeability readout |
| HRH1 in AR nasal epithelium | Association, null | Near array floor; no control–AR difference or Der p1 induction |
| HRH1 expression to AR | Prediction, weak/null | One tibial-nerve cis-eQTL gave OR 1.045, 95% CI 0.960–1.138 |
| Chlorphenamine direct HRH1 binding | Direct measurement, in vitro | Human HRH1 binding AC50 33 nM |
| Chlorphenamine functional HRH1 antagonism | Direct measurement, in vitro | Human HRH1 antagonist AC50 56 nM; no agonism above 30 µM |
| Chlorphenamine functional blockade at clinical exposure | Secondary compilation/prediction | Compiled free peak 12.768 nM is below both potencies; no direct human occupancy result |
| Disease–target–drug–symptom chain | Independent convergence only | Plausible and pharmacologically supported in vitro, but not established as a causal human symptom mechanism |

The full chain therefore stops short of causal proof. It has independent convergence from human cell-type expression and direct in vitro receptor pharmacology, but it lacks a controlled human nasal perturbation, compartment-specific protein/function data, and human exposure-linked receptor occupancy.
