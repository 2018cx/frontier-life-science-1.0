# Evidence audit: PARP1 in COVID-19 and CVL218 engagement

## Bottom line

| Link | Strongest support reached | Verdict |
|---|---|---|
| Disease–target: PARP1/PARPylation/cell death in SARS-CoV-2 | **Association**, with **partial independent convergence** across severe-lung autopsy transcriptomics and an in-vitro WA1 infection experiment | Infection-associated PARP1/parthanatos-associated transcriptional programs and a strong innate interferon response are supported, but PARP1 catalytic activation, PARylation, causal cell death, inflammation, and a severity gradient are not established. |
| Target–drug: CVL218 to human PARP1 | **Prediction** from two experimental PARP1 structures and docking | CVL218 has a structurally plausible PARP1 binding pose, but direct human PARP1 binding and catalytic inhibition have not been demonstrated by the public raw data examined. |
| Full triplet | Neither link reaches direct/causal measurement | **Not established.** A weak link remains weak. |

**Clinical stage:** CVL218 is an **early-clinical-stage investigational drug**, not an approved drug. ClinicalTrials.gov record `NCT06078670` is a Phase 1/Phase 2 study; its registry status is `UNKNOWN`, with last known status `NOT_YET_RECRUITING` and status verified in 2023-10. That stale registry record is used only to establish development stage, not mechanism, current recruitment, approval, or COVID-19 efficacy.

## Data used and processing

### Raw expression data

All expression analyses started from the sparse raw count matrix in each CELLxGENE H5AD (`raw/X`), not from a normalized or imputed layer. File SHA-256 hashes, dataset IDs, and immutable version IDs are recorded in `analysis/intermediate/*/extraction_summary.json`.

| Data | CELLxGENE dataset/version | Cells/genes | Design used |
|---|---|---:|---|
| Lethal COVID lung | `d8da613f-e681-4c69-b463-e94f5e66847f` / `1792df55-7cfe-4564-afcf-4bb3ffb73bc0` | 116,313 / 33,523 | 20 COVID-19 and 7 normal donors; donor × cell-type pseudobulk |
| PBMC WHO severity | `fa8605cf-f27e-44af-ac2a-476bee4410d3` / `b6682cd9-7adf-4374-8a23-ea5a9c8eb852` | 59,506 / 23,562 | 14 COVID-19 donors across WHO categories plus 1 normal donor; timepoints pooled within donor × cell type |
| Infection 1 lung | `2ac76f1b-43ef-4271-8686-2f165570989f` / `0f476931-bff3-49fc-868f-8885e0a163a6` | 48,226 / 57,509 | One donor; 6,024 WA1 cells and the 3,752-cell 72-hour Mock subset; 38,450 other uninfected/time-zero cells were not used as the Mock contrast |

Raw counts were summed within donor × cell type, converted to CPM, and transformed with `log1p(CPM)`. This makes the donor, not the cell, the inferential unit. PBMC severity analysis likewise used one pseudobulk value per donor × cell type, avoiding treatment of cells or repeated timepoints as independent donors.

The expression modules were:

- **PARP1 machinery:** `PARP1, PARP2, PARG, ADPRH, NAMPT, SIRT1, SIRT6`.
- **Parthanatos-associated:** `PARP1, AIFM1, MIF, FEN1, APEX1`; a sensitivity score excluded `PARP1` and used `AIFM1, MIF, FEN1, APEX1`.
- **Regulated cell death:** `RIPK1, RIPK3, MLKL, CASP3, CASP7, CASP8, BAX, BAK1, GSDMD, GSDME, HMGB1`.
- **Antiviral interferon:** 17 measured ISG/interferon genes; the PBMC panel lacked `IFNA1` and `IFNB1`, so 15 measured genes were used there.
- **Inflammation:** 13 cytokine/NF-κB-related genes.
- **IFN-γ response:** `IFNG, IRF1, STAT1, CIITA, GBP1, GBP2, GBP5`.
- Controls: housekeeping genes and cell-cycle genes.

A module score was the arithmetic mean of its member-gene `log1p(CPM)` values. These are transcriptional scores, **not measurements of PARP1 enzymatic activity, PARylation, or parthanatos execution**.

For lethal COVID versus normal lung, I used donor-label permutations (10,000), Benjamini–Hochberg FDR across 190 module tests, and 5,000 donor-bootstrap samples for 95% confidence intervals. I also used an expression-matched null: for each module gene, candidate genes with similar mean expression were sampled (1,000 null modules), with FDR across 114 primary-module tests. Housekeeping and cell-cycle modules were included as global cell-state controls. PBMC severity used donor-level Spearman correlations with 10,000 permutations and FDR across 100 module tests. The lethal-cohort onset-to-death analysis was also tested; none of the 114 primary-module tests survived FDR (minimum q = 0.4496).

The WA1-versus-Mock dataset contains only one donor, so its 13 cell-type contrasts and viral-load correlations are reported descriptively, without inferential claims.

### Structure, ligand identity, and docking

- PubChem free base: CID `71488522`, SMILES `CNCC1=CC=C(C=C1)C2=CC3=CC(=CC(=C3O2)C(=O)N)F`, formula C17H15FN2O2, molecular weight 298.317. Hydrochloride CID: `117734810`.
- RCSB searches found no entry named `CVL218`; `CVL-218` and `CVL 218` returned only PDB `8TNB`. Its ligand `IQM` has the same canonical SMILES and InChIKey (`ROBJKLPZIPNAMV-UHFFFAOYSA-N`) as PubChem CVL218. However, `8TNB` is a de novo designed protein, **not human PARP1**.
- Human PARP1 catalytic-domain structures used: `4R6E` (2.2 Å; observed residues 661–1011; 98.87% aligned sequence identity to UniProt `P09874`) and `1UK1` (3.0 Å; residues 662–1011; 100% aligned identity).
- CVL218 was docked with Smina in free-base and protonated forms, 20 poses, centered on the co-crystallized ligand site. Co-crystallized controls were niraparib/`3JD` in `4R6E` and `FRQ` in `1UK1`. Redocking, contact analysis, and receptor/ligand alignment were used as controls.

No backing publication, abstract, PubMed/Europe PMC record, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity query, BindingDB, Wikipedia, or precomputed conclusion set was used as evidence.

## Link 1: Disease–target

### Evidence for

**Innate immune activation is the most reproducible association.** In lethal COVID lung, the antiviral interferon module was higher in AT2 cells by +1.137 `log1p(CPM)` (95% CI 0.813–1.455; q = 0.0109) and AT1 cells by +0.916 (95% CI 0.539–1.305; q = 0.0487). These effects also survived the expression-matched null (q = 0.0380 for both). Airway epithelial cells also survived that stricter null (q = 0.0380). The IFN-γ response module was higher in AT2 cells by +0.854 (95% CI 0.577–1.139; q = 0.0339), although its matched-null q was 0.0949.

**A parthanatos-associated transcriptional signal is present in severe lung, but it is not specific to PARP1.** The five-gene parthanatos-associated module was higher in AT2 cells by +0.939 (95% CI 0.575–1.279; q = 0.0263) and fibroblasts by +0.981 (95% CI 0.438–1.461; q = 0.0166). Excluding `PARP1` gave +0.989 in AT2 cells (q = 0.0313) and +1.051 in fibroblasts (q = 0.0209). This shows that the signal is not solely driven by PARP1 transcript abundance. It does not show that PARP1 catalyzed PARylation or caused cell death.

**A generic regulated-cell-death transcriptional program is elevated.** The module was higher in AT1 cells by +0.542 (95% CI 0.333–0.750; q = 0.0109) and AT2 cells by +0.593 (95% CI 0.355–0.819; q = 0.0209). `BAX` was higher in AT2 cells by +1.567 (q = 0.0161). This module includes several death pathways and is not specific for parthanatos.

**The in-vitro infection experiment provides partial independent convergence.** In the one-donor WA1 experiment, the antiviral interferon module was higher in 13/13 tested cell types (median +1.342). The parthanatos-associated module was higher in 10/13 cell types (median +0.109), PARP1 machinery in 9/13 (median +0.034), and regulated cell death in 9/13 (median +0.086). IFN-γ response was higher in 11/13 (median +0.229). These are directionally consistent with the autopsy cohort, but the infection experiment is descriptive and has no independent donor replication.

**Donor-level coexpression is associative.** Among lethal COVID donors, PARP1 expression correlated positively with the non-PARP1 parthanatos-associated score in AT1 cells (Spearman ρ = 0.641), AT2 cells (ρ = 0.424), and fibroblasts (ρ = 0.556). Coexpression does not establish pathway directionality or causality.

### Evidence against and limitations

- **PARP1 mRNA itself is not FDR-significant in the lethal-lung comparison.** For example, AT2 PARP1 was +0.742 (q = 0.154) and fibroblast PARP1 was +0.703 (q = 0.134). No PARP1-machinery module comparison survived FDR in any cell type.
- **The parthanatos-associated signal does not survive the expression-matched null.** Matched-null q values were 0.239 for AT2 and 0.0683 for fibroblasts; the non-PARP1 sensitivity module had q = 0.209 and 0.133, respectively. By contrast, the antiviral interferon signal survived this stricter control. The parthanatos result is therefore sensitive to the null model and may reflect broad transcriptional/cell-state changes.
- **Global controls rise strongly.** The housekeeping module was +2.983 in AT2 cells (q = 0.0109) and +2.232 in fibroblasts (q = 0.0109), larger than the parthanatos-associated effects. This is evidence for a broad disease-associated transcriptional shift, not a PARP1-specific signature.
- **Inflammation is weak or inconsistent.** No inflammation-module comparison survived FDR in lethal lung. In the WA1 experiment it was higher in only 5/13 cell types, with median effect −0.120.
- **Severity is not supported.** None of 100 PBMC module tests survived FDR. The smallest q among primary modules was B-cell parthanatos-associated expression (ρ = −0.619; q = 0.945), which is not evidence for a positive severity gradient. In the lethal cohort, none of 114 primary onset-to-death tests survived FDR (minimum q = 0.4496).
- **Viral load does not track the PARP1/parthanatos scores strongly.** In WA1 cells, median cell-type Spearman ρ was 0.058 for parthanatos-associated expression and 0.080 for PARP1 machinery. These are descriptive, single-donor correlations.
- **No direct pathway measurement exists in these data.** Transcript abundance cannot demonstrate PARP1 catalytic activation, PAR polymer formation, AIF/MIF release, mitochondrial dysfunction, or parthanatos. Autopsy tissue is also vulnerable to critical-illness, treatment, cell-composition, and postmortem confounding.

### Strength and missing observations

**Strength: association, with partial independent convergence for infection-associated transcription; not perturbation, causal, or direct measurement.** The data support an association between severe SARS-CoV-2 lung disease, innate interferon activation, and parthanatos-associated transcriptional programs. They do not establish that PARP1/PARPylation is activated during infection or that it drives inflammation, severity, or cell death.

Missing observations needed to raise this link:

1. Direct PARP1 activity and PARylation measurements in infected relevant human cells and tissue versus mock, with time course and viral-load measurement.
2. PARP1 genetic perturbation (CRISPR knockout/knockdown and catalytic-dead rescue) and orthogonal pharmacologic perturbation, with vehicle and non-targeting controls, PARylation readouts, cell-death assays, interferon/inflammation readouts, and viral replication.
3. Independent infection donors and nonlethal severity cohorts, with adjustment for age, sex, cell composition, treatment, and postmortem interval.

## Link 2: Target–drug

### Evidence for

**Chemical identity is secure.** PubChem CVL218 free base and the `8TNB` ligand `IQM` have identical canonical SMILES and InChIKey. This establishes that the docked structure is the intended molecule, but `8TNB` itself is not a PARP1 structure and cannot establish PARP1 binding.

**Docking gives a reproducible-looking pose in two human PARP1 catalytic-domain structures.**

| Receptor | Ligand | Best Smina score (kcal/mol) | Control redocking RMSD |
|---|---|---:|---:|
| `4R6E` | CVL218 free base | −9.460 | niraparib/`3JD`: 0.759 Å |
| `4R6E` | CVL218 protonated | −9.552 | — |
| `4R6E` | niraparib/`3JD` control | −10.559 | 0.759 Å |
| `1UK1` | CVL218 free base | −9.105 | `FRQ`: 3.531 Å |
| `1UK1` | CVL218 protonated | −9.155 | — |
| `1UK1` | `FRQ` control | −10.448 | 3.531 Å |

The CVL218 poses make polar contacts with residues including Gly863, Ser904, Tyr896/Tyr907, and Trp861. Example top-pose distances are Tyr896 O–ligand N 2.85 Å, Gly863 N–ligand O 2.91 Å, and Ser904 OG–ligand N 3.00 Å in `4R6E`; the protonated `1UK1` pose has Tyr896 O–ligand N 2.80 Å, Gly863 O–ligand O 2.82 Å, and Trp861 O–ligand N 2.86 Å. These are geometric contact candidates, not experimentally verified hydrogen bonds.

After receptor alignment, the top CVL218 free-base poses from `4R6E` and `1UK1` have a heavy-atom RMSD of 0.986 Å; the receptor Cα alignment RMSD is 1.320 Å over 349 pairs. Free-base and protonated forms give similar scores. This supports a plausible binding-mode hypothesis and some structural consistency.

### Evidence against and limitations

- **Docking is not binding.** Smina scores are scoring-function estimates, not measured Kd, Ki, IC50, or inhibition constants. The CVL218 scores are about 1.0–1.4 kcal/mol less favorable than the co-crystallized controls, but that difference cannot be converted into an affinity ratio.
- **No CVL218–human PARP1 co-crystal or cryo-EM structure was found.** The only structure hit containing the identical ligand is `8TNB`, a different, de novo designed protein.
- **No purified-protein binding assay was found in the public raw data examined.** SPR, ITC, MST, DSF, or an equivalent direct binding measurement is missing.
- **No catalytic inhibition measurement was found.** A dose–response enzyme assay, IC50/Ki, kinetic characterization, or orthogonal PARylation assay is missing.
- **One redocking control is weak.** The `4R6E` niraparib control redocked at 0.759 Å, but the `1UK1` `FRQ` control redocked at 3.531 Å. Thus pose-recovery validation is strong for one receptor and weak for the other.
- **No cellular target-engagement or selectivity evidence was found.** There is no CVL218 cellular PARylation measurement, PARP1-knockout/resistant-mutant rescue, or selectivity panel against other PARP family members.

### Strength and missing observations

**Strength: prediction only.** The structural analysis supports the hypothesis that CVL218 can occupy the human PARP1 catalytic site in a plausible orientation. It does **not** establish direct binding or interpretable catalytic inhibition.

Missing observations needed to raise this link:

1. Direct binding of purified CVL218 to purified human PARP1 catalytic domain by SPR, ITC, MST, DSF, or equivalent, with inactive-protein and detergent controls.
2. A dose–response PARP1 enzyme-inhibition assay with NAD+ and PAR acceptor, reporting IC50 and, where possible, Ki and kinetic mechanism, using validated PARP inhibitors as positive controls.
3. Cellular target engagement: reduced PARylation at noncytotoxic CVL218 concentrations, with PARP1 knockout/resistant-mutant rescue and selectivity controls.
4. A CVL218–human PARP1 co-crystal or cryo-EM structure.

## Overall conclusion

The public raw data support **association** between severe SARS-CoV-2 lung disease, innate interferon activation, and parthanatos-associated transcriptional programs, with **partial independent convergence** in a one-donor in-vitro infection experiment. They do not establish PARP1 catalytic activation, PARylation, causal cell death, inflammation, or a severity gradient. The CVL218–human PARP1 link reaches **structural prediction only**; direct binding and catalytic inhibition remain unmeasured. Therefore the full PARP1–COVID-19–CVL218 chain is **not established**.

## Reproducibility

Key scripts and outputs:

- `analysis/extract_raw_counts.py` — raw-count extraction and donor/cell-type pseudobulk.
- `analysis/analyze_expression.py` — permutation tests, bootstrap intervals, FDR, expression-matched null, severity tests, and convergence summary.
- `analysis/parthanatos_sensitivity.py` — non-PARP1 parthanatos sensitivity analysis.
- `analysis/cell_level_links.py` — PARP1 coexpression analyses.
- `analysis/docking/prepare_structures.py` and `analysis/docking/analyze_docking.py` — structure preparation, sequence checks, docking controls, contacts, and alignments.
- `analysis/verify_report_numbers.py` — regenerates the compact claim-verification table.
- `analysis/results/report_verification.txt` — executed numerical verification output for this report.
- `analysis/results/figures/` — module-effect and severity figures.
