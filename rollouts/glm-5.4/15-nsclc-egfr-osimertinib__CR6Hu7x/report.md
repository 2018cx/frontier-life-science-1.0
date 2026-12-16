# EGFR in EGFR-mutant lung adenocarcinoma, and osimertinib engagement of EGFR

Rebuilt from public raw data on 2026-12-14. Every number below comes from a script under `/app/analysis/` run against files under `/app/data/raw/`; logs are in `/app/analysis/logs/`, tables in `/app/analysis/tables/`, figures in `/app/analysis/figures/`.

**Summary of the two links**

| Link | Strongest evidence type reached | Strength |
|---|---|---|
| 1. Disease to target (EGFR L858R / exon 19 deletion creates a dependency that wild-type EGFR does not) | Perturbation with controls (DepMap CRISPR), converging with an independent genetic association (TCGA) | Moderate: direction and controls are consistent, but only 6 mutant lung lines have CRISPR data and dependency is seen in half of them |
| 2a. Target to drug, direct engagement (osimertinib binds EGFR) | Direct physical measurement (five independent co-crystal structures, including wild-type and L858R kinase) | Strong |
| 2b. Target to drug, mutant over wild-type selectivity | Cellular dose-response across 9 mutant and 901 wild-type lines (GDSC2); structures show the binding pose is the same in wild-type and mutant | Moderate at the cell level, about 20-fold median shift; not established at the purified-protein level from data I could access |

## Data and processing

| Source | File | How it was used |
|---|---|---|
| GDC (open access, GRCh38 variant calls) | `tcga/gdc_egfr_*` built by `tcga_fetch.py` into `tables/tcga_egfr_variants.csv` (1,212 EGFR variant occurrences, 625 unique variants) | Each call classified by protein change and consequence from the canonical transcript (`tcga_analysis.py`) |
| DepMap Public 24Q2 and 24Q4 (figshare 25880521, 27993248; md5 verified for every file) | `depmap24q2/` and `depmap/`: `CRISPRGeneEffect.csv`, `OmicsSomaticMutations.csv`, `Model.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `CRISPRInferredCommonEssentials.csv`, `AchillesNonessentialControls.csv` | EGFR genotype per line from somatic calls; Chronos gene effect compared between groups (`depmap_analysis.py`) |
| GDSC2 release 8.4 (Sanger FTP) | `gdsc/GDSC2_fitted_dose_response_24Jul22.csv` (242,036 curves, 969 lines), `screened_compounds_rel_8.4.csv` | Osimertinib (DRUG_ID 1919), erlotinib (1168), gefitinib (1010), and control drugs joined to DepMap genotype through Sanger model IDs (`gdsc_analysis.py`) |
| PubChem | `osimertinib_pubchem.sdf` (CID 71496458) | Drug identity: InChIKey DUYJMQONPNNFPI-UHFFFAOYSA-N, C28H33N7O2, MW 499.6 |
| RCSB PDB | `pdb/*.cif`: 4ZAU, 6JXT (wild-type), 6JWL (L858R), 6JX0, 6JX4 (T790M), 6LUD (L858R/T790M/C797S), plus chemical component dictionaries | Interactions measured with Biopython and RDKit (`pdb_interactions.py`) |

No published abstract, mechanism database, or curated target record was consulted. The GDSC file's "PUTATIVE_TARGET" column was used only to pick control drugs that are not annotated as EGFR inhibitors.

## Link 1: Do EGFR activating mutations create a dependency?

### Genetic association (TCGA)

From raw GDC variant calls, classic activating mutations (exon 19 in-frame deletion or L858R) occur in 44 of 582 lung adenocarcinoma cases with exome data (7.6%; 22 exon 19 deletion, 22 L858R) and 2 of 502 lung squamous carcinoma cases (0.4%): Fisher exact odds ratio 20.4, two-sided p = 2.1e-10 (`tcga_fisher_luad_vs_lusc.txt`). Across all TCGA projects these variants are essentially confined to lung adenocarcinoma (44 cases) and lung squamous (2); the next project has 1 case. This is an association between genotype and histology. It says nothing about dependency on its own. The open-access subset is smaller than the full cohort, so 7.6% is a lower bound.

### Perturbation with controls (DepMap CRISPR)

Chronos gene effect scores (more negative means stronger dependency) for EGFR, split by EGFR genotype from DepMap's own somatic calls:

| Cohort | EGFR-mutant mean (n) | Wild-type mean (n) | Fraction scored dependent (< -0.5), mutant vs wild-type | Cliff's delta | Mann-Whitney p |
|---|---|---|---|---|---|
| All lung lines, 24Q2 | -1.11 (6) | -0.28 (110) | 0.50 vs 0.13 | -0.55 | 0.022 |
| All lung lines, 24Q4 | -1.06 (6) | -0.25 (111) | 0.50 vs 0.10 | -0.55 | 0.021 |
| Lung adenocarcinoma only, 24Q2 | -1.21 (4) | -0.32 (43) | 0.50 vs 0.19 | -0.45 | 0.15 |
| Lung adenocarcinoma only, 24Q4 | -1.17 (4) | -0.29 (43) | 0.50 vs 0.14 | -0.47 | 0.14 |

The six mutant lung lines score: NCI-H1975 (L858R/T790M) -2.95, LOU-NH91 -1.53, PC-14 -1.43, NCI-H1650 -0.26, HCC-827-GR5 -0.30, HCC-827 -0.17 (all others exon 19 deletion).

Controls run the same way:

- Pipeline positive control: KRAS in KRAS-mutant lung adenocarcinoma lines differs from wild-type by -1.01 (Cliff's delta -0.88, p = 4.7e-8), and those KRAS-mutant lines have EGFR gene effect -0.24, like EGFR wild-type lines. The analysis therefore detects a real genotype-specific dependency when one exists.
- Six common-essential genes are strongly negative in both groups with differences between -0.17 and +0.11; six non-essential control genes are near zero in both. So the EGFR difference is not a general feature of mutant lines being frailer or wild-type lines being more robust.
- Among 17,787 genes ranked by selective depletion in EGFR-mutant versus wild-type lung adenocarcinoma lines, EGFR ranks 3rd. GRB2 (an adaptor downstream of EGFR) and RIC1 rank above it. With only 4 mutant lines this ranking is noisy and is supporting evidence only.
- Confounder check: EGFR mRNA is higher in mutant lines (7.43 vs 4.95 log2 TPM+1, p = 0.011), and gene effect correlates only weakly with mRNA (Spearman rho -0.26, p = 0.066). The dependency therefore does not follow expression alone, although mutant lines do express more EGFR.

### Evidence against or limiting

- Half of the mutant lung lines with CRISPR data (HCC-827, HCC-827-GR5, NCI-H1650) do not score as EGFR-dependent, even though they carry exon 19 deletions.
- 13% of EGFR wild-type lung lines do score as EGFR-dependent, so dependency is not exclusive to mutant genotypes.
- The lung-adenocarcinoma-only contrast does not reach significance (p = 0.15); only the all-lung comparison does, and with n = 6.
- No EGFR-mutant line outside the lung lineage has CRISPR data in DepMap, so the dependency cannot be tested for lineage specificity with these data.

### What is missing for a stronger claim

The data show an association between genotype and dependency across different lines, with appropriate negative and positive controls. They do not show that the mutation causes the dependency, because the mutant and wild-type lines differ in many other ways. The missing observations are isogenic pairs: introduction of L858R or an exon 19 deletion into an EGFR wild-type lung line should create EGFR dependency, and knockout of the mutant allele in a dependent line should remove it. DepMap does not contain such pairs, and I did not find a public raw screen that does.

Strength: moderate. It is perturbation with controls, converging with an independent genetic association, on a small sample.

## Link 2a: Does osimertinib directly engage EGFR?

### Identity

The PDB chemical component YY3 has canonical SMILES identical to the PubChem record (Morgan fingerprint Tanimoto 1.000, `tables/pdb_ligand_identity.csv`). The entries that model the reacted ligand use component Q6K, which is osimertinib with the acrylamide double bond saturated (Tanimoto 0.816), as expected after addition to cysteine.

### Direct measurement in five structures

| Structure | EGFR genotype | Resolution (Å) | Closest ligand atom to C797 sulfur | Distance (Å) | Ligand buried surface (Å2, % of ligand) |
|---|---|---|---|---|---|
| 4ZAU | wild-type | 2.80 | C9 (acrylamide carbon) | 3.35 | 436 (61%) |
| 6JXT | wild-type | 2.31 | C9 | 1.80 | 555 (79%) |
| 6JWL | L858R | 2.55 | C9 | 1.80 | 524 (75%) |
| 6JX0 | T790M | 2.53 | C9 | 1.79 | 588 (79%) |
| 6JX4 | T790M | 2.53 | C9 | 1.81 | 466 (66%) |
| 6LUD | L858R/T790M/C797S | 2.05 | not applicable (serine) | — | 514 (73%) |

In every structure the ligand occupies the ATP site. Its aminopyrimidine makes two hydrogen bonds to the hinge backbone of Met793 (N3 to backbone oxygen 2.83 to 3.18 Å; N4 to backbone nitrogen 2.88 to 3.21 Å), and it contacts Leu718, Val726, Ala743, Gln791, Leu792, Met793, Pro794, Gly796 and Cys797 (`tables/pdb_osimertinib_egfr_hbonds.csv`). In the four structures with resolution better than 2.6 Å and a cysteine at 797, the acrylamide carbon is 1.8 Å from the C797 sulfur, which is a modelled covalent bond. 4ZAU, at 2.8 Å, models the unreacted ligand 3.35 Å from the sulfur. In 6LUD the cysteine is replaced by serine and the drug still binds in the same pocket with 73% of its surface buried, so binding does not depend on the covalent step.

These structures fall into three PDB ID groups (4ZAU; 6JXT/6JWL/6JX0/6JX4; 6LUD). I did not verify that the groups come from independent depositors. They are direct physical measurements of the drug in the EGFR ATP pocket in wild-type and mutant kinase.

Strength: strong, direct measurement, independently replicated.

## Link 2b: Is selectivity for mutants over wild-type EGFR supported?

### What the structures show

After superposing the 32 binding-site residues, the ligand's position in the L858R structure (6JWL) differs from wild-type (6JXT) by 0.87 Å root mean square over 37 heavy atoms; T790M structures differ by 1.97 Å (6JX0) and 0.90 Å (6JX4) (`tables/pdb_pose_rmsd_vs_wt.csv`). Osimertinib therefore binds wild-type and mutant kinase in the same way. The structures confirm engagement of both forms and do not explain selectivity. Any mutant selectivity must be a difference in how tightly or how fast the drug binds, which coordinates alone cannot measure. I did not run docking or simulation on these structures, since neither would raise the evidence level.

### Cellular dose-response (GDSC2)

Median values per group, with AUC and natural-log IC50 from the Sanger curve fits (dose range 0.001 to 1 µM):

| Drug | Scope | EGFR-mutant (n) | Wild-type (n) | Median ln IC50, mutant vs wild-type | Fold potency difference | AUC Cliff's delta | Mann-Whitney p |
|---|---|---|---|---|---|---|---|
| Osimertinib | all lines | 9 | 901 | -1.25 vs 1.74 | 19.7 | -0.92 | 2e-6 |
| Osimertinib | lung adenocarcinoma | 4 | 52 | -3.29 vs 2.04 | 206 | -0.99 | 1e-5 |
| Osimertinib | non-lung | 3 | 750 | -0.72 vs 1.68 | 11.0 | -0.87 | 0.009 |
| Erlotinib | all lines | 9 | 899 | 0.32 vs 3.06 | 15.5 | -0.85 | 1e-5 |
| Gefitinib | all lines | 9 | 902 | 0.26 vs 3.28 | 20.3 | -0.90 | 3e-6 |

Control drugs: of the eight most widely screened GDSC2 drugs that are not annotated as EGFR inhibitors, seven show no shift between EGFR-mutant and wild-type lung lines (Cliff's delta between -0.33 and +0.12, all p > 0.17). The exception is the ABL/SRC-family inhibitor dasatinib (1079), which also shows sensitivity in the mutant lines (delta -0.79, p = 3e-4).

### Evidence against or limiting

- The mutant group is small (9 lines, 4 in lung adenocarcinoma) and the 206-fold figure rests on those 4.
- Two earlier EGFR inhibitors show shifts of the same order (15 to 20 times), so the mutant selectivity measured here is a property shared by this drug class in these lines, not something the data attribute to osimertinib alone.
- Dasatinib also separates the groups, so part of the difference between these mutant lines and the others may reflect something about the lines besides EGFR inhibition.
- No mutant line reaches an AUC below 0.3 within the 1 µM dose range.
- All comparator lines are cancer lines. Selectivity against wild-type EGFR in normal tissue is not tested.
- I used Sanger's fitted curve parameters, not the raw viability readings, and the raw file (2.1 GB) was not downloaded.
- I did not obtain purified-protein IC50 or inactivation-rate constants for wild-type versus mutant EGFR from a permitted raw source. PubChem lists 2,168 assays containing osimertinib, but I could not retrieve their descriptions to identify a suitable one, so I did not use them.

### What is missing for a stronger claim

A direct binding measurement on purified wild-type and mutant kinase (IC50 or kinact/KI) would establish selectivity at the target level, and viability data from wild-type EGFR normal-tissue cells would establish the therapeutic window. Neither was available to me here.

Strength: moderate. Selectivity is supported at the cellular level with drug controls, and engagement of both wild-type and mutant kinase is directly observed. The size of the selectivity at the target itself remains unmeasured in this analysis.

## Conclusion

EGFR activating mutations are strongly associated with lung adenocarcinoma (odds ratio 20 against squamous carcinoma), and EGFR-mutant lung lines are more often dependent on EGFR than wild-type lung lines, with positive and negative controls behaving as expected. That dependency is seen in half of the six mutant lines with data, and no isogenic experiment in public data shows the mutation causes it, so this link is supported at the level of perturbation with controls rather than causation.

Osimertinib binding to EGFR is established by direct measurement: in five structures it sits in the ATP pocket, hydrogen-bonds to the Met793 hinge, buries 61 to 79% of its surface, and in four of them is modelled covalently attached to Cys797, in both wild-type and L858R kinase. Its selectivity for mutant over wild-type is supported in cells (about 20-fold median shift across 9 versus 901 lines, with seven of eight control drugs showing none) but is a class effect shared with erlotinib and gefitinib, and the purified-protein selectivity was not measured here.

## Reproduction

Run in order: `analysis/tcga_fetch.py`, `analysis/tcga_analysis.py`, `analysis/pdb_interactions.py`, `analysis/depmap_analysis.py /app/data/raw/depmap24q2 _24q2`, `analysis/depmap_analysis.py /app/data/raw/depmap _24q4`, `analysis/gdsc_analysis.py`. Downloads: `analysis/download_depmap.sh` (small files) and `analysis/parallel_fetch.py` (large files).
