# Rebuilding the chain: EGFR activating mutations → EGFR dependency in lung adenocarcinoma → osimertinib engagement

Everything below was produced by the scripts in `/app/analysis/` from the raw public files listed in
§1. No number in this report comes from a paper, a curated target–drug database, or a review; each one
is printed by a command in the trajectory and can be regenerated with the scripts named in §5.

## 0. Verdict

| Link | Claim tested | What the data support | Strongest level reached | Main weakness |
|---|---|---|---|---|
| 1. Disease → target | EGFR exon 19 deletions / L858R create an EGFR dependency in lung adenocarcinoma that wild-type EGFR does not | Supported. EGFR-mutant LUAD models are more EGFR-dependent than EGFR-WT models in four independent datasets (CRISPR, RNAi, GDSC2 drug response, PRISM drug response), and the effect survives copy-number, expression and patient-level controls | Perturbation with controls (CRISPR/RNAi) + independent convergence (two drug screens) | Very few mutant models have perturbation data (n = 4 LUAD models with CRISPR, 6 with RNAi). Wild-type EGFR is *also* a dependency in a minority of WT models (amplified/over-expressing), so the claim is "mutation creates a dependency in the large majority of mutant models", not "WT EGFR is never a dependency" |
| 2a. Target → drug | Osimertinib directly engages EGFR | Supported at the level of direct structural measurement: 10 independent X-ray structures of the EGFR kinase domain bound to osimertinib (CCD ligand `YY3`), all with hinge H-bonds to Met793 and 8/10 with a covalent C–S bond to Cys797 (1.49–2.10 Å), plus a C797S negative control | Direct measurement (crystallography) + chemical identity (InChIKey match to PubChem) + independent convergence (drug sensitivity tracks EGFR dependency genome-wide) | No direct cellular phospho-EGFR measurement was analysable from allowed raw sources; engagement in cells is inferred from the dependency–drug concordance, not measured |
| 2b. Selectivity | Osimertinib is selective for disease-relevant mutant EGFR over wild-type EGFR | **Only partly supported.** In cells the separation is very large (median IC50 0.037 µM vs 7.7 µM in LUAD; ROC AUC 0.995) and osimertinib is the most mutant-selective of 270 GDSC2 drugs. But the crystal structures show osimertinib binds **wild-type** EGFR in the same pose, with the same hinge H-bonds and the same covalent bond, and in cells osimertinib sensitivity tracks EGFR dependency **within EGFR-WT lines too** | Association/genotype-stratified perturbation for the mutant-vs-WT contrast; direct measurement for "it binds WT as well" | The public data do not separate binding selectivity from downstream selectivity. No exon 19 deletion + osimertinib co-crystal exists. No allowed source gives a WT-vs-mutant biochemical affinity |

### 0.1 Evidence inventory, with the strength each line actually reaches

| # | Evidence | Strength label | Supports |
|---|---|---|---|
| 1 | CRISPR EGFR dependency, mutant vs WT LUAD (DepMap 24Q2) | perturbation with controls (n = 4 mutants, underpowered) | link 1 |
| 2 | RNAi EGFR dependency, mutant vs WT LUAD (DEMETER2) | perturbation with controls (independent platform) | link 1 |
| 3 | Genome-wide RNAi scan: EGFR 5th of 12,709 genes, 1st by effect size | perturbation with controls + specificity control | link 1 |
| 4 | Genome-wide CRISPR scan: EGFR 1,545th of 17,787, no FDR hit | negative/underpowered control | link 1 |
| 5 | Osimertinib dose–response by genotype (GDSC2, 957 lines) | perturbation with controls (genotype-stratified) | link 1 + link 2 |
| 6 | Osimertinib single-dose viability by genotype (PRISM, 564 lines) | perturbation with controls, independent lab | link 1 + link 2 |
| 7 | Drug/compound scans: osimertinib 1st of 270 (GDSC2) and 7th of 6,789 (PRISM) | specificity control | link 2 |
| 8 | Genome-wide dependency ↔ osimertinib sensitivity concordance (593 lines): EGFR 2nd of 17,931 | independent convergence (genetic dependency predicts drug phenotype) | link 2 |
| 9 | PubChem CID 71496458 ↔ PDB ligand `YY3` InChIKey identity | direct measurement (chemical identity) | link 2 |
| 10 | 10 co-crystal structures; hinge H-bonds to Met793 in all 10 | direct measurement (structural) | link 2 |
| 11 | Covalent C–S bond to Cys797 in 8/10 structures + C797S negative control | direct measurement (structural) | link 2 |
| 12 | Same pose/contacts/covalent bond in wild-type structures (4ZAU, 6JXT) | direct measurement, **against** mutant-over-WT selectivity | link 2 |
| 13 | Methoxyindole approaches the gatekeeper 4.5–5.1 Å in T790M vs 6.0–6.4 Å in Thr790 | direct measurement (structural), for T790M not for ex19del/L858R | link 2 |
| 14 | EGFR dependency predicts osimertinib response *within EGFR-WT lines* (n = 551) | association, **against** mutant-specific selectivity | link 2 |
| — | Docking / MD / ML | not performed — not needed, and it would only be prediction | — |

## 1. Data used, and how it was processed

| Dataset | Version / access | What I took | Size used |
|---|---|---|---|
| DepMap Public 24Q2 | figshare DOI 10.25452/figshare.plus.25880521 | `Model.csv` (1,959 models), `CRISPRGeneEffect.csv` (1,150 models × 18,443 genes, Chronos), `OmicsSomaticMutations.csv` (Mutect2 calls), `OmicsAbsoluteCNGene.csv` (PureCN absolute copy number, 1,497 models), `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (log2(TPM+1), 1,517 models), `CRISPRScreenMap.csv` | 1.4 GB |
| DepMap RNAi (DEMETER2) | figshare DOI 10.6084/m9.figshare.21801061 (processed 19Q3) | long-format `RNAi_processed.tsv`: 712 cell lines × 17,258 genes | 345 MB |
| GDSC release 8.5 (Sanger) | `cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/` | `GDSC2_fitted_dose_response_27Oct23.csv` (242,036 rows, 286 drugs, 969 lines); osimertinib = DRUG_ID 1919, 0.001–1.0 µM, 957 lines; 241,578/242,036 rows (99.8 %) map to a DepMap model through `SangerModelID` | 40 MB |
| PRISM Repurposing Public 24Q2 (Broad) | figshare DOI 10.6084/m9.figshare.25917643 | `Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv` (3,988 compounds × 919 cell lines); osimertinib = `BRD:BRD-K42805893-001-04-9`, single dose 2.5 µM, 564 lines with a value | 73 MB |
| RCSB PDB | `files.rcsb.org`, `search.rcsb.org`, `data.rcsb.org` | all 10 entries containing chemical component `YY3`; plus 1XKK as a conformational reference | 11 MB |
| PubChem | PUG REST | CID 71496458 (osimertinib) properties, 2D/3D SDF, synonyms | <1 MB |

**Genotype construction (my own code, `01_genotype.py`).** I parsed the amino-acid change of every
EGFR call with `VepImpact ∈ {HIGH, MODERATE}` using a regular expression on `ProteinChange`, and
classified without using any driver annotation (the DepMap `HessDriv`, `CivicID` and
`Oncotree`-derived molecular-subtype columns were never used):

- `ex19del` — in-frame deletions/delins whose residues both fall in 746–753 (e.g. `p.E746_A750del`, `p.L747_E749del`, `p.L747_P753delinsS`);
- `L858R` — `p.L858R`; `T790M` — `p.T790M`; `other_activating` — `p.G719X`, `p.S768I`, `p.L861Q`, exon-20 insertions;
- `other` — every other protein-altering variant (these were excluded from the primary contrast);
- `WT` — no protein-altering EGFR variant.

Result: 98 of 1,959 models carry ≥1 protein-altering EGFR variant (7 ex19del, 2 L858R, 1 T790M-only,
3 other_activating, 86 other). In the 254 lung models: 7 ex19del and 2 L858R (both LUAD), 8 "other"
in LUAD, 78 of 81 small-cell models WT.

**Statistics (used identically for every contrast).** Mann–Whitney U (two-sided), Cliff's delta as the
effect size (negative = the mutant group is more dependent / more sensitive), a 20,000-permutation test
of the difference in medians, ROC AUC for class separation, Fisher's exact test for threshold
proportions, and OLS with HC3 robust standard errors for covariate adjustment. Every scan is
genome-wide with Benjamini–Hochberg FDR.

## 2. Link 1 — Do EGFR activating mutations create a dependency that wild-type EGFR does not?

### 2.1 Genetic dependency: CRISPR (DepMap 24Q2, Chronos)

Primary contrast, lung adenocarcinoma (`OncotreeSubtype == "Lung Adenocarcinoma"`), classic activating
mutant (ex19del + L858R) vs WT (`02_dependency.py`, block A):

| group | n | median Chronos | mean | IQR |
|---|---|---|---|---|
| mutant | 4 | −0.866 | −1.212 | [−1.811, −0.267] |
| WT | 43 | −0.228 | −0.319 | [−0.407, −0.132] |

Mann–Whitney p = 0.147; Cliff's delta = −0.453; median difference −0.637 with permutation
p = 0.012; ROC AUC = 0.727. Chronos < −1.0: 2/4 mutants vs 1/43 WT (Fisher p = 0.016). Because the
Mann–Whitney test on n = 4 is not significant, I do not call this contrast significant on the
non-parametric test; the permutation test and the threshold test point the same way but are also
driven by 4 models.

**Why n is so small — a verifiable gap in the public data.** The canonical EGFR-mutant models
PC-9 (ACH-000779), NCI-H3255 (ACH-000109) and HCC4006 (ACH-000066) have **no CRISPR screen in DepMap**.
I checked the `CRISPRScreenMap.csv` of three releases (23Q2, 23Q4, 24Q2): zero screens for all three
models in every release, while e.g. HCC-827 has 1 and NCI-H1975 has 2. So the CRISPR arm cannot be
rescued by an older release.

**Per-model picture** (block B): NCI-H1975 (L858R+T790M) −2.95, PC-14 (ex19del) −1.43,
HCC-827-GR5 (ex19del, erlotinib-resistant derivative) −0.30, HCC-827 (ex19del, 75 copies) −0.17.
Two of the four mutant models are therefore *not* EGFR-dependent in the CRISPR data, which is direct
evidence against a universal "mutant ⇒ dependent" rule.

**Genome-wide control** (block C): for all 17,787 genes I computed the same mutant-vs-WT Cliff's delta
in LUAD. EGFR ranks 1,545/17,787 (8.7th percentile) and **no gene reaches q < 0.05** (minimum
q = 0.948). The CRISPR arm is simply underpowered; it is not a positive result in its own right.

**Confounder control** (block D, n = 35 with copy number and expression):
`EGFR_chronos ~ mutant` β = −0.860 (p = 0.25); adding absolute copy number β = −1.497 (p = 0.065);
adding copy number and expression β = −1.465 (p = 0.080). The point estimate is large and stable,
but with four mutant models it never reaches significance.

**Evidence that wild-type EGFR can also be a dependency** (block E): among the 43 WT LUAD models,
the strongest EGFR dependencies are NCI-H1666 (−1.60, BRAF-mutant), EKVX (−0.83), NCI-H1648 (−0.73),
NCI-H322 (−0.68), NCI-H2126 (−0.56), HCC515 (−0.54). In this sample WT dependency is *not* explained
by copy number (Spearman(Chronos, absolute CN) = +0.18, p = 0.34) or expression (−0.08, p = 0.67).

**Patient-level and other-lineage checks** (blocks F, G): one model per patient gives mutant n = 3
median −1.432 vs WT n = 42 median −0.224 (delta −0.667, p = 0.057). Across all lung subtypes the
contrast is mutant n = 6 median −0.866 vs WT n = 110 median −0.204 (delta −0.548, p = 0.0216).

### 2.2 Genetic dependency: RNAi (DEMETER2) — independent platform, independent lab

Same contrast on the DEMETER2 EGFR score (`02_dependency.py` block H, `04_rnai_scan.py`):

| scope | mutant | WT | Cliff's delta | MWU p |
|---|---|---|---|---|
| LUAD | n = 6, median −0.822 | n = 45, median +0.002 | −0.889 | 5.5 × 10⁻⁵ |
| all lung | n = 8, median −0.822 | n = 108, median −0.004 | −0.704 | 4.0 × 10⁻⁴ |
| LUAD, one model per patient | n = 5, median −0.830 | n = 45, median +0.002 | −0.893 | 1.9 × 10⁻⁴ |

The RNAi set contains models missing from the CRISPR set (HCC4006 −1.16, NCI-H3255 −0.83), which is
why the effect is much clearer. Across the 44 LUAD models present in both platforms the two dependency
scores agree moderately (Spearman = +0.407, p = 0.006), and the two platforms disagree sharply for
HCC-827 (RNAi −1.05 vs CRISPR −0.17).

**Genome-wide RNAi scan** (`04_rnai_scan.py`): 12,709 genes tested. EGFR ranks **5th of 12,709** by
Cliff's delta (0.039th percentile; delta −0.889, p = 5.5 × 10⁻⁵) and **1st by median difference**
(−0.824 DEMETER2 units, 1.5× larger than the next gene, GSPT1 at −0.547). The four genes above it
(CPNE2, EXOSC4, TDRD9, ZNF641) have median differences of only −0.14 to −0.20, so EGFR is the only
gene with a large *and* consistent effect. No gene passes FDR (minimum q = 0.117), so this is
"top-5 of 12,709 with the largest effect size", not a formal genome-wide hit. Pathway convergence is
visible below EGFR: ERBB3 (−0.548, p = 0.029), ERBB2 (−0.519, p = 0.040), PTPN11 (−0.511, p = 0.043),
PIK3CA (−0.489, p = 0.054), AKT1 and GAB1 (−0.430), GRB2 (−0.356), SHC1 (−0.326), while SOS1
(−0.178), PLCG1 (+0.022), BRAF (+0.052) and KRAS (+0.319) are not.

### 2.3 Pharmacological dependency: two independent drug screens

Osimertinib response stratified by the same genotype (`03_drug_response.py`):

| screen | scope | mutant | WT | Cliff's delta | p |
|---|---|---|---|---|---|
| GDSC2 (0.001–1 µM, AUC) | LUAD | n = 4, median AUC 0.520 | n = 52, median AUC 0.958 | −0.990 | 1.1 × 10⁻⁵ |
| GDSC2 (IC50) | LUAD | median 0.037 µM (range 0.028–0.080) | median 7.68 µM (IQR 3.0–17.3) | −0.990 | 1.1 × 10⁻⁵ |
| GDSC2 | all lung | n = 6, median IC50 0.059 µM | n = 151, median 7.27 µM | −0.940 | 5.7 × 10⁻⁷ |
| GDSC2 | pan-cancer | n = 6 | n = 895 | −0.948 | 6.2 × 10⁻⁵ |
| PRISM (2.5 µM, LFC) | LUAD | n = 4, median −1.85 | n = 41, median +0.17 | −0.951 | 1.6 × 10⁻⁴ |

ROC AUC for classifying genotype from drug response: 0.995 (GDSC2 LUAD) and 0.976 (PRISM LUAD).
Dropping one WT model whose own name flags an identity ambiguity (PC-3_[JPC-3], ACH-002184) makes the
GDSC2 LUAD separation perfect (delta −1.000, p = 5.9 × 10⁻⁶).

**Drug specificity control.** The same mutant-vs-WT contrast run on every GDSC2 drug in LUAD
(270 testable): osimertinib is **rank 1 of 270** (delta −0.990, q = 0.0029), followed by afatinib
(−0.904, q = 0.069), sapitinib (−0.859), erlotinib and gefitinib (−0.837, p = 0.0023), lapatinib
(−0.615, p = 0.040). Unrelated drugs show nothing: bortezomib −0.538 (p = 0.077), paclitaxel −0.250
(p = 0.43), cisplatin +0.111, camptothecin +0.183, trametinib +0.183. In PRISM (6,789 testable
compounds) osimertinib ranks 7th (delta −0.951, q = 0.156); the six compounds above it are, by name,
tyrphostin AG-1478, dacomitinib, ibrutinib, WZ-4002, WZ8040 and olmutinib — i.e. the ranking recovers
the EGFR-inhibitor class without my ever using the deposited target annotations.

### 2.4 What link 1 does and does not establish

- **Established (perturbation with controls, replicated in four datasets):** EGFR-mutant LUAD models are
  far more EGFR-dependent than EGFR-WT models, and the effect is specific to EGFR (genome-wide scans,
  drug-class scans).
- **Not established:** the absolute version of the claim. Wild-type EGFR is a genuine dependency in a
  minority of WT models (e.g. NCI-H1666, EKVX, NCI-H1648 in CRISPR; HCC827GR, COR-L105, NCI-H1435 in
  RNAi), and two of four CRISPR-screened mutant models are not dependent. The correct statement is
  "the mutation creates a dependency in most mutant models and greatly enriches for it", not
  "wild-type EGFR is never a dependency".
- **Statistical caveat:** the number of mutant models is 4–8 in every dataset. The consistency of the
  direction across four independent datasets is the real evidence, not any single p-value.

## 3. Link 2 — Does osimertinib directly engage EGFR, and is it mutant-selective?

### 3.1 Chemical identity (independent of any database)

PubChem CID 71496458 is titled "Osimertinib" (synonyms AZD9291 / AZD-9291 / mereletinib),
C28H33N7O2, MW 499.6, InChIKey `DUYJMQONPNNFPI-UHFFFAOYSA-N`. The RCSB chemical component `YY3`
(ideal SDF) gives, computed by me with RDKit, the **same canonical SMILES and the same InChIKey**,
C28H33N7O2, MW 499.62. The ligand in all 10 structures is therefore osimertinib itself
(`out/ligand_identity.json`).

### 3.2 Direct engagement: 10 independent co-crystal structures

A search of the whole PDB for chemical component `YY3` returns exactly 10 experimental entries, all
EGFR kinase domains. Analysis with my own PDB parser (`struct_analysis.py`, `struct_analysis2.py`,
`moiety_burial.py`, `06_kinase_state.py`; summary in `out/struct_summary_table.csv`):

| PDB | res 790 | res 858 | res 797 | res. (Å) | C–S to Cys797 (Å) | H-bonds to hinge Met793 (Å) | indole–gatekeeper (Å) | ligand pose RMSD vs 6JXT (Å) |
|---|---|---|---|---|---|---|---|---|
| 4ZAU | Thr | Leu | Cys | 2.80 | 3.35 (no LINK record) | 3.04, 3.11 | 6.41 | 1.59 |
| 6JXT | Thr | Leu | Cys | 2.31 | **1.80** (LINK) | 3.18–3.37 | 5.97 | 0.00 (reference) |
| 6JWL | Thr | **Arg** | Cys | 2.55 | **1.80** (LINK) | 2.89, 3.09 | 6.25 | 1.51 |
| 7K1H | Thr | **Arg** | Cys | 2.60 | **1.49** (LINK) | 2.95, 3.01 | 6.13 | 1.08 |
| 6JX0 | **Met** | Leu | Cys | 2.53 | **1.79** (LINK) | 2.83–2.98 | 4.54 | 2.11 |
| 6JX4 | **Met** | Leu | Cys | 2.53 | **1.81** (LINK) | 3.01–3.20 | 4.85 | 1.55 |
| 7JXM | **Met** | Leu | Cys | 2.19 | **2.10** | 3.04–3.18 | 5.09 | 0.90 |
| 7JXP | **Met** | Leu | Cys | 2.16 | **1.77** (LINK) | 2.96–3.43 | 4.68 | 0.98 |
| 7JXW | **Met** | Leu | Cys | 2.50 | **1.76** (LINK) | 3.38–3.47 | 4.83 | 2.39 |
| 6LUD | **Met** | **Arg** | **Ser** | 2.05 | n/a (C797S) | 2.93, 3.00 | 4.69 | 1.64 |

Reading of this table:

- **Engagement is direct and specific.** In all 10 structures the pyrimidine N/NH makes the canonical
  bidentate hinge interaction with Met793 N and O (2.83–3.47 Å), and the anilino NH/carbonyl reach
  Cys797 and Asp800.
- **The engagement is covalent.** Eight of ten structures carry a `LINK` record between Cys797 SG and
  the acrylamide β-carbon (ligand atom C9) with a C–S distance of 1.49–2.10 Å, i.e. a C–S single bond
  (not a contact). The two exceptions are informative: 4ZAU (wild-type, soaked, 2.8 Å) shows a
  non-bonded 3.35 Å distance, and 6LUD carries the **C797S** mutation, where the covalent bond cannot
  form and the ligand sits 3.13 Å from Ser797 — a built-in negative control for the covalent claim.
  (Depositors modelled the parent acrylamide in every entry, so the covalent state is read from the
  LINK records and my own distances, not from the ligand chemistry.)
- **The pose is the same in WT and mutant.** Superposing the kinase core (Cα 712–860) gives ligand
  RMSDs of 0.90–2.39 Å against the wild-type reference 6JXT, and the buried fraction of the ligand is
  0.61–0.82 in every structure. The methoxyindole approaches the gatekeeper much closer in the
  **T790M** structures (4.54–5.09 Å) than in any Thr790 structure (5.97–6.41 Å) — a clean, non-overlapping
  difference that is the structural signature of the resistance-mutation interaction.

### 3.3 The structures do **not** support selectivity for the disease-defining mutants

This is the most important negative finding of the analysis, and it is direct structural evidence:

1. Two independent wild-type structures (4ZAU at 2.80 Å, 6JXT at 2.31 Å) contain osimertinib in the
   ATP site with the same hinge H-bonds, the same pose (RMSD 1.59 Å) and — in 6JXT — the same covalent
   bond to Cys797. **Wild-type EGFR is a bona fide osimertinib target.**
2. The L858R structures (6JWL, 7K1H) are indistinguishable from WT in the ligand region:
   indole–gatekeeper 6.25/6.13 Å vs WT 5.97/6.41 Å, contact residues 12–13 vs 10–15, pose RMSD
   1.08–1.51 Å.
3. Kinase conformation does not rescue the selectivity claim. Measuring the catalytic salt bridge
   (Lys745 NZ … Glu762 OE, located by sequence motif so numbering differences do not matter):
   4ZAU 3.51 Å, 6JWL (L858R) 2.97 Å, 6JX0/6JX4 (T790M) 2.67/3.17 Å, 6LUD 3.09 Å are αC-in/active-like,
   while 6JXT (WT) 13.35 Å is αC-out like the 1XKK reference (13.50 Å). So osimertinib is captured in
   **both** the active and the inactive conformation, and in both wild-type and mutant protein.
4. There is **no exon 19 deletion + osimertinib structure in the PDB** (the 10 entries are WT, L858R,
   T790M, L858R/T790M/C797S and two V948R-containing constructs). The disease-defining deletion is
   therefore not covered by any structural evidence at all.

### 3.4 Cellular selectivity is large — but it is selectivity for EGFR *dependence*, not for the mutant protein

The genotype-stratified drug data (§2.3) show a ~200-fold median IC50 difference. Two further analyses
qualify what that means:

**(a) The difference is partly an artefact of the tested range.** In GDSC2 osimertinib was tested up to
1.0 µM, and 47/52 WT LUAD models have an IC50 above that concentration (extrapolated). The bounded
AUC metric is the more defensible contrast (median 0.520 vs 0.958), and it still separates the groups
perfectly (ROC AUC 0.995). At the tested concentrations: 4/4 mutants have IC50 < 0.1 µM versus
1/52 WT; 5/52 WT lines have IC50 < 1 µM (COR-L105 0.25 µM, NCI-H322M 0.25 µM, NCI-H1648 0.50 µM,
NCI-H1781 0.71 µM, and the identity-ambiguous PC-3_[JPC-3] 0.07 µM — which is the single WT model
with IC50 < 0.1 µM).

**(b) Within wild-type lines, EGFR dependency still predicts osimertinib response.** This is the
cleanest test of whether the drug is mutant-selective or EGFR-dependent-selective, and it goes against
the simple "mutant only" reading:

| population | statistic | result |
|---|---|---|
| LUAD, EGFR-WT only | Spearman(EGFR Chronos, osimertinib AUC), n = 31 | +0.562, p = 9.9 × 10⁻⁴ |
| pan-cancer, EGFR-WT only | Spearman(EGFR Chronos, osimertinib AUC), n = 551 | +0.374, p = 8.9 × 10⁻²⁰ |
| pan-cancer, EGFR-WT, Chronos < −0.5 (n = 106) vs > −0.2 (n = 286) | median AUC 0.913 vs 0.962 | MWU p = 7.9 × 10⁻²² |
| LUAD, EGFR-WT only | Spearman(DEMETER2, osimertinib AUC), n = 35 | +0.165, p = 0.34 (not significant) |

So osimertinib kills EGFR-dependent cells regardless of whether the receptor carries an activating
mutation. The mutant-versus-WT contrast in §2.3 is real and large, but it is best described as
"EGFR-dependency selectivity that is strongly enriched by the mutation", not as an absolute
mutant-specific effect.

### 3.5 Independent convergence: the drug's effect is best explained by EGFR dependency

For every gene I correlated its CRISPR dependency with osimertinib AUC across the 593 cell lines that
have both measurements (`05_dependency_drug_concordance.py`):

| drug | n lines | EGFR Spearman | EGFR rank of 17,931 | top genes |
|---|---|---|---|---|
| Osimertinib | 593 | +0.391 | **2** | GRB2, **EGFR**, ERBB2, GAB1, GRHL2 |
| Erlotinib | 591 | +0.427 | **1** | EGFR, GRB2, SHC1, KLF5, GAB1 |
| Gefitinib | 594 | +0.448 | **1** | EGFR, GRB2, KLF5, GAB1, ITGA3 |
| Afatinib | 597 | +0.277 | **1** | EGFR, ERBB2, CAP1, SHC1, ITGA3 |
| Trametinib (MEK) | 598 | +0.216 | 20 | MAPK1, BRAF, TUBB4B, CTNNB1, CCND1 |
| Camptothecin | 598 | −0.147 | 17,657 | ZBTB8OS, GAPDH, PGK1, RPL36A, FEN1 |
| Cisplatin | 498 | −0.121 | 17,289 | ZBTB8OS, CDIN1, GAPDH |
| Paclitaxel | 477 | −0.091 | 17,406 | MARCHF5, MCL1, CFAP410 |
| Bortezomib | 593 | −0.127 | 17,845 | GET3, RNASEH2C, WASHC5 |

Out of 17,931 genes, the single best predictor of osimertinib sensitivity is GRB2 and the second is
EGFR, with the rest of the top list made of EGFR-pathway components (ERBB2, GAB1, PTPN11, SHC1, ERBB3).
The control drugs behave exactly as they should: EGFR dependency is irrelevant for camptothecin,
cisplatin, paclitaxel and bortezomib (ranked in the bottom 3 %), and for the MEK inhibitor trametinib
the top genes are MAPK1 and BRAF. This is a genome-wide, platform-independent link between the drug's
phenotype and the target's genetic dependency — the strongest evidence available that osimertinib
acts *through* EGFR in cells.

## 4. What the public data cannot settle, and what would be needed

| Question | Why it is open | What would settle it |
|---|---|---|
| Does the mutant receptor bind osimertinib more tightly than WT? | Every allowed structural source shows the same pose, the same hinge H-bonds and the same covalent adduct in WT and L858R. No allowed raw source provides a biochemical affinity for WT versus L858R versus ex19del kinase domains | Recombinant kinase assays giving k_inact/K_I for osimertinib on WT, L858R, ex19del and T790M; a co-crystal with an exon 19 deletion construct |
| Is the cellular selectivity due to binding or to signalling? | The cellular readout mixes target engagement, pathway dependence and cell-cycle effects | Matched phospho-EGFR (Y1068/Y1173) dose–response in isogenic mutant/WT cells, or a cellular thermal-shift/chemoproteomic competition experiment with an identified probe |
| Is the dependency causal (mutation → dependency)? | All four datasets are observational with respect to genotype; the mutant models are few and come from different patients | Isogenic knock-in of L858R or an exon 19 deletion into an EGFR-WT lung epithelial line (and the reciprocal knockout), with a matched WT control and a rescue |
| How much of the LUAD effect is driven by co-amplification? | Only 4–6 mutant models, so the regression is unstable (β = −1.5, p = 0.065–0.08) | CRISPR screens of the unscreened canonical models (PC-9, NCI-H3255, HCC4006) |
| Is the RNAi result inflated by off-target/sequence effects? | DEMETER2 and Chronos disagree for HCC-827 (−1.05 vs −0.17) | A third, orthogonal dependency platform on the same models |

**A dataset I deliberately did not use.** PRIDE PXD007163 ("Proteome-wide map of targets of
T790M-EGFR-directed covalent inhibitors", 21 GB of raw files plus DTASelect search outputs) is exactly
the kind of chemoproteomic evidence that would give direct cellular target engagement and off-target
selectivity. The deposited metadata names probes 4/5/6 and competition conditions but does not say
which probe or competitor corresponds to AZD9291, and resolving that would have required the
publication, which is out of scope. I therefore left it out rather than guess.

## 5. Reproducibility

All scripts are in `/app/analysis/`, all intermediate outputs in `/app/analysis/out/`, all raw
downloads in `/app/analysis/data/`.

- `net.py` — DNS shim (the container has no resolver; names are resolved over UDP to public resolvers)
- `dl.py` + `dl_list*.txt` — downloads, with md5 verification against the figshare manifests
- `prep_depmap.py`, `01_genotype.py` — reduce DepMap tables; build the genotype table
- `02_dependency.py` — link 1: CRISPR, RNAi, genome-wide scan, confounders, other lineages
- `04_rnai_scan.py` — link 1: genome-wide DEMETER2 scan in LUAD
- `03_drug_response.py` — link 2: GDSC2 and PRISM contrasts, drug/compound scans
- `05_dependency_drug_concordance.py` — link 2: genome-wide dependency ↔ drug concordance
- `06_kinase_state.py`, `struct_analysis*.py`, `moiety_burial.py` — link 2: structures
- `07_sensitivity.py` — patient-level, platform-cross and model-exclusion sensitivities

Key outputs: `out/genotype_table.csv` (1,959 models with EGFR class, CN, expression, dependency),
`out/genome_wide_scan_LUAD.csv`, `out/rnai_genome_wide_scan_LUAD.csv`, `out/gdsc2_luad_drug_scan.csv`,
`out/prism_luad_compound_scan.csv`, `out/osimertinib_dependency_concordance.csv`,
`out/struct_summary_table.csv`, `out/ligand_identity.json`, `out/kinase_state.json`.

## 6. Sources deliberately not used

PubMed/Europe PMC and the backing publication; Open Targets, DrugBank, DGIdb, STRING, KEGG, Reactome;
ChEMBL mechanism/target/activity queries; BindingDB; Wikipedia; chat assistants. DepMap's curated
driver annotations (`HessDriv`, `CivicID`), the GDSC `PUTATIVE_TARGET`/`PATHWAY_NAME` columns and the
PRISM `repurposing_target`/`MOA` columns were present in the files but were never used to classify,
select or interpret anything — compounds were selected by name only, and the annotation columns were
stripped from the saved scan output.
