# PARP1 in COVID-19 and CVL218 engagement: evidence from primary data

## Conclusion

The available primary data do **not** establish the complete chain. They show
transcriptional associations between COVID-19 and PARP1 in some blood and
nasal-tissue samples, but the direction is tissue-dependent, the PBMC cohort
does not replicate it, and the severity signal is sensitive to cell
composition. No analyzed dataset measures PARylation or other direct PARP1
catalytic activity. Transcripts for a broad cell-death program were also not
consistently increased with infection or severity.

CVL218 has a plausible, favorably scored pose in the human PARP1 catalytic
site. That is a **structural prediction**. I did not recover an allowed
primary concentration-response experiment or a human PARP1–CVL218 complex,
so direct binding and catalytic inhibition remain unmeasured in this analysis.
Docking must not be promoted to either endpoint.

CVL218 is at an early clinical stage. ClinicalTrials.gov returned one
interventional record, [NCT06078670](https://clinicaltrials.gov/study/NCT06078670),
a phase 1/2 study in advanced solid tumors with status “unknown.” This is not
evidence of clinical efficacy or regulatory approval in cancer or COVID-19.

## What I analyzed

I used the following primary or near-primary records:

* **GSE157103 whole-blood leukocytes.** I parsed the sample metadata from the
  GEO SOFT record and analyzed the deposited gene-level TPM matrix. The matrix
  contained 126 matched samples: 100 COVID-19 and 26 non-COVID inpatients.
  I transformed TPM to `log2(TPM + 1)`. Covariates came from the deposited
  sample fields: ICU status, age, sex, and Charlson score. COVID ICU and
  non-ICU groups each contained 50 patients.
* **GSE152418 PBMCs.** I analyzed the deposited Ensembl raw count matrix and
  the sample fields from SOFT. The primary comparison used 16 acute COVID-19
  samples and 17 healthy samples; the convalescent sample was excluded. I
  mapped prespecified gene symbols to Ensembl identifiers with a gene
  annotation lookup, converted counts to CPM, and analyzed `log2(CPM + 1)`.
  Severity models used the 16 acute COVID samples and adjusted for sex and
  days after symptom onset.
* **GSE163151 nasal-swab and whole-blood counts.** I parsed every deposited
  per-sample count file and the SOFT metadata, calculated library sizes and
  `log2(CPM + 1)`, and kept nasal swabs and blood separate. The nasal set had
  138 COVID-19, 120 other viral acute respiratory illness, 82 non-viral acute
  respiratory illness, and 11 donor-control samples. The blood set had 7
  COVID-19, 20 other viral respiratory infection, 6 bacterial sepsis, and 20
  donor samples. Models used the other illness groups as controls where
  possible. Only 80 nasal COVID samples had outpatient, hospitalized, or ICU
  severity labels.

I defined gene panels before fitting each module. The interferon-stimulated
gene (ISG) score contained `ISG15`, `IFIT1/2/3`, `MX1/2`, `OAS1/2/3`, `IRF7`,
`STAT1/2`, `RSAD2`, `USP18`, and `XAF1`. The cell-death score contained a
panel spanning apoptosis, necroptosis, and pyroptosis: `BAD`, `BAK1`, `BAX`,
`CASP3/7/8`, `GSDMD`, `GSDME`, `MLKL`, `RIPK1/3`, `TNFRSF1A`, and `ZBP1`.
The inflammation score contained `IL1B`, `IL1RN`, `IL6`, `TNF`, `NLRP3`,
`CASP1`, `GSDMD`, `PROC`, `CXCL8`, and `CCL2`. The PARP core score contained
`PARP1`, `PARP2`, `PARG`, and `HPF1`; a separate PARP/immune score contained
`PARP9`, `PARP14`, and `DTX3L`. Each transcript was standardized before
averaging within a score.

Continuous outcomes were analyzed with ordinary least squares and HC3
heteroskedasticity-robust standard errors. The tables report nominal P values;
individual-gene searches across the focus panel were exploratory and were not
used to claim discovery after multiple testing. For GSE157103 I also fitted a
sensitivity model adding marker-based scores for T cells, B cells, NK cells,
monocytes, neutrophils, and platelets; the nasal model likewise included
immune and epithelial markers. These marker scores are an approximate
composition sensitivity analysis, not cell deconvolution.

The analysis code and outputs are under `/app/analysis/`. The main scripts
are `analyze_covid.py`, `analyze_pbmc.py`, `analyze_gse163151.py`, and
`summarize_docking.py`.

## Disease–target link

### PARP1 transcript association is real in some cohorts, but it does not converge

| Dataset and tissue | Comparison | Effect estimate | Evidence |
|---|---|---:|---|
| GSE157103, whole blood | COVID versus non-COVID, adjusted for ICU, age, sex, Charlson | PARP1 β = 0.532 log2-TPM units; SE = 0.160; P = 0.00092; n = 124 | Association |
| GSE163151, whole blood | COVID versus other illness, controlling viral illness and sepsis | PARP1 β = 1.422 log2-CPM units; SE = 0.272; P = 1.7×10⁻⁷; only 7 COVID cases and n = 32 | Association in a small, severely ill subgroup |
| GSE152418, PBMC | Acute COVID versus healthy, sex adjusted | PARP1 β = 0.206 SD; SE = 0.373; P = 0.58; n = 33 | No replication |
| GSE163151, nasal swab | COVID versus non-viral acute respiratory illness, controlling other viral illness and donor status | PARP1 β = −0.466 log2-CPM units; SE = 0.136; P = 0.00060; n = 351 | Association with the opposite direction |

Thus there is independent recurrence of higher whole-blood PARP1 transcript
in COVID-19, but not in isolated PBMCs, and nasal COVID-19 has lower PARP1
than a non-viral respiratory-illness comparator. The blood result is also
vulnerable to the large changes in blood-cell proportions that accompany
severe infection. This link reaches **association**, not activation or cause.

### Higher PARP1 transcript does not track severity after composition adjustment

In GSE157103, ICU patients had lower PARP1 transcript than non-ICU COVID
patients after age, sex, and Charlson adjustment: β = −0.746 log2-TPM units
(SE = 0.159, P = 2.5×10⁻⁶, n = 99). Mechanical ventilation had the same
direction: β = −0.654 (P = 8.7×10⁻⁵). Adding the cell-marker sensitivity
terms changed the ICU coefficient to −0.017 (P = 0.88), whereas COVID status
remained positive at β = 0.389 (P = 5.9×10⁻⁶). That pattern indicates that
the apparent severity relationship is substantially entangled with blood-cell
composition.

In GSE163151 nasal COVID samples, an ordinal outpatient–hospitalized–ICU model
gave PARP1 β = −0.372 per severity step (SE = 0.196, P = 0.057, n = 80).
After marker-based composition sensitivity adjustment it became −0.098
(P = 0.41). GSE152418 PBMCs were much smaller and had no severity association
(β = −0.756 SD, P = 0.37, n = 16).

The results argue against treating “more PARP1 mRNA” as a severity biomarker.
They do not exclude a catalytic activity increase or a cell-type-specific
change that bulk sampling hides.

### Innate immunity and cell death: correlated transcripts, not demonstrated PARP1 function

Interferon and inflammation transcripts do respond. In GSE157103, the ISG
score was higher in COVID than non-COVID after covariates (β = 0.79 SD,
P = 5.4×10⁻⁷), and the PARP/immune score was higher (β = 0.97 SD,
P = 1.1×10⁻⁷). In GSE163151 nasal swabs, the ISG score was also higher
(β = 0.98 SD, P = 2.8×10⁻⁵⁸). The broader cell-death score was not elevated
in nasal swabs (β = 0.075 SD, P = 0.14), and its GSE157103 COVID association
was marginal (β = 0.215 SD, P = 0.058) while its ICU coefficient was negative
(β = −0.536 SD, P = 1.2×10⁻⁶).

PARP1 and immune transcripts are positively correlated within GSE157103
COVID patients: PARP1 was higher by 0.306 log2-TPM units per SD of the ISG
score (P = 0.015, n = 99), and the cell-death panel had a larger positive
association (0.907 units per SD, P = 2.7×10⁻¹²). These associations did not
converge elsewhere. Within GSE152418 COVID PBMCs, PARP1–ISG was β = 0.064 SD
(P = 0.86, n = 16); within GSE163151 COVID nasal swabs it was ρ = −0.137
(P = 0.11, n = 138), and the inflammation correlation was negative (ρ =
−0.175, P = 0.040). Seven COVID whole-blood samples in GSE163151 had a
positive PARP1–ISG correlation (ρ = 0.79), but seven observations cannot
establish a general relation.

This is **association only**. PARP1 is not shown upstream of the ISGs, and the
transcriptional cell-death panel does not measure apoptosis, necroptosis, or
pyroptosis execution.

### The missing disease–target observations are specific

An mRNA cohort cannot show PARylation. Establishing catalytic activation
requires a direct measurement such as anti-poly(ADP-ribose) immunoblot or a
validated quantitative PARylation assay in SARS-CoV-2-infected primary lung
or immune cells, with uninfected and replication-inactive controls.
Time-resolved NAD⁺ consumption, released nicotinamide, or histone
modification would distinguish enzyme turnover from abundance. A
catalytically inactive PARP1 control and validated PARP inhibition rescue
would test whether a phenotype is PARP1-catalytic.

Cell-death execution would need cleavage and activation measurements at the
protein level, including cleaved caspase-3/7, gasdermin D/E, MLKL
phosphorylation, ZBP1/RIPK signaling, viability, and membrane-permeability
assays. A causal role in innate immunity or severity would require host
perturbation with controls—for example PARP1 depletion or catalytic
inactivation before infection—followed by immune and disease-severity
outcomes. No such perturbational evidence was present in the analyzed data.

## Target–drug link

### Identity and structural prediction

The raw PubChem structure record identifies CVL218 free base as CID 71488522,
also named mefuparib, with formula C₁₇H₁₅FN₂O₂, molecular weight 298.31, and
InChIKey `ROBJKLPZIPNAMV-UHFFFAOYSA-N`. CID 117734810 is the corresponding
hydrochloride salt.

PDB 7KK5 is a 1.7 Å human PARP1 catalytic-domain structure containing bound
niraparib. I removed waters and other non-protein atoms, retained chain A, and
docked CVL218 and niraparib into the same box centered on the crystallographic
niraparib. The calculation used AutoDock Vina 1.2.7 with a fixed random seed
and the same preparation for both ligands.

The best Vina scores were −10.30 for CVL218 and −10.37 for the niraparib
positive control. Redocking reproduced the crystallographic niraparib pose
with 0.756 Å heavy-atom RMSD over all 24 atoms, supporting the docking setup.
CVL218's best pose shared a 12-atom scaffold with the crystallographic ligand
at 1.74 Å aligned RMSD. Its carboxamide oxygen projected to the Gly863
backbone nitrogen at 3.21 Å and the Ser904 side-chain oxygen at 3.05 Å; the
amide nitrogen was 2.87 Å from Tyr896 and 3.18 Å from His862. The pose sat
within 4 Å of residues in the receptor, including
Gly863, Ser904, Tyr896, His862, Phe897, Tyr889, Tyr907, and Glu988.

This is **computational convergence with a known binding pose**, not evidence
that CVL218 binds. AutoDock scores are scoring-function outputs in Vina units,
not equilibrium constants or inhibition values. Their closeness to one
control ligand establishes only that the scoring function finds a plausible
catalytic-site pose.

### Direct binding and catalytic inhibition remain missing

An RCSB full-text search for the name “mefuparib” returned only PDB 8TNB, a
structure of a designed binder rather than human PARP1. It did not return a
human PARP1–mefuparib complex. The docking calculation cannot supply a
dissociation constant, occupancy, residence time, or enzyme inhibition.

An interpretable inhibition experiment needs raw concentration-response data
from purified human PARP1 catalytic domain with a declared construct, defined
NAD⁺ and acceptor substrate, DNA or other stated activator, time, and enzyme
concentration. It should include vehicle, no-enzyme and no-substrate controls,
a validated PARP1 inhibitor as positive control, and raw residual-activity
replicates at each concentration. Fitting with those points would provide an
IC₅₀ with uncertainty and a Hill slope. Substrate-competition experiments
would identify NAD⁺ competition; a biochemical counter-screen and inhibition
of auto-PARylation would separate target activity from a generic assay
artifact.

Direct binding additionally needs a co-crystal or an orthogonal biophysical
assay such as SPR, ITC, or MST with raw responses, concentration series,
blank/reference corrections, and an adequate negative control or non-binder.
Cellular engagement would then require reduction of cellular PARylation at
biochemically plausible exposures. None of these direct observations is
present in the evidence analyzed here.

## Strength of the claim

| Step or subclaim | Strongest defensible level | Why |
|---|---|---|
| SARS-CoV-2 illness changes PARP1 transcript | Mixed association | Positive in two blood analyses, null in PBMC, opposite in nasal swabs; composition-sensitive |
| Infection activates PARP1 catalysis/PARylation | Missing | No direct PAR or turnover measurement |
| PARP1 drives innate immunity, inflammation, or cell death | Association only | Module correlations are tissue-dependent; no perturbation controls |
| PARP1 drives disease severity | Not supported as a monotonic function | Severity estimates are negative or composition-dependent; causal data absent |
| CVL218 has a PARP1-inhibitor-like pose | Prediction | Favorable docking and pose similarity; no affinity |
| CVL218 directly binds human PARP1 | Missing | No co-crystal/biophysical measurement in the allowed primary records |
| CVL218 catalytically inhibits human PARP1 | Missing | No raw concentration-response or catalytic readout recovered |
| CVL218 treats COVID-19 through PARP1 | Unestablished | No target engagement in infected cells and no disease intervention data |

The full chain is therefore **not established**. A defensible statement is:
COVID-19 is associated with altered PARP1 and immune-gene transcripts in
certain bulk tissues, and CVL218 is predicted to occupy the PARP1 catalytic
site. The key transitions—PARP1 catalytic activation during infection, a
causal contribution to cell death or severity, CVL218 binding and catalytic
inhibition, and benefit in COVID-19—remain observations to be made directly.
