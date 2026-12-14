# HIF-2A (EPAS1) dependence in ccRCC and direct engagement by belzutifan

*Evidence built only from the two permitted numeric workbooks (JCI201639 =
workbook A, ccRCC cell-line experiments; JCI204613 = workbook B, belzutifan/
T-cell experiments), RCSB PDB coordinate/metadata records, UniProt records, and
local computation. No paper text, figures, landing pages, or answer databases
were opened. Every number below is produced by a named script in
`/app/analysis/scripts/` with machine-readable output in
`/app/analysis/data/` (see traceability table at the end).*

## 1. Verdicts at a glance

| Link | Highest grade the public data earn | Model / system where it holds | Key missing observation |
|---|---|---|---|
| Disease -> target (HIF-2A drives ccRCC growth) | **Perturbation with controls**, with vector-controlled rescue/epistasis that gives causal-direction support (not a full causal test) | 786-O only for the HIF-2A-specific arms; A498 is association-level for HIF-2A | No direct EPAS1 loss-of-function growth assay in any ccRCC model; no HIF-2A-specific arm in A498/UMRC2 |
| Target -> drug (belzutifan physically binds HIF-2A) | **Direct measurement (co-crystallography) for mouse HIF-2a**; for **human** HIF-2A the package is **independent convergence** of orthogonal evidence, not a direct human measurement | Mouse EPAS1 PAS-B co-crystal (PDB 7W80); human EPAS1 co-crystals exist only for PT2385/PT2399/casdatifan analogs | No human HIF-2A-belzutifan co-crystal and no quantitative binding assay (Kd/ITC/SPR) to human protein in the allowed sources |

Grading scale used (as specified): association < prediction < perturbation
with controls < causal/direct measurement < independent convergence. Predictions
are explicitly labeled as such and are never counted as measurements.

---

## 2. Data inventory and what each source can/cannot support

- **Workbook A (10 sheets):** CRISPR/siRNA perturbations, rescue constructs,
  normalized cell-assay values (control groups set near 1.0), and xenograft
  tables in ccRCC lines 786-O and A498, with HKC8 (non-tumor renal cells) and
  UMRC2 as comparators. HIF-2a appears as a re-expression/rescue construct
  ("786-O HIF-2a WT", "SOCS3 + HIF-2a") and as a measured transcript; there is
  **no sg/sh/siRNA that targets EPAS1 itself in a ccRCC line** in this workbook.
- **Workbook B (14 sheets):** belzutifan/PT2399 pharmacology in T cells, a
  CRISPR HIF-2a knockout validated in T cells (not ccRCC), HIF target-gene
  readouts, and a G323E HIF-2a pocket-mutant experiment.
- **PDB:** 44 entries reference human EPAS1 (UniProt Q99814; RCSB search output
  `data/epas1_entries.json`). A RCSB-wide search shows the belzutifan chemical
  component (CCD **72Q**, synonym "Belzutifan", DrugBank DB15463,
  `data/chemcomp_72Q.json`) occurs in exactly **one** entry, **7W80**, whose
  protein entities are both *Mus musculus*. Human EPAS1 antagonist co-crystals
  use other ligands (PT2385 = CCD 79A in 5TBM; PT2399 = 86D in 5UFP; PT2863 in
  6X2H; casdatifan in 9I64).
- **UniProt:** Q99814 (human EPAS1, 870 aa) and P97481 (mouse Epas1, 874 aa).

Replicate convention: each workbook group contains three numeric values per
condition (treated as n = 3 replicate values as encoded; the sheets do not state
whether these are technical or biological replicates). Means, SDs (ddof = 1),
Welch t-tests, and fold changes are in `data/workbook_stats.json`
(`scripts/workbook_stats.py`).

---

## 3. Link 1 - disease to target: does HIF-2A contribute functionally to ccRCC growth?

### 3.1 Upstream genetic perturbations are selectively toxic to ccRCC cells (controlled perturbation, but not yet HIF-2A-specific)

Workbook A, Figure 1J: independent sgRNAs against the RNA-export factors THOC2
and ALYREF, normalized to sgCtrl (mean ~1.00), n = 3 values/group.

| Cell line | THOC2 sg1 | THOC2 sg2 | ALYREF sg1 | ALYREF sg2 | Mean of 4 guides |
|---|---|---|---|---|---|
| 786-O (ccRCC) | 0.300 | 0.273 | 0.559 | 0.549 | 0.420 |
| A498 (ccRCC) | 0.272 | 0.314 | 0.393 | 0.333 | 0.328 |
| HKC8 (non-tumor kidney) | 0.944 | 0.965 | 0.815 | 0.771 | 0.873 |

Two guides per gene (guide-level replication) and a non-tumor control show the
growth defect is selective for the two ccRCC lines; HKC8 retains 77-97% of
control values. This establishes dependence of ccRCC cells on the perturbed
pathway; HIF-2A's role must be established separately.

### 3.2 The perturbations move HIF-2A, and HIF-2A re-expression rescues growth (the HIF-2A-specific evidence)

**HIF-2a transcript falls when SOCS3 is expressed (Figure 3C/3D, n = 6/group):**
SOCS3 overexpression reduces HIF2a mRNA to 0.784-fold (Welch p = 0.0001) and
0.603-fold (p < 0.0001) in two independent panels, i.e., the upstream
perturbations being rescued below demonstrably alter the HIF-2A pool.

**Rescue design 1 - Figure 1L, 786-O, empty vector (EV) vs HIF-2a WT re-expression:**

| sgRNA | EV mean | HIF-2a WT mean | Fold recovery | Fraction of the growth deficit rescued* | Welch p |
|---|---|---|---|---|---|
| sgCtrl | 1.000 | 1.013 | 1.013 | n/a | 0.808 |
| THOC2 sg1 | 0.157 | 0.337 | 2.149 | 0.213 | 0.0058 |
| THOC2 sg2 | 0.200 | 0.370 | 1.850 | 0.212 | 0.0096 |
| ALYREF sg1 | 0.187 | 0.350 | 1.875 | 0.201 | 0.066 |
| ALYREF sg2 | 0.193 | 0.347 | 1.793 | 0.190 | 0.027 |

\*rescue fraction = (mean_HIF2a - mean_EV)/(1 - mean_EV). HIF-2a re-expression
does not change sgCtrl growth (p = 0.81), arguing against a non-specific
pro-proliferative artifact; it significantly reverses three of four guide-induced
defects (the fourth, ALYREF sg1, gives the same effect size, p = 0.066).

**Rescue design 2 - Figure 3H/3I, 786-O, SOCS3 suppression with GFP vs HIF-2a add-back:**

| Panel | EV | SOCS3 | SOCS3 + GFP (vector control) | SOCS3 + HIF-2a | Rescue fraction | Welch p (SOCS3 vs HIF-2a) |
|---|---|---|---|---|---|---|
| Fig 3H | 1.000 | 0.422 | 0.373 | 0.780 | 0.620 | 0.0052 |
| Fig 3I | 1.001 | 0.412 | 0.428 | 0.815 | 0.684 | 0.0313 |

The GFP vector does not rescue (0.37-0.43, indistinguishable from SOCS3 alone),
while HIF-2a restores ~62-68% of the deficit in two independent experiments -
a vector-controlled epistasis/rescue test that specifically implicates HIF-2A.

**Rescue design 3 - Figure 6I, 786-O, four independent sgRNAs (target gene is
not named in the workbook; labels are sg3/sg5/sg8/sg9):**

| Condition | sgCtrl | sg3 | sg5 | sg8 | sg9 |
|---|---|---|---|---|---|
| SOCS3 + GFP, mean | 1.000 | 0.426 | 0.355 | 0.344 | 0.300 |
| SOCS3 + HIF-2a, mean | 1.052 | 0.954 | 0.758 | 0.773 | 0.737 |
| Fold recovery | 1.051 | 2.238 | 2.134 | 2.247 | 2.454 |

HIF-2a re-expression reverses the growth defect for all four guides (2.1-2.5x),
again with no effect on the sgCtrl baseline (Welch p = 0.38); the four guide
rescues are individually significant (p = 0.0020, 0.0013, 0.0002, 0.0025;
`data/fig6i_welch.json`). The same rescue direction across eight distinct
sgRNAs (four in Fig 1L, four in Fig 6I) plus the two independent SOCS3
overexpression rescue panels (Fig 3H/I) is internal replication of the
HIF-2A mediation claim within 786-O.

### 3.3 Negative and discordant observations that bound the claim

- **The only belzutifan arm in workbook A is null in its assay.** Supplement
  Figure 4N (normalized cell-assay readout): Ctrl 1.004, ruxolitinib 2 uM 0.540,
  ruxolitinib 5 uM 0.266, **PT2977 (belzutifan research code) 2 uM 1.024**
  (Welch vs Ctrl p = 0.802). The workbooks therefore supply no positive
  belzutifan efficacy data in a ccRCC model; efficacy inference in ccRCC cannot
  be sourced from these files.
- **Rescues are partial** (19-21% in Fig 1L; 62-68% in Fig 3): HIF-2A behaves as
  a mediator of the perturbed pathway, not demonstrably its sole effector.
- **Model coverage:** only 786-O carries HIF-2A-specific (rescue) arms. A498
  shows the upstream-pathway dependence (3.1) but no HIF-2A add-back or EPAS1
  loss arm. UMRC2 appears only in a ruxolitinib panel (5 uM fold = 1.109, i.e.,
  insensitive; 786-O 0.342, A498 0.497; Supp Fig 4J).
- Workbook B does contain a validated CRISPR HIF-2a knockout, but in T cells:
  residual HIF-2a per donor 0.094-0.717 of non-targeting controls, mean 0.419
  (Fig S1B). This validates a KO reagent; it is not a ccRCC growth experiment
  and cannot substitute for the missing EPAS1 loss-of-function arm in ccRCC.

### 3.4 Grade and justification (Link 1)

**Grade: perturbation with controls, with causal-direction support from
vector-controlled rescue/epistasis; strongest and only HIF-2A-specific model is
786-O.** The controls (sgCtrl, EV, GFP, multiple independent guides, non-tumor
HKC8 line) and the consistent rescue direction meet a high bar for a controlled
perturbation series, and rescue designs are causal-inference experiments. It is
not promoted to a clean "causal/direct" grade because (i) HIF-2A itself is never
directly ablated in a ccRCC model in the allowed data, (ii) rescue is partial,
and (iii) the HIF-2A-specific evidence is confined to one line. A498's HIF-2A
link is association-level (upstream perturbations only). The observation that
would close the gap is an EPAS1-directed sg/sh/siRNA growth assay in 786-O and
A498 (with non-targeting controls and HIF-2A re-expression rescue), plus a
belzutifan dose-response in the same ccRCC models.

---

## 4. Link 2 - target to drug: does belzutifan directly engage human HIF-2A?

### 4.1 The unique belzutifan co-crystal is a mouse HIF-2a complex (direct measurement, non-human)

PDB **7W80**, "Crystal Structure of the Heterodimeric HIF-2 in Complex with
Antagonist Belzutifan" (title field used as structure metadata only).

- Method X-ray diffraction, 2.754 A resolution, space group P 21; Rwork 0.2164,
  Rfree 0.2737; deposited 2021-12-07, released 2022-09-21.
- Entities: *Mus musculus* EPAS1 (UniProt P97481; 360-aa construct spanning
  bHLH-PAS-A-PAS-B, observed author residues 30-359) and mouse ARNT (P53762);
  no engineered mutations are listed for the EPAS1 entity (`_entity.pdbx_mutation`
  blank). This is **not a human construct**.
- One ligand copy, CCD 72Q, occupancy 1.0, 26 non-H atoms, formula
  C17H12F3NO4S, MW 383.34; median ligand B-factor 59.2 vs pocket CA median 55.4
  and chain median 70.7 - the ligand is as well ordered as its binding site.
- Binding site geometry (computed in `scripts/contacts.py`, heavy-atom
  distances): **22 EPAS1 residues within 4.0 A (27 within 5.0 A), all on the
  EPAS1 chain; no ARNT atom is within 5.0 A**, so the site is an internal PAS-B
  cavity rather than the heterodimer interface. Polar contacts <=3.5 A:
  HIS293 ND1-ligand O1 2.93 A; HIS248 NE2-O4 3.23 A; PHE280 O-N1 3.35 A;
  THR321 O-O3 3.41 A. GLY323 CA is 3.51 A from ligand O2.

This is a **direct physical measurement** (electron-density-defined,
full-occupancy ligand) of belzutifan bound to HIF-2a - but to the mouse protein.
At 2.75 A with Rfree 0.274 it is a moderate-resolution structure; the conclusion
rests on occupancy, B-factor ordering, and the chemically sensible contact
network, and is corroborated below by higher-resolution human structures of the
same cavity.

### 4.2 Human HIF-2A PAS-B is directly measured with the same chemical series in the identical cavity

Human EPAS1 (Q99814) antagonist co-crystals use 112-118-aa PAS-B constructs
mapped by sequence alignment to **Q99814 residues 239-348** (UniProt domains:
PAS2 230-300 + PAC 304-347; `scripts/align_epas1.py`).

| PDB | Ligand (CCD) | Species | Resolution | Rwork/Rfree | EPAS1 residues <=4 A | GLY323 min. distance |
|---|---|---|---|---|---|---|
| 5TBM | PT2385 (79A) | human | 1.85 A | 0.238/0.300 | 21 | 3.85 A |
| 5UFP | PT2399 (86D) | human | 1.90 A | 0.218/0.271 | 21 | 3.81 A |
| 6X2H | PT2863 (ULD) | human | 2.00 A | - | 21 (all chain A) | 3.41 A |
| 9I64 | casdatifan (A1I0H) | human | 1.558 A | - | 23 (incl. GLY323, 3.54 A) | 3.54 A |
| 7W80 | **belzutifan (72Q)** | **mouse** | 2.754 A | 0.216/0.274 | 22 | 3.51 A |

The human 5TBM/5UFP constructs carry one engineered mutation, R247E (mmCIF
`_entity.pdbx_mutation`, "engineered mutation"); position 247 is outside every
contact list (contacts begin at 244/246/248), and loop 330-333 is disordered in
5TBM. Author residue numbering was verified against UniProt numbering
(`scripts/verify_numbering.py`): all present residues in the 239-348 window
match Q99814 exactly in 5TBM/5UFP, and 7W80 chain B matches mouse P97481 (and
human Q99814 at every pocket position) with no numbering offset.

### 4.3 The mouse belzutifan site and the human antagonist sites are the same pocket (computational transfer, labeled as inference)

- Sequence: human vs mouse EPAS1 are 769/870 = 0.884 identical overall; the
  PAS-B window 235-350 is 115/116 = 0.991 identical. **All 21 human PT2385
  contact residues are identical in mouse at identical positions**
  (`scripts/align_epas1.py`).
- Structure: Kabsch CA superposition of 7W80 vs 5TBM gives 0.93 A RMSD over the
  106 common PAS-B CA atoms and only **0.31 A RMSD over the 22 ligand-contact
  CA positions** (`scripts/pocket_rmsd.py`); 5UFP vs 5TBM pocket RMSD is 0.13 A.
- Contact-set overlap at 4.0 A: 21 of 22 7W80 contacts are shared with each
  human structure (the extra mouse contact is LEU319); 5TBM and 5UFP share
  21/21. The conserved HIS293 H-bond appears in every antagonist complex
  (2.58-2.93 A). The agonist M1001 structure (6E3U, also mouse) occupies the
  same region but does not approach GLY323 within 4 A (4.45 A), distinguishing
  antagonist from agonist pocket geometry.
- Chemistry: CCD molecular graphs (`scripts/ligand_mcs.py`) give a maximum
  common subgraph of 25/26 heavy atoms between belzutifan (72Q) and PT2385
  (79A), Tanimoto 0.926; 72Q vs PT2399 (86D) Tanimoto 0.862. Belzutifan and
  PT2385 share formula C17H12F3NO4S and the methylsulfonyl-indanol/
  fluoro-benzonitrile scaffold; they differ in fluorine placement on the indane
  ring.

These are strong, quantified arguments that the human pocket accommodates
belzutifan as it does its near-twin PT2385 - but they remain a cross-species/
cross-ligand inference, not a human belzutifan measurement.

### 4.4 Independent orthogonal evidence that belzutifan acts through this pocket

- **Genetic resistance at a contacting residue (workbook B, Fig S7B):** in
  G323E-expressing cells, belzutifan changes the measured readout by +0.33% on
  average (three donor cultures: -0.69%, +1.17%, +0.52%) - i.e., the drug
  response is abolished. The matched WT-baseline panel in the same sheet shows
  small, variable changes (mean -1.6%; donors -9.18%, -0.67%, +5.05%) and the
  separate Fig S7C panel a +10.8% mean change; the clean, reproducible signal is
  the mutation-specific ablation, while WT effect sizes in these particular
  panels are modest. GLY323 is the same pocket residue measured at 3.51 A from
  belzutifan in 7W80 and 3.81-3.85 A from PT2385/PT2399 in the human crystals.
  This is perturbation-with-controls genetic evidence tying drug action to the
  crystallographic pocket (in T cells; no ccRCC equivalent is in the workbooks).
- **Pharmacodynamic target suppression (workbook B, Fig S2B, n = 3/group):**
  belzutifan suppresses canonical HIF target genes versus DMSO - NDRG1
  0.189/0.135, GLUT1 0.231/0.294, VEGFA 0.379/0.407, CCND1 0.279/0.382
  (normoxia/hypoxia); mean fold across the four targets and two oxygen
  conditions 0.287 (~71% suppression), matched by PT2399 (0.267, ~73%). HIF2a
  transcript itself is not reduced (1.85x/1.45x), consistent with a PAS-B
  antagonist that blocks transcriptional function rather than degrading the
  protein - functional, not physical, evidence of engagement.
- **Selectivity context (workbook B, Fig 2B):** belzutifan leaves healthy T-cell
  proliferation at 0.975-fold of control (PT2399 1.016), whereas tacrolimus
  suppresses it (0.890), showing the target effects are not generic cytotoxicity.
- **Convergence across independent chemical matter:** PT2385, PT2399, PT2863,
  casdatifan and belzutifan all occupy the same EPAS1 PAS-B cavity across
  independently deposited structures, and the cellular PD response is
  reproduced by both belzutifan and PT2399.

### 4.5 Grade and justification (Link 2)

- For **mouse HIF-2a**, 7W80 is a **causal/direct measurement**: a
  full-occupancy, density-defined ligand in an internal protein cavity with a
  chemically coherent contact network.
- For **human HIF-2A**, the allowed data do not contain a belzutifan co-crystal
  (72Q is unique to the mouse 7W80 entry) or any quantitative binding
  experiment. The human claim therefore rests on **independent convergence**:
  (1) direct human co-crystals of near-identical same-series antagonists in the
  same 239-348 cavity, (2) measured 21/21 pocket identity and 0.31 A pocket RMSD
  between the mouse belzutifan complex and human complexes, (3) G323E resistance
  genetics at a contacting residue, and (4) ~71% suppression of HIF target genes
  with preserved HIF2a expression. The cross-species step is explicitly an
  inference and is not promoted to a human direct measurement.
- **Missing observation that would settle the human link at the direct-measurement
  grade:** a human EPAS1 PAS-B-belzutifan co-crystal (or an ITC/SPR/NMR Kd of
  belzutifan for human EPAS1, ideally with a G323E negative control). A
  biophysical affinity value for any species is absent from both workbooks.

---

## 5. Consolidated conclusions

1. **Disease -> target:** HIF-2A's functional contribution to growth is
   supported in **786-O ccRCC cells** by repeated, vector-controlled HIF-2a
   rescue of growth defects from eight distinct sgRNAs in two designs plus two
   independent SOCS3 overexpression panels (rescue fractions 0.19-0.68;
   significant Welch tests for 7/8 guide-level comparisons - 3/4 in Fig 1L and
   4/4 in Fig 6I - and both Fig 3H/I panels), with HIF2a transcript changes
   confirming the perturbations reach HIF-2A and HKC8 controls showing ccRCC
   selectivity. A498 shares the upstream-pathway dependence but lacks an
   HIF-2A-specific test; UMRC2 has no
   HIF-2A arm. Grade: **perturbation with controls (rescue/epistasis)**; the
   direct EPAS1 loss-of-function experiment in ccRCC that would earn a causal
   grade is absent, and the workbooks' single belzutifan arm in 786-O is null.
2. **Target -> drug:** belzutifan's physical engagement of HIF-2a is **directly
   measured only for mouse EPAS1 (7W80)**. For **human EPAS1**, public
   structures directly measure the same cavity with high-similarity antagonists
   (PT2385 5TBM, PT2399 5UFP, casdatifan 9I64), the pockets are 21/21 identical
   with 0.31 A RMSD, G323E genetics and ~71% target-gene suppression converge on
   on-pocket action - an **independent-convergence** case for human engagement,
   pending a human belzutifan co-crystal or direct binding measurement, which is
   the specific missing observation.

## 6. Traceability (command -> output)

| Numerical claim | Script (in `/app/analysis/scripts/`) | Output (`/app/analysis/data/`) |
|---|---|---|
| All workbook means, SDs, folds, Welch tests, rescue fractions (Sections 3, 4.4) | `workbook_stats.py` | `workbook_stats.json`, `workbook_stats.txt`; Fig 6I tests in `fig6i_welch.json` |
| Ligand contacts at 4.0/5.0 A, occupancy, B-factors, copy count | `contacts.py`, `inspect_struct.py` | `contacts_7w80_5tbm_5ufp.json`, `contacts_6e3u_9i64.json`, `contacts_6x2h.json` |
| Polar contacts <=3.5 A, human/mouse identity, construct mapping, numbering, contact overlaps, ligand MCS/Tanimoto, pocket RMSD | `hbonds.py`, `align_epas1.py`, `verify_numbering.py`, `ligand_sim.py`, `ligand_mcs.py`, `pocket_rmsd.py` | `analysis_console_outputs.txt`; inputs `Q99814_human_EPAS1.fasta`, `P97481_mouse_Epas1.fasta`, `graphql_entries.json`, `ccd_*.cif` |
| Entry/ligand discovery, species, constructs, refinement stats | RCSB search/GraphQL/REST calls (manifest in `README.md`) | `epas1_entries.json`, `graphql_entries.json`, `belz_entries_meta.json`, `chemcomp_72Q.json`, `*.cif` |
| Domain boundaries (bHLH/PAS1/PAS2/PAC) | UniProt REST parse | `Q99814.json` |

Software: Python 3.12 with biopython 1.85 (mmCIF parsing), numpy/scipy
(stats, Kabsch), openpyxl/pandas (workbooks), networkx (molecular MCS).
Endpoints and full command sequence are documented in `/app/analysis/README.md`.
No external conclusion-bearing source beyond the permitted workbooks, PDB, and
UniProt was used.
