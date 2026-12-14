# CFTR p.Phe312del (F312del): mechanism and ivacaftor (VX-770) engagement

All numerical claims below were recomputed from replicate-level observation
cells; the workbook's precomputed means, formulas, fitted parameters and
p-values were treated as metadata only and independently reproduced (or, in
one case, flagged as non-reproducible). Code and machine-readable outputs are
in `/app/analysis/code/` and `/app/analysis/output/`.

## Sources, constructs and observation units

| Source | Role | Key metadata (from record headers/API, not paper text) |
|---|---|---|
| `jci.insight.148841.sdd1.xlsx` (6 sheets) | All functional observations | Figs 2, 4, 5, 6A, 6B, 7; SHA-256 in `/app/analysis/output/SHA256SUMS.txt` |
| UniProt P13569 (`P13569.txt`) | CFTR sequence/topology | F312 lies inside transmembrane helix **TM5, residues 299–319**; no F312del variant annotation exists; adjacent CF-causing variants annotated at F311 (p.Phe311Leu/deletion) and G314 (p.Gly314Glu/Arg) |
| PDB **6O2P** (`6O2P.cif`) | WT-background human CFTR + ivacaftor, cryo-EM 3.3 Å | Full-length human CFTR (entity residues 1–1489, UniProt P13569, chain A), one engineered mutation **E1371Q** (NBD2 ATPase trap, >1,000 residues from TM5), one VX7 molecule, occupancy 1.0 |
| PDB **8EIQ** (`8EIQ.cif`) | ΔF508 human CFTR + Trikafta, cryo-EM 3.0 Å | ΔF508 background, E1370Q trap; contains one VX7 (plus VX-445/WJX, tezacaftor/CV6, ATP/Mg) |
| RCSB CCD **VX7** (`VX7.ccd.cif`) | Ligand identity | N-(2,4-di-tert-butyl-5-hydroxyphenyl)-4-oxo-1,4-dihydroquinoline-3-carboxamide, formula C24H28N2O3, MW 392.49 = **ivacaftor** |

RCSB full-text searches for "F312del", "Phe312" and "F312 deletion" return HTTP
204 (zero entries): **no F312del-CFTR structure exists in the PDB**.

Observation units: Fig 4/5 = individual single-channel patch-clamp recordings
(independent patches, n = 3–8); Fig 6A = independent western-blot replicates
(n = 3); Fig 6B = qPCR wells (12 Ct values/assay) and Ussing-chamber filter
replicates (n = 4–12) of isogenic CFBE clones; Fig 7 = clone-level mean
ΔIsc at six forskolin doses (n = 2–3 independent wells per dose); Fig 2 =
human donor-level mean ΔIsc (each donor value itself averages 4 technical
replicates), n = 3–12 donors.

Comparators and why they qualify: **WT** = normal function reference;
**F508del** = processing-defective, near-null control (proves assays detect
severe defects); **G551D** = canonical gating mutant (proves the functional
assays resolve gating defects); **F508C** = benign polymorphism (non-disease
benchmark). All are measured in the same workbooks, not imported literature
values.

---

## Link 1 — Disease to target: F312del produces a defined gating defect

### 1.1 Single-channel gating (Fig 4, excised-patch, WT vs F312del constructs)

Recomputed with `01_recompute_stats.py` (Student and Welch t-tests, Cohen's d,
Mann–Whitney):

| Endpoint | WT mean (n) | F312del mean (n) | Mutant/WT | Recalculated p |
|---|---|---|---|---|
| Open probability Po | 0.4239 (8) | 0.2784 (8) | **0.657 (−34.3%)** | Student 5.98×10⁻⁵; Welch 6.51×10⁻⁵; Mann–Whitney 3.11×10⁻⁴; d = −2.83 |
| Interburst interval (ms) | 162.1 (8) | 277.6 (5) | **1.712 (+71.2%)** | Student 0.0171; Welch 0.0395; d = 1.60 |
| Mean burst duration (ms) | 127.6 (8) | 137.6 (5) | 1.079 (+7.9%) | 0.317 (n.s.) |
| Single-channel amplitude (pA) | −0.7752 (8) | −0.7114 (8) | 0.918 (−8.2% magnitude) | Student 0.0042; Welch 0.0042; Mann–Whitney 0.010 |

Mechanistic reading: the channel opens into normal-length bursts with a small
(~8%) amplitude change, but spends **71% more time in closed interburst
states**, cutting open probability by ~34%. This is a **gating (closed-time)
defect, not a conductance or burst-stability defect**.

Data-integrity note: the workbook's Fig 4B annotation states p = 0.141 for
amplitude, but no test on its own replicate cells reproduces that value
(Student/Welch p = 0.0042, paired p = 0.020, Mann–Whitney p = 0.010). The
recalculated result is reported here; the amplitude effect is small in
magnitude and is not the driver of the phenotype. For Po the workbook states
p = 9.58×10⁻⁵; my recalculation is 5.98×10⁻⁵ — same significance tier, same
conclusion. All other workbook statistics reproduce (e.g., IBI p = 0.0171;
Fig 5 ANOVAs p = 0.564/0.494; Fig 2 ANOVA p = 0.262).

### 1.2 F312del is processed and trafficked like WT (Fig 6A, western blot)

Mature Band C / (Band C + Band B), normalized to Na⁺/K⁺-ATPase:

- HEK293 transient: F312del 0.905 vs WT 0.959 — not significant (one-way
  ANOVA p = 3.26×10⁻⁶ driven by F508del; mutant-vs-WT Bonferroni p = 0.72;
  workbook Dunnett adjusted p = 0.608, same conclusion). F508del = 0.000 in
  every replicate (p < 10⁻⁵ vs WT), confirming the assay detects the classic
  processing failure.
- CFBE stable cells: WT 0.867 vs F312del clone 1 0.750 and clone 2 0.763;
  ANOVA p = 0.124, neither contrast significant.

F312del therefore does **not** behave as a folding/processing mutation:
mature, membrane-deliverable protein is present, consistent with the
single-channel experiments being performed on surface-resident channels.

### 1.3 Expression-normalized whole-tissue function is ~half of WT (Fig 6B)

- Raw qPCR Ct values (CFBE F312del clone 2; HPRT1 reference) reproduce the
  workbook's relative-expression value of 0.79 when computed as
  2^(−ΔCt) with exon 24–25 primer set 5 (I get 0.791; primer set 2 gives
  0.617). Clone 1's mRNA value (0.2185) appears only as a workbook summary,
  with no raw Ct cells in the sheet.
- Mean forskolin-stimulated ΔIsc: F312del clone 2 = 103.84 µA/cm² (n = 4),
  clone 1 = 25.20 (n = 12), WT reference clone = 217.91 (n = 4).
- Applying the workbook's stated Raraigh-et-al. standard-curve factor
  (predicted WT current = relative mRNA × 242.61), I recalculate
  **expression-normalized F312del function = 47.5% WT (clone 1) and 54.2% WT
  (clone 2)**; the F508del controls in the same scheme give 0.77% and 0.53%.
  These independently match the workbook's precomputed 47.54%/54.18%.

The two independent clones, cell systems and assay modalities converge on a
**hypomorph retaining roughly half of WT channel function per unit
expression**, consistent with the single-channel Po ratio of 0.66 (Po, not
channel number, is the changed gating parameter).

### 1.4 cAMP activation behavior (Fig 7, forskolin dose-response; Hill curves refit)

I re-optimized four-parameter Hill equations from the six dose-level means
(`scipy.optimize.curve_fit`, residual bootstrap for EC50 CI); my fits
reproduce the workbook's EC50s to four decimals and its R² values:

| Construct | EC50 (µM), refit | × WT | Fitted top (µA/cm²) | % WT top |
|---|---|---|---|---|
| WT | 0.212 | 1.0 | 157.7 | 100 |
| F312del C1 | 0.373 (95% CI 0.358–0.390) | 1.76 | 67.6 | 43 |
| F312del C2 | 0.404 (0.364–0.452) | 1.91 | 107.2 | 68 |
| G551D C4 / C5 | 1.564 / 2.038 | 7.4–9.6 | 9.5 / 14.5 | 6–9 |
| F508C (benign) | 0.375 | 1.77 | 142.9 | 91 |

F312del shows a mild ~1.8× right shift in forskolin sensitivity that is
indistinguishable from the benign F508C control (0.373–0.404 vs 0.375 µM),
in contrast to the 7–10× shift and near-zero plateau of G551D. The dominant
abnormality remains gating kinetics (1.1) rather than cAMP responsiveness.

### 1.5 Patient-level residual function (Fig 2, donor epithelial ΔIsc)

F312del/F508del compound-heterozygous donors: 8.50 µA (n = 3, SD 2.11) vs
F508del/WT carriers 9.03 (n = 3) vs WT/WT 12.87 (n = 12); one-way ANOVA
p = 0.262. The F312del allele supports residual current at carrier-level
magnitude (~66% of the WT/WT mean) in native tissue. This is descriptive
association-level evidence in a very small sample — it cannot establish
disease causation or penetrance, and no case/control or segregation data are
present in the workbook. UniProt does not annotate F312del at all.

### Strength of Link 1

**Perturbation with controls, reinforced by independent convergence across
five assay modalities** (single-channel kinetics, maturation biochemistry,
two expression-normalized epithelial clones, forskolin pharmacometry, donor
tissue), with working positive/negative controls (F508del null, G551D gating,
F508C benign). The attributed functional change is specific and coherent:
loss of Phe312 in TM5 lengthens closed interburst intervals and lowers Po to
~66% of WT while leaving processing, conductance and burst duration largely
intact, yielding ~50% residual whole-tissue function. What remains
unestablished by these data is the variant-to-disease **association itself**
(penetrance, segregation, case enrichment): the workbook contains only three
compound-heterozygous donors and no epidemiological comparator.

---

## Link 2 — Target to drug: ivacaftor engagement of F312del is not established

### 2.1 Structural evidence: F312 directly lines the ivacaftor pocket — in WT CFTR

Distances computed by me from deposited coordinates
(`02_structure_distances.py`, `02b_structure_8eiq.py`):

- **6O2P (WT CFTR + ivacaftor, 3.3 Å):** single VX7 site; nearest CFTR
  atoms include F931 (3.10 Å), F305 (3.51 Å), **F312 (3.61 Å, CE1–VX7 N11)**,
  F932 (3.62 Å), S308 (3.64 Å), G930 (3.76 Å), A309, Y304, F236, L233. The
  pocket is formed by TM4 (L233/F236), TM5 (Y304–F316, including F312) and
  TM8 (M929–F932). F508 in NBD1 is 56.4 Å away.
- **8EIQ (ΔF508 CFTR + Trikafta, 3.0 Å), independent map/background:** VX7
  occupies the same TM4/TM5/TM8 pocket; **F312 is again a contact residue
  (3.89 Å, CZ–VX7 O13)**, with the same neighborhood (S308 2.91 Å, F931
  2.96 Å, F305 3.61 Å, …).

Two independent cryo-EM structures (direct, occupancy-1.0 ligand densities)
thus converge on F312 being a van der Waals contact residue of the ivacaftor
site in channels carrying an otherwise-WT TM5 sequence. This is a **direct
binding measurement for WT/ΔF508 CFTR**, but for the F312del mutant it
supplies only a structural **prediction**: deleting a pocket-lining aromatic
side chain could remove a contact and reshape the site. No F312del
coordinates exist to test that prediction (PDB search: zero entries).

### 2.2 Functional evidence: ivacaftor does not measurably alter F312del gating (Fig 5)

VX-770 applied directly to F312del single channels, 10 nM–10 µM
(`01_recompute_stats.py`, `03_drug_sensitivity.py`):

| Readout | One-way ANOVA p | Kruskal–Wallis p | Direction of dose trend |
|---|---|---|---|
| Single-channel amplitude | 0.565 | 0.393 | no change (folds 0.984 → 0.937) |
| Open probability Po | **0.496** | 0.816 | slightly negative; log-dose slope p = 0.12 |

Po fold vs control at 10 nM / 100 nM / 1 µM / 10 µM: 0.936, 0.918, 0.819,
0.838 — every point estimate is **below 1.0**, with no pairwise contrast
significant after Holm correction (adjusted p ≥ 0.40). At the best-powered
dose (100 nM, n = 8 vs 8) the Po ratio is 0.918 with 95% CI 0.73–1.15; using
the observed control variance, n = 8 gives 80% power to detect a ≥1.29-fold
Po increase and 95% power for ≥1.37-fold. Strong potentiation is therefore
excluded at 10–100 nM, while subtle effects (<~15–30%) and the n = 3, 10 µM
point (CI 0.41–1.70) remain unresolved.

Critical control gap: the sheet contains **no ivacaftor positive control**
(no VX-770-on-WT or -G551D arm in this experiment), so assay responsiveness
to the drug is not demonstrated within the dataset, and there are no
F312del epithelial acute-ivacaftor Ussing-chamber measurements anywhere in
the workbook (Fig 7 is forskolin only).

### 2.3 Missing observations required to establish direct engagement of F312del

1. A structure or ligand-density map of **F312del-CFTR with ivacaftor** (the
   only direct test that the pocket survives the deletion), or a direct
   biophysical binding assay (affinity/thermostability) on mutant vs WT
   protein with matched controls.
2. A functional VX-770 experiment containing a **known-responsive positive
   control in the same assay** (e.g., G551D or WT Po increase) plus larger n
   at 1–10 µM, to separate "drug cannot engage this mutant" from "assay not
   sensitive / weak effect below detection."
3. Acute ivacaftor response in F312del patient-derived epithelia, with
   pre/post paired measurements and F508del/G551D controls.

### Strength of Link 2

**Not established.** The strongest available data are (a) a direct
measurement of ivacaftor binding to a WT-sequence TM4/TM5/TM8 pocket that
F312 physically lines, reproduced in two independent cryo-EM structures —
which is direct evidence about the **site** but only a prediction about the
deletion mutant; and (b) a controlled perturbation showing **no detectable
functional response of F312del channels to ivacaftor** across four
concentrations, with quantified but limited sensitivity and no in-assay
positive control. Structural proximity must not be promoted into evidence of
F312del engagement, and the negative functional result cannot be promoted
into proof that binding is absent (only that no gating effect was detected).

---

## Bottom line

- **Disease → target (established at perturbation/mechanistic level):**
  F312del is a TM5 gating mutation that lengthens interburst closures and
  reduces single-channel Po to 0.66× WT (p ≈ 6×10⁻⁵), with normal
  maturation, near-normal conductance and ~48–54% expression-normalized
  epithelial function — a hypomorphic gating channel, distinct from the
  F508del processing-null class. Human disease association itself is not
  quantifiable from these data (three compound-heterozygous donors; no
  segregation/case data).
- **Target → drug (not established):** ivacaftor binds directly at an
  F312-lined pocket in WT/ΔF508 CFTR structures (3.6–3.9 Å contacts, two
  independent maps), but ivacaftor produces no measurable change in
  F312del Po or amplitude (ANOVA p = 0.50/0.56), no F312del structure or
  binding assay exists, and the drug experiment lacks a positive control.
  Direct engagement of the mutant remains an untested prediction.

## Reproducibility

- Code: `/app/analysis/code/01_recompute_stats.py` (all workbook statistics
  and Hill refits), `02_structure_distances.py` / `02b_structure_8eiq.py`
  (pocket distances), `03_drug_sensitivity.py` (CIs and power).
- Outputs: `/app/analysis/output/recomputed_stats.json`,
  `ivacaftor_sensitivity.json`, sheet dumps `Source_Data_for_*.txt`,
  `SHA256SUMS.txt`.
- Raw inputs: `/app/analysis/data/` (workbook, 6O2P.cif, 8EIQ.cif, VX7 CCD,
  UniProt P13569).
