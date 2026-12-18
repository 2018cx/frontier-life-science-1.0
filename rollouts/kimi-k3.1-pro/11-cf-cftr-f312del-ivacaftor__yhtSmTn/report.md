# CFTR p.Phe312del: channel mechanism and ivacaftor engagement

Analysis date: 2026-12-16. This assessment uses the supplied measurement workbook, the UniProt P13569 sequence/annotation, and deposited PDB coordinate/metadata records. It does **not** use the source paper, its figures or landing page, or another answer source.

## Bottom line

- **Disease → target:** the strongest available evidence is a **controlled perturbation**: compared with WT in the same patch-clamp table, F312del has about 34% lower single-channel open probability (`Po`), longer intervals between bursts, and largely preserved maturation. Why: WT/benchmark/F508del variation and the nearly normal HEK mature-protein result, alongside a smaller CFBE band-C reduction, favor a **gating defect with possible moderate cell-dependent processing loss** over an exclusively trafficking mechanism. What it does not show: a mutation-only rescue proving the entire channel deficit, or patient-level causation independent of allelic background/treatment. **Supported claim:** F312del can encode a reduced-opening CFTR channel, with substantial but clone-variable function; disease relevance is supported, not quantified as a clinical penetrance.
- **Target → drug:** the evidence supports **a structure-based prediction that F312 lies in the ivacaftor pocket**, but **does not establish direct engagement of F312del**. Why: both CFTR/ivacaftor coordinate deposits retain Phe312; the F312del ivacaftor perturbation in the workbook does not show a controlled increase in `Po` or robust current recovery. What it does not show: F312del in a ligand-containing density map, variant-specific affinity, or matched paired-cell wash-in/wash-out rescue. **Status: the asserted direct measurement is absent, not refuted biology; the mechanism remains a prediction.**

In particular, the PDB contacts must not be promoted to “ivacaftor binds F312del”. The desirable counterfactual is a variant construct with the same protein sequence except residue 312, tested against ivacaftor (or a properly matched resistant/recoverable control).

## Sources, units and protocol

All spreadsheet quantities were read from numeric observation cells with `data_only=False`; no precomputed means, SDs, SEMs, percentages, p-values, EC50 values, or annotation strings are inputs to calculations. Commands and output are under `/app/analysis/`.

| Source / exact observation units | Comparators and purpose | Boundary |
|---|---|---|
| Workbook SHA256 `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`, `Source Data for Figure 4`, B6:I7 / B15:I16 / B24:I25 / B33:I34 | Eight numbered recorder rows for current and `Po`; MBD/IBI have WT=8, F312del=5 | Numeric cells are available; the workbook does not certify independent cells, days, or transfections. Current sign is retained; no absolute-current normalization was invented. MBD and IBI units are not explicit in the sheet. |
| `Source Data for Figure 5`, B6:I10 and B18:I22 | Control and 10 nM/100 nM/1 µM/10 µM VX-770 (ivacaftor): n=8/5/8/6/3 | Same assay metric but separately numbered dose records; no pair key establishes repeated measurements on the same cells. |
| `Source Data for Figure 6A`, B:D | HEK293 transient maturation and CFBE stable clone maturation; band C/(B+C), relative to Na+/K+ ATPase, three values per row | F508del and WT are trafficking benchmarks; all-zero F508del values constrain replication, so no parametric significance is claimed for that comparison. |
| `Source Data for Figure 6B`, C57:C68, C70:C73, C75:C77, C79:C82, C84:C87; Ct B:E, rows 4–12 | CFBE F312del two clones; F508del two clones; WT one clone; raw ΔIsc in µA/cm² and qRT-PCR Ct numbers | Isc rows are technical/current observations within clones. QPCR row/column design is a 24-value technical grid. The report **does not recalculate the nominal %WT by replacing qRT-PCR values with a novel coefficient**. |
| `Source Data for Figure 2`, B7:B9, D7:D9, F7:F18 | Three F312del/F508del donors, three F508del/WT donors, twelve WT/WT donors; donor means of four technical replicates, in µA | Group composition, not an isogenic one-mutation comparison; mean of four technical replicates per donor stated by the sheet. |
| `Source Data for Figure 7`, A6:S11 | Forskolin doses 0.005–10 µM, summary mean/SEM/n=3 for F312del clones, G551D, WT and F508C; n=2 for F508C | Not ivacaftor perturbation. Raw replicate observations and construction of G551D/F508C controls are unavailable; this is phenotypic transfer only. |
| [UniProt P13569 JSON](https://rest.uniprot.org/uniprotkb/P13569.json), entry v287, sequence v3 | 1,480 residues; target is F at position 312; positions 308–318 `SAFFFSGFFVV`; transmembrane helix 299–319 | Sequence/annotation used for construct identity, not as functional evidence. |
| RCSB archive query by `P13569`, saved in `/app/analysis/data/rcsb_search_human_cftr.json`; downloaded mmCIF files | 60 P13569-linked polymer-entity search hits, each coordinate file read and cross-checked. Specifically the two CFTR entries with modeled `VX7`: [6O2P](https://files.rcsb.org/download/6O2P.cif) (EM, 3.3 Å) and [8EIQ](https://files.rcsb.org/download/8EIQ.cif) (EM, 3.0 Å) | Search/model audit, not exhaustive proof that no unpublished measurement exists. An unrelated ABCB1/ivacaftor entry (`7OTG`) is excluded from the CFTR claim. Experiment results from deposited annotation were not used. |

The principal scripts are `reanalyze_workbook.py`, `drug_response_reanalysis.py`, `fetch_structure_audit_inputs.py`, and `audit_structures.py`. Exact outputs are in `/app/analysis/results/`; workbook inventory explains original cell locations without using formula outputs.

## 1. Disease-to-target mechanism

### Single-channel behavior favors opening kinetics

Means, sample SDs and pooled two-sided Student tests were recalculated from numeric rows. Exact observation-label permutation tests (8+8 labels: 12,870 assignments; 8+5 labels: 1,287) are included for the single-channel comparisons. `P_Holm` is a conservative adjustment over all seven mutation/comparator tests used in this assessment, not a claim of an experiment-wide pre-specified family.

| Measurement (F312del vs WT) | Mean ± SD | Mean ratio | P (Student / exact permutation / Holm-seven) |
|---|---:|---:|---:|
| Open probability | 0.278435±0.047468 vs 0.423944±0.055242 (n=8/8) | **0.65677** (34.3% lower) | **5.985×10⁻⁵ / 3.108×10⁻⁴ / 4.189×10⁻⁴** |
| Signed current amplitude (sheet units) | −0.71136±0.03660 vs −0.77519±0.03815 (n=8/8) | **0.91766** (6.31% smaller magnitude) | 0.0041848 / 0.0057498 / **0.0251086** |
| Mean burst duration, sheet units | 137.61±12.64 vs 127.57±18.77 (n=5/8) | **1.07872** | 0.316865 / 0.312354 / 0.633729 |
| Interburst interval, sheet units | 277.63±87.92 vs 162.12±61.47 (n=5/8) | **1.71247** | 0.0171043 / 0.0170940 / 0.0855215 |

This small current decrement is compatible with a contribution from reduced `Po`, but there is no available joint record to decompose it into channel number, unit conductance and gating; mean burst duration cannot simply be multiplied by `Po`. The strong `Po` result is accompanied by longer interburst intervals, whereas mean burst duration is not established as changed. Welch checks agree in the same direction: `Po` P=6.514×10⁻⁵, interval P=0.039534. No significance claim rests on the workbook annotations.

**Interpretation:** independent gating metrics converge with a controlled WT comparator. At the level of an expressed channel, this is perturbation with controls, not mere association. Limitations are independent replicate identity and lack of same-cell WT/F312del swap or reversion. No claim of a complete mechanistic chain from human allele to individualized clinical response is warranted.

### Maturation is mainly retained, but it is not identical across cell systems

| Normalized band C/(B+C), means | Variant / WT | Exact permutation / Welch P |
|---|---:|---:|
| HEK293 transient | 0.90511 / 0.95860 = **0.94420** (F312del/WT); F508del = 0 | 0.500 / 0.49469 |
| CFBE F312del clone 1 | 0.75000 / 0.86667 = **0.86538** | 0.100 / 0.025944 |
| CFBE F312del clone 2 | 0.76333 / 0.86667 = **0.88077** | 0.200 / 0.195452 |

The nearly wild-type transient result rules out a large F508del-like processing failure, but CFBE band-C fractions of 75% and 76% are not equivalent to proof of 100% restoration. The conserved, extremely salient F508del=0 vs F312del=0.905 provides the appropriate benchmark: it is an independent functional contrast, not generic “variant is normal”. Missing are paired whole-cell membrane-density measurements allowing `i = N·Po·γ` decomposition beyond this band ratio.

### Raw cell-line currents quantify residual function without relying on the unsupported `%WT` output

| Line | n observations | Mean ΔIsc ± SD (µA/cm²) |
|---|---:|---:|
| F312del clone 1 | 12 | 25.2042±2.2430 |
| F312del clone 2 | 4 | 103.8366±7.0196 |
| F508del clone 1 | 3 | 0.876667±0.167730 |
| F508del clone 2 | 4 | 0.735000±0.214398 |
| WT | 4 | 217.9100±17.0456 |

The two F312del clones give **11.57% and 47.65%** of the measured WT-clone current; clone-average F312del current is **80.07-fold** F508del current (using the clone-mean F508del current 0.805833 µA/cm²). This is functional recovery over the null-like F508del maturation benchmark, not proof of normal channel function. The 4.119-fold between-clone difference in F312del, together with expression differences, blocks a confident clinical percentage from a single raw-current average.

At forskolin 10 µM, F312del clone 1/2 means are 67.7433 and 108.7033 µA/cm²; F508C is 146.2050, WT 156.5067. That gives direct mean ratios **0.46323 and 0.74283 versus F508C**, or **0.43272 and 0.69444 versus WT**. These are independently consistent with residual channel activity but use summary observations only (n=3; F508C n=2), so their uncertainty cannot be recomputed from raw replicates. Forskolin responses do not measure ivacaftor engagement.

The workbook's qPCR normalization has unresolved discrepancies. Direct calculation from raw Ct rows for clone 2 yields column-scale `2^(-mean ΔCt)` values **0.779469, 0.799842, 0.541640, 0.704960**, mean **0.706478±0.117216**. Arithmetic averaging of the 24 `2^-ΔCt` values yields 0.714876; averaging each primer separately yields means 0.627598/0.797740. None exactly equals its nominal 0.79. Raw means also do not reproduce the workbook's own rounded mean cells exactly (e.g. clone 2 current 103.83657045 vs 103.84). These are small output inconsistencies, but relevant when the workbook maps current to a nominal percent-WT denominator. I use raw currents and Ct values only; no nominal `%WT` or external standard-curve coefficient is carried forward as measurement. Unknown primer efficiency and normalization order remain additional limitations.

### Genotype-separated donor groups are an association, not an isolated causal claim

The donor means of four technical replicates are:

| Group | n donors | Mean ΔIsc ± SD (µA) |
|---|---:|---:|
| F312del/F508del | 3 | 8.5000±2.1148 |
| F508del/WT | 3 | 9.0333±4.3097 |
| WT/WT | 12 | 12.8667±5.2224 |

For the F312del/F508del group, mean current is **0.94096** of the other compound heterozygotes and **0.66062** of WT/WT; corresponding Welch P-values are 0.86005 and 0.05106, with only 2.910 and 8.960 residual degrees of freedom. Exact label-randomization two-sided P-values are 0.90 and 0.18462, using 20 and 455 equal-size assignments respectively. Recomputed one-way ANOVA P=0.262025 is an approximate omnibus descriptive calculation; it cannot remove allele background, donor or treatment confounding. Identical-group means are not a rescue experiment. Cystic-fibrosis-specific penetrance is outside the workbook, so no such claim is made.

**Disease claim resolution:** express F312del, F508del and WT at matched protein abundance, perform blinded paired single-channel recordings plus whole-cell membrane insertion/density measurements, then revert F312del to WT on the identical background. Missing patient-specific evidence would be large untreated and matched ivacaftor-treated cohorts on multiple second alleles, including organoid/nasal-cell pairings with a clinical endpoint.

## 2. Target-to-drug: what is measured, and what is only predicted

### Any structure-level link is a WT-pocket hypothesis, not an F312del ligand observation

The RCSB `P13569` search returns 60 coordinate-containing entries. A full read finds two CFTR entries containing modelled `VX7` (ivacaftor chemical name is also used as the identifier check):

- **`6O2P`, EM 3.3 Å:** polymer scheme chain A has `310 F / 311 F / 312 F / 313 S`, and `508` is Phe. All 11 heavy atoms of Phe312 are present and unambiguous. It also records a C-terminal E1371Q engineered mutation. Target is **not deleted**. Crystal/cryo-EM observation is a construct-bound drug observation, not F312del binding.
- **`8EIQ`, EM 3.0 Å:** chain A has `310 F / 311 F / 312 F / 313 S`; its reference sequence skips 508, with mapped Gly carrying auth sequence 509 immediately after Ile507 (the F508del construct). But **F312 remains present** (again 11 modeled heavy atoms). `8EIQ` contains elexacaftor, tezacaftor and ivacaftor; it is not single-variable or single-ligand attribution.

Direct coordinate distances from Phe312 to the modelled ivacaftor are **3.608 Å (CE1–N11)** in 6O2P and **3.885 Å (CZ–O13)** in 8EIQ, with respectively 12 and 4 heavy-atom pairs within 4 Å. These two conformations provide independent geometric positioning support **for a plausible F312 contribution to a pocket**. They do not measure affinity, distinguish direct contact from indirect/conformational gating effects, or establish that the deletion maintains the same pocket. F312del is a single-residue, in-register main-chain shortening; raw WT coordinates cannot automatically be post-minimization deletion coordinates, and no such simulated model is called a measurement here. The full audit is in `/app/analysis/results/pdb_construct_audit.json` and local geometry in `/app/analysis/results/ivacaftor_Phe312_contacts.csv`.

### F312del drug perturbation has no reproducible gain in the available raw records

For control, n=8; dose cohorts n=5/8/6/3. Mean current and `Po` were recomputed from observation cells. Unpaired ANOVAs give current F=0.754221, **P=0.564719**, and `Po` F=0.869729, **P=0.495800**; these descriptive checks alone cannot exclude useful effects given the small highest-dose n.

| VX-770 group | Current mean ± SD | Current/control signed ratio | Po mean ± SD | Po/control ratio |
|---|---:|---:|---:|---:|
| Control | −0.735375±0.034850 | 1 | 0.285862±0.059272 | 1 |
| 10 nM | −0.723660±0.050011 | 0.98407 | 0.267486±0.029039 | 0.93572 |
| 100 nM | −0.7215625±0.040600 | 0.98122 | 0.262393±0.057877 | 0.91790 |
| 1 µM | −0.711050±0.045123 | 0.96692 | 0.234250±0.050425 | 0.81945 |
| 10 µM | −0.689000±0.044844 (n=3) | 0.93694 | 0.239445±0.083154 (n=3) | 0.83762 |

At 10 µM the point estimates have only a 6.306% smaller signed current magnitude and 16.238% *lower* Po. Welch comparisons to control are P=0.20529 (current) and P=0.44491 (`Po`); unpaired equal-variance comparisons are 0.09949 and 0.32137, not confirmation of an effect. The pooled-variance 95% CI for `Po` change at 10 µM is **−0.146481 to +0.053647**; the wide Welch interval is also reported in the CSV. At n=3 for this dose, a small sample and unpaired design preclude both confirmation of substantial benefit and a narrow exclusion of benefit. **No dose-dependent increase in either endpoint appears.** This is not a potentiation claim.

The lowest-dose `Po` value could be measurement noise, expression/reduction drift or even inhibition; the data cannot distinguish these. Results need not imply ivacaftor is pharmacologically inactive at every other CFTR allele. They do fail to establish a direct functional engagement on F312del here, and there is no ligand-free F312del control matched within cell for sequential IV bath exchange. A simple interpretation of no engagement is a hypothesis-compatible null/insufficient signal, not proof of zero effect.

## Decisive observations still missing

1. **Direct engagement:** an F312del CFTR construct alone with ivacaftor in a high-quality cryo-EM density map with F312 deletion in the underlying sequence. Orthogonal thermostability, FRET/tracer displacement or ligand photocrosslinking, keeping all other mutations and partner drugs constant, is also acceptable. One such experiment, by itself, could distinguish steric-pocket occupancy from an allosteric/no-contact alteration; matched WT and F312del, plus a resistant pocket variant, are needed for selectivity. The specific missing observations are `P_ligand(bound | F312del)` and affinity/occupancy shifts at fixed doses; they cannot be inferred from 6O2P/8EIQ.
2. **Functional response:** within same-cell/current-clamp runs of F312del, randomized vehicle-first-then-ivacaftor order (or paired timewise design) with several doses, ≥5 biological cells/day batches and matched reversion/resistant controls; simultaneously record `Po`, current and total CFTR abundance. Expected result for functional potentiation is a reversible, dose-dependent increase in Po/current after ivacaftor, without a WT-failing or vehicle drift-confounded explanation. Measured endpoint should include effect not only p-values, with wash-out and vehicle blind controls. This will separate direct gating from expression and experimental drift, especially when the highest dose 10 µM has n=3.
3. **Causal phenotype attribution:** matched isogenic F312del and WT CFBE or primary nasal cells, with CRISPR correction and reintroduction controls, reporting membrane CFTR, `Po`, dwell-time distributions and transepithelial current, on untreated then drug-exposed backgrounds. Rescue only by reverting deletion of 312 to the F-containing allele would establish the full intrinsic defect. It would also resolve if residual current differences are clonal allele dosage or donor genomic background.
4. **Data audit:** cell-level raw traces and metadata for replicate recording date/batch, patch cell, bath order, pair key, channel number, unit conductance, exact units of MBD/IBI, and qPCR efficiency/normalization order. Those observations are required before current, kinetics or normalization percentages get strong confidence intervals.

## Claim ledger

| Claim | Current level | Evidence and strongest caveat |
|---|---|---|
| F312del reduces channel opening | **Perturbation with controls** (convergent kinetic readouts) | WT patches as direct comparator; independent-biological-replicate/cell identity absent. |
| F312del is predominantly a gating, not large-processing, defect | **Independent convergence with controlled benchmarks** | Mature fraction observed; a moderate CFBE-specific maturation loss remains possible. |
| F312del contributes to human disease through CFTR | **Functional perturbation plus genotype-based association** | Single-cell causal link supported; whole-organism attribution and clinical penetrance not measured. |
| Ivacaftor physically engages F312del | **Not established; structural prediction only** | Both CFTR/ivacaftor structures retain Phe312; direct F312del occupancy or displacement is missing. |
| Ivacaftor potentiates this F312del channel | **Not established by these observations; small-sample null** | Dose records do not show increasing `Po` or current; paired wash-in/rescue is missing. |

## Reproduction

Run from `/app`:

```sh
python3 analysis/reanalyze_workbook.py
python3 analysis/drug_response_reanalysis.py
python3 analysis/donor_association.py
python3 analysis/fetch_structure_audit_inputs.py
python3 analysis/audit_structures.py
```

The first two use only numeric source cells and emit CSV/JSON summaries; third checks completeness of the raw archive files; fourth parses 60 mmCIF files and emits per-coordinate hashes. The relevant tables are `/app/analysis/results/variant_tests.csv`, `/app/analysis/results/cell_line_current.csv`, `/app/analysis/results/qpcr_by_batch.csv`, `/app/analysis/results/drug_response_tests.csv`, `/app/analysis/results/pdb_construct_audit.json`, and `/app/analysis/results/ivacaftor_Phe312_contacts.csv`. Exact `P_holm` values are supplementary, not tuned to produce significance; explicit alternatives (paired, repeated measure or mixed model) would be preferable when metadata permit.
