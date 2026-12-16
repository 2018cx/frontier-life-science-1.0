# CFTR F312del: functional phenotype and ivacaftor engagement

## Conclusions and evidence strength

**Disease to target.** F312del has a directly measured, partial loss-of-function channel phenotype in the supplied experimental systems. Channels open less often, individual currents are modestly smaller, and two stably edited clones retain substantial forskolin-activated chloride current. Maturation remains close to WT whereas the F508del positive control loses maturation. This supports a gating/current defect sufficient to make CFTR dysfunction biologically plausible. The strongest inference is a **perturbation with controls in engineered cells and single-channel recordings**. It is not causal evidence that F312del causes cystic fibrosis in people: the workbook supplies no patient genotypes, clinical phenotype, segregation, or sweat/electrophysiology measurements.

**Target to drug.** The available data do **not establish direct ivacaftor engagement of F312del**, nor do they establish that binding is absent. A wild-type CFTR/ivacaftor structure directly places Phe312 in the ligand contact shell. That is a **direct structural measurement of a contact in the wild-type protein**, followed by a **prediction** that deleting Phe312 disrupts the site. The functional concentration series finds no acute potentiation of F312del, but it has no ivacaftor-responsive positive control in the same assay. A missing binding or occupancy measurement against F312del prevents converting either observation into a claim about the mutant's drug engagement.

| Link | Strongest available evidence | Evidence level | Limit on the conclusion |
|---|---|---|---|
| CFTR → F312del channel dysfunction | WT-versus-F312del single-channel and engineered-cell measurements | Direct perturbation with controls | Reaches cellular channel dysfunction, not causal human disease |
| WT Phe312 → ivacaftor pocket | Deposited ligand and atom coordinates in 6O2P | Direct structural contact in WT | Does not contain or measure F312del |
| F312del ↔ ivacaftor | Acute functional concentration series | Null perturbation result without a responsive positive control | Does not measure binding or exclude engagement |

## Sources, units, and statistical conventions

The numerical source is the [measurement workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx) (`workbook.xlsx`, SHA-256 `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`). I read the per-observation cells and ignored stored formulas, summary cells, fitted parameters, and statistical annotations. For the final tests I used unpaired, two-sided Welch *t* tests because the workbook does not identify columns as matched observations. I also enumerated all assignments for exact two-sided randomization tests; this does not assume equal variances. Confidence intervals are Welch intervals. A mean is the observation unit only where the workbook supplies only means.

The structural source is [PDB 6O2P](https://www.rcsb.org/structure/6O2P), a 3.3 Å coordinate model that maps to UniProt P13569 and contains ivacaftor (chemical component `VX7`). Its CFTR chain is wild type at position 312 and has an engineered E1371Q substitution elsewhere. UniProt P13569 has Phe at position 312. Distances below are the minimum heavy-atom distance between the deposited coordinates; they are geometric observations, not binding energies.

All calculations are reproduced in [analyze.py](../analysis/analyze.py), with machine-readable output in [results.json](../analysis/results.json). The workbook and coordinate hashes and retrieval commands are in [README.md](../analysis/README.md).

## Disease to target

### Direct channel phenotype

In the single-channel rows, F312del and WT have the same nominal sample size (8 each) for current and open probability, but only 5 and 8 observations for burst metrics.

| Measurement | F312del, mean (SD) | WT, mean (SD) | F312del − WT (95% CI) | Welch *p*; exact permutation *p* |
|---|---:|---:|---:|---:|
| Open probability | 0.278 (0.047), *n*=8 | 0.424 (0.055), *n*=8 | −0.146 (−0.201 to −0.090) | 0.000065; 0.00031 |
| Current amplitude | −0.711 (0.037), *n*=8 | −0.775 (0.038), *n*=8 | +0.064 (+0.024 to +0.104) | 0.0042; 0.0057 |
| Mean burst duration (MBD) | 137.6 (12.6), *n*=5 | 127.6 (18.8), *n*=8 | +10.0 (−9.2 to +29.3) | 0.274; 0.312 |
| Interburst interval (IBI) | 277.6 (87.9), *n*=5 | 162.1 (61.5), *n*=8 | +115.5 (+7.5 to +223.5) | 0.040; 0.017 |

Open probability is 34% lower in F312del. Because current is negative under the recording convention, the positive difference means that F312del current has 8% smaller magnitude; expressed as magnitudes, the ratio is 0.711/0.775 = 0.918. MBD is similar, while IBI is 1.71-fold longer, although its wide interval and small F312del sample make that kinetic component less precise. The direct measurement therefore supports reduced opening rather than a loss of functional channels. The current-amplitude result is weaker in magnitude than the open-probability result but is significant under both the Welch and enumeration tests. The workbook's stored annotation calls current amplitude nonsignificant; that annotation is not reproduced by the free values under a standard unpaired test.

### Cell-level response and maturation

The cell measurements show that residual function is not merely an unusual patch state. At 10 µM forskolin, the fine observation level in the workbook is a reported mean ΔIsc (µA/cm²), with *n*=3 for each group except F508C (*n*=2). I recalculated the response relative to WT at the same concentration:

| Construct | ΔIsc at 10 µM | Fraction of WT response |
|---|---:|---:|
| WT | 156.51 | 1.00 |
| F508C, near-WT-response comparator | 146.21 | 0.934 |
| F312del clone 1 | 67.74 | 0.433 |
| F312del clone 2 | 108.70 | 0.695 |
| G551D clone 4 | 8.43 | 0.054 |
| G551D clone 5 | 11.54 | 0.074 |

WT and F508C provide functional benchmarks; the two G551D clones provide a low-response comparison. Both F312del clones respond strongly to forskolin (169-fold and 75-fold over their 0.005 µM values), while the two clones differ substantially. A single-number effect would hide that clone variability. Because only group means and SEMs are supplied, I do not assign a new between-construct test from them.

Mature-to-total CFTR ratios independently argue against a major maturation defect. In transient HEK293 measurements, F312del is 0.905, WT 0.959, and F508del 0.000 (*n*=3 per group). In stable CFBE measurements, F312del clones are 0.750 and 0.763 versus WT 0.867 (*n*=3). Thus F508del controllably detects severe maturation loss in one system, while F312del remains near WT. The stable-clone estimates are imprecise with *n*=3 and clone 1 gives a nominal Welch *p*=0.026 (exact permutation *p*=0.10), so I treat maturation as preserved descriptively rather than prove equivalence.

Taken together, the evidence reaches a directly measured partial channel defect: lower open probability, a small current-amplitude reduction, and reduced but retained cAMP-stimulated current with preserved maturation. It does not resolve why the two stable clones differ, and it cannot separate an intrinsic F312del effect from clonal context in those cell measurements. The direct WT-versus-variant single-channel comparison is the clearest causal perturbation in the experimental system. The workbook does not document whether all single-channel and drug-series rows came from independent transfections, cells, or recordings, so the nominal *n* values and their *p* values depend on an independence assumption that cannot be audited from these files. Attribution of human cystic fibrosis requires observations absent here: individuals carrying F312del with disease-relevant clinical measurements, transmission or segregation data, and evaluation of other CFTR variants in trans.

## Target to drug

### Structural observation applies to wild-type Phe312

In 6O2P, Phe312 has a deposited heavy-atom contact of 3.61 Å with ivacaftor: Phe312 CE1 to ligand N11. Nine other residues also have a heavy atom within 5.0 Å of the drug. Thus ivacaftor is modeled in a pocket that includes Phe312; this is stronger than sequence-based pocket prediction in the wild-type protein. It is still not a structure of F312del. Deleting a residue removes its contacts and can rearrange neighboring residues, so the mutant contact network, ligand pose, occupancy, or affinity cannot be obtained from this coordinate model. A full-text RCSB record search for `F312del` returned no entries; that negative record search delimits the available structural record but does not prove that experimental structure or binding data have never been generated.

### Functional concentration series is a null without a positive control

F312del was exposed to control buffer and 10 nM, 100 nM, 1 µM, or 10 µM VX-770/ivacaftor. The row counts are 8, 5, 8, 6, and 3 respectively. Across all five groups, open probability has mean 0.286, 0.267, 0.262, 0.234, and 0.239 (global *p*=0.496); current amplitude changes from −0.735 to −0.689 (global *p*=0.565). The 10 µM minus control open-probability contrast is −0.046 (95% CI −0.220 to +0.127). The current contrast has an interval that also crosses zero. There is no reproducible increase in either endpoint.

This constrains the claim about acute functional potentiation under these recorded conditions. It does not measure ligand binding. Moreover, the series contains no WT, G551D, or other channel known to respond to ivacaftor in the same assay, so a negative result cannot establish assay sensitivity. Binding without acute potentiation would also produce this pattern. A positive-control arm is therefore required before this null can count as evidence against engagement.

The observations resolve two different questions: the 6O2P coordinates establish that wild-type Phe312 contributes to the ivacaftor contact shell, while the F312del concentration series shows no detectable acute functional potentiation. They do not independently converge on a direct F312del/ivacaftor interaction. To establish engagement, the missing primary observation is a ligand-binding, occupancy, affinity, or kinetic measurement made with F312del protein (for example, a qualified biophysical binding assay or labeling assay), or a co-structure of F312del with ivacaftor. Repeating the functional series with a known ivacaftor-responsive CFTR control would determine whether the endpoint can detect engagement. Until one of those direct observations exists, ivacaftor engagement of F312del remains untested rather than established or excluded.
