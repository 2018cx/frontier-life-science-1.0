# CFTR F312del: disease mechanism and ivacaftor engagement

**Access date: 2026-12-14.** All numerical effects below were recalculated from numeric input cells or coordinate files. Workbook formulas, cached means, textual p-values, fitted curve parameters, and `% WT` annotations were not used as evidence of a computation.

## Verdict

1. **Disease → target: supported at the level of a controlled perturbation, but not established as a human disease-causal effect.** In labelled F312del-versus-WT single-channel experiments, F312del reduced open probability (`Po`) by **34.3%** (0.2784 versus 0.4239; Welch 95% CI for the absolute difference −0.2009 to −0.0902) and reduced single-channel current magnitude by **8.2%**. The longer interburst intervals are directionally consistent with impaired opening, although that endpoint is sensitive to multiplicity and variance assumptions. F312del retained substantial mature protein, unlike the F508del processing control. This supports a disease-relevant **gating-plus-current-amplitude phenotype** in the assay. The small donor comparison is inconclusive, and the workbook does not supply isogenic human airway correction experiments or complete construct sequences.

2. **Target → drug: direct ivacaftor engagement of F312del is not established.** Ivacaftor (VX-770) produced no statistically resolved change in F312del current or `Po` from 10 nM through 10 µM. This is a functional result with a no-drug control, not a binding measurement. Two human CFTR structures place ivacaftor within **3.61 Å and 3.89 Å** of residue F312, and both contain the same seven residues within 4 Å of the ligand. Those structures directly localize the drug in **non-F312del** backgrounds; they only predict that the deletion could perturb the pocket. The exact missing observation is either **a quantitative physical binding measurement for purified F312del CFTR** or **an F312del–ivacaftor structure with resolved ligand density**.

| Evidence link | Strongest available method | Strength and limitation |
|---|---|---|
| Donor genotype → CFTR current | Cross-genotype comparison of primary measurements | **Association; inconclusive** with 3 donors in each variant-containing genotype group |
| F312del → channel behavior | Labelled F312del versus WT perturbation, with WT and F508del comparator assays | **Perturbation with controls**; establishes sufficiency in the assay if constructs are otherwise matched, not human causality |
| Ivacaftor → F312del function | Dose comparison against no-drug F312del | **Perturbation with a negative control**; no resolved potentiation and no ivacaftor positive control on that sheet |
| Ivacaftor pocket involving F312 | Direct ligand localization in two coordinate entries | **Direct structural measurement in non-F312del constructs; independent structural convergence**, but only a **prediction** for F312del |
| Ivacaftor binding to F312del | No binding assay or mutant drug-bound structure supplied | **Not measured** |

## Sources and observation units

The primary source was the supplied [JCI Insight measurement workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx), saved as `/app/data/jci.insight.148841.sdd1.xlsx` (SHA-256 `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`). Sequence and coordinate records were [UniProt P13569](https://rest.uniprot.org/uniprotkb/P13569.json), [PDB 6O2P](https://files.rcsb.org/download/6O2P.cif), and [PDB 8EIQ](https://files.rcsb.org/download/8EIQ.cif), with local copies at `/app/data/P13569.json`, `/app/data/6O2P.cif`, and `/app/data/8EIQ.cif`. RCSB construct metadata are in `/app/data/pdb_metadata.json`. The source paper, its landing page and figures, and answer databases were not opened.

| Workbook sheet | Observation unit used in the recalculation | Measurements and explicit units |
|---|---|---|
| Figure 2 | Individual donor; each donor value is already the mean of four technical replicates | Mean ΔIsc, **µA**; n=3 F312del/F508del, n=3 F508del/WT, n=12 WT/WT |
| Figure 4B–E | One recorded unit; the sheet does not identify whether this is a cell or a patch | Current amplitude and MBD/IBI are in **source-sheet units** (physical units are not stated); `Po` is dimensionless. n=8 WT and n=8 F312del for amplitude and `Po`; n=8 WT and n=5 F312del for MBD and IBI |
| Figure 5B–C | One recorded unit in each dose group; no pair identifiers across doses | Current amplitude in source-sheet units and dimensionless `Po`; n=8 control, n=5 at 10 nM, n=8 at 100 nM, n=6 at 1 µM, n=3 at 10 µM |
| Figure 6A | One independent transfection in HEK293 or one sample per stable CFBE line | Band C/(Band C+Band B), normalized to Na+/K+ ATPase; n=3 per construct or clone |
| Figure 6B | qPCR: four biological samples, each with three technical Ct rows; Isc: separate measurements by clone | Ct normalized to HPRT1; Isc in **µA/cm²** |
| PDB/UniProt | Sequence residues and coordinate atoms | Sequence positions; minimum heavy-atom distances in **Å** |

No pairing was assumed for Figures 4 or 5 because pair identifiers and repeated-measures metadata are absent. Figure 7 contains only group means, SEMs, and n rather than replicates, so its curve and the workbook's EC50 values were not used for inferential claims. The Figure 6B `% WT CFTR function` values were also excluded: their external calibration slope is an annotation, and the underlying calibration observations are absent.

## Disease-to-target evidence

### The donor association does not resolve an effect

The most informative donor comparator is **F312del/F508del versus F508del/WT**, because both carry F508del in trans and therefore contrast the other allele more directly than comparison with WT/WT. These are still different donors, not isogenic controls.

| Genotype | n | Mean ΔIsc ± SD (µA) |
|---|---:|---:|
| F312del/F508del | 3 | 8.50 ± 2.11 |
| F508del/WT | 3 | 9.03 ± 4.31 |
| WT/WT | 12 | 12.87 ± 5.22 |

The F312del/F508del minus F508del/WT difference was **−0.533 µA** (Welch 95% CI −9.510 to 8.443; p=0.860). The three-group ANOVA gave p=0.2620. These data neither demonstrate nor exclude a donor-level effect; the interval for the focused contrast is very wide.

### Controlled single-channel recordings support a functional phenotype

WT is the essential comparator for assigning a change to F312del. The F508del processing control, discussed below, helps distinguish a gating phenotype from the severe maturation defect associated with that comparator. Full construct sequences are not present in the workbook, so “F312del versus WT” relies on the workbook's construct labels.

| Endpoint | WT mean (n) | F312del mean (n) | F312del − WT (95% CI) | Welch p | Holm p across four endpoints |
|---|---:|---:|---:|---:|---:|
| Current amplitude, signed | −0.7752 (8) | −0.7114 (8) | +0.06383 (+0.02374 to +0.10393) | 0.00419 | 0.0126 |
| `Po` | 0.4239 (8) | 0.2784 (8) | −0.14551 (−0.20086 to −0.09016) | 0.0000651 | 0.000261 |
| Mean burst duration (MBD) | 127.57 (8) | 137.61 (5) | +10.04 (−9.17 to +29.26) | 0.274 | 0.274 |
| Interburst interval (IBI) | 162.12 (8) | 277.63 (5) | +115.51 (+7.49 to +223.52) | 0.0395 | 0.0791 |

Current amplitude is negative in these recordings. Thus the positive signed difference means that F312del current is **less negative**: its magnitude is 0.7114/0.7752 = **91.77%** of WT, an **8.23% reduction**. The `Po` ratio is **0.6568** (nonparametric bootstrap 95% CI 0.5736–0.7568), or a **34.32% reduction**. A reduced `Po` is direct evidence of altered gating at the recording condition. The data do not establish a change in conductance, which would require the appropriate current–voltage measurements, nor do they isolate pore conduction from structural effects on the channel.

The IBI result supports longer closed intervals between bursts, but its unadjusted interval is wide and its Holm-adjusted p is 0.0791. It should therefore be treated as **supporting, not definitive**, evidence. MBD showed no resolved difference.

**Workbook discrepancy:** the Figure 4B text says “p = 0.141,” but the eight raw values in each group give a two-sided pooled t-test p=0.00418 and Welch p=0.00419. The result in the table comes from the raw observations, not that label. Other textual labels also differ slightly from recalculation; all reported tests here were executed independently.

![Raw single-channel and ivacaftor measurements](/app/analysis/functional_data.png)

*Figure prepared from the extracted observations. Diamonds are means and error bars are 95% t intervals for the group means; each point is one recorded unit. Panel A shows the disease comparison; panels B–C show the absence of a resolved ivacaftor dose effect on F312del. Error bars in panels B–C are descriptive group intervals, not simultaneous dose comparisons.*

### Processing controls argue against a F508del-like maturation defect

In HEK293 cells, the normalized mature-band fraction was **0.9051 for F312del** and **0.9586 for WT**, a difference of −0.05349 (Dunnett simultaneous 95% CI −0.2079 to +0.1010; adjusted p=0.543). In contrast, **F508del was 0**, versus WT 0.9586 (Dunnett adjusted p=1.10×10⁻⁶), showing that the assay detects a severe processing defect. F312del therefore does not show the F508del-like processing phenotype in this experiment. The wide F312del-versus-WT interval does not prove exact equivalence.

Stable CFBE lines supplied a second cellular context. Mature-band fractions were 0.8667 for WT, 0.7500 for F312del clone 1, and 0.7633 for clone 2. Versus WT, the clone differences were −0.1167 (simultaneous 95% CI −0.2654 to +0.0321; adjusted p=0.112) and −0.1033 (−0.2521 to +0.0454; adjusted p=0.158). Both clones retained substantial mature protein, with no statistically resolved difference from WT. Together with the single-channel result, the processing data make **altered channel activity with retained maturation** the best-supported mechanism in these assays.

The CFBE functional measurements cannot be pooled into a variant effect. Raw Isc means were 103.84 µA/cm² (n=4) for F312del clone 2 and 25.20 µA/cm² (n=12) for clone 1, versus 217.91 µA/cm² (n=4) for WT; their raw WT ratios were 0.477 and 0.116, respectively. Expression differences and incomplete mRNA normalization prevent attribution of those clone ratios to F312del alone.

The qPCR recalculation also limits quantitative expression normalization. Using four biological samples and three technical Ct rows per sample, primer set 5 gave mean `2^−ΔCt` = **0.798** (95% CI 0.620–0.976), while primer set 2 gave **0.628** (0.417–0.838). The workbook's annotated 0.79 is approximately reproduced by exponentiating the **mean ΔCt for primer set 5** (`2^−meanΔCt` = 0.791), rather than by averaging the four replicate values. The primer-dependent estimates and lack of amplification-efficiency controls in the workbook mean that these values should not be treated as absolute mRNA abundance. No WT Ct observations are supplied for a matched per-mRNA functional normalization.

## Target-to-drug evidence

### The functional experiment does not resolve ivacaftor potentiation

The no-drug F312del group is the necessary comparator for drug response. Dunnett comparisons use all four doses against that control and provide simultaneous intervals. No WT or G551D ivacaftor response appears on Figure 5 as a positive-control demonstration of assay responsiveness.

| Ivacaftor | n | Mean current amplitude | Mean `Po` | `Po` change from control (95% simultaneous CI) | Dunnett adjusted p, `Po` |
|---|---:|---:|---:|---:|---:|
| Control | 8 | −0.7354 | 0.2859 | — | — |
| 10 nM | 5 | −0.7237 | 0.2675 | −0.0184 (−0.1022 to +0.0654) | 0.950 |
| 100 nM | 8 | −0.7216 | 0.2624 | −0.0235 (−0.0970 to +0.0500) | 0.837 |
| 1 µM | 6 | −0.7110 | 0.2342 | −0.0516 (−0.1310 to +0.0278) | 0.298 |
| 10 µM | 3 | −0.6899 | 0.2394 | −0.0464 (−0.1459 to +0.0531) | 0.587 |

The global ANOVA p-values were **0.5647 for current amplitude** and **0.4958 for `Po`**. No individual dose comparison was significant. At 10 µM, the current-amplitude change was +0.0464 (simultaneous 95% CI −0.0286 to +0.1214; adjusted p=0.340). Thus the data show **no statistically resolved functional potentiation**, but they are not an equivalence test: the intervals still include modest effects, especially at the smallest high-dose group (n=3). A negative result also cannot distinguish failure to bind from binding that does not enhance `Po` or current under these conditions.

### Structures localize ivacaftor near F312 only in non-F312del backgrounds

UniProt P13569 identifies residue 312 as phenylalanine within transmembrane helix 5 (residues 299–319). Coordinate analysis used all ligand and protein heavy atoms in chain A and calculated the minimum Euclidean distance without generating a mutant model.

| PDB entry | Construct identified from sequence metadata | cryo-EM resolution | Minimum F312–ivacaftor heavy-atom distance | Residues within 4 Å |
|---|---|---:|---:|---|
| 6O2P | Human CFTR **E1371Q**, plus C-terminal `SNSLEVLFQ`; F312 present | 3.3 Å | **3.608 Å** (F312 CE1 to ivacaftor N11) | F305, S308, A309, F312, G930, F931, F932 |
| 8EIQ | Human CFTR **F508del/E1371Q**; F312 present | 3.0 Å | **3.885 Å** (F312 CZ to ivacaftor O13) | The same seven residues |

These are direct structural observations of ivacaftor localized in the pocket of two non-F312del CFTR constructs. Their agreement is structural convergence for the importance of F312 in those backgrounds. At 3.0–3.3 Å resolution, the distances describe atomic model contacts, not bond energies or binding affinities. Neither entry contains the F312 deletion, so **mutant engagement remains a prediction**. A full-text RCSB query for “F312del” returned HTTP 204 (no indexed match) on the access date; this does not exclude unpublished or unindexed evidence.

The functional and structural observations are compatible with a model in which deleting F312 perturbs ivacaftor engagement, but they do not demonstrate that model. Binding without a measured functional effect remains an alternative. A docking score or deletion model would not close this gap.

## What would resolve the remaining uncertainty

**For direct drug engagement:** measure saturation binding of labeled ivacaftor to purified, full-length F312del CFTR, reporting specific `Bmax` and `Kd`, with WT and a binding-site-negative control, protein-quality controls, and matched phosphorylation/nucleotide conditions. Alternatively, an orthogonal binding method (for example ITC, SPR, or MST) or an F312del–ivacaftor cryo-EM map with convincing ligand density and pocket contacts would establish engagement; the structure alone would not quantify affinity. A WT or G551D ivacaftor response in the same functional experiment is additionally needed as a positive control, but would not by itself prove binding to F312del.

**For the human disease mechanism:** use sequence-verified isogenic F312del/WT and F312del-corrected primary human airway epithelia, matched for CFTR expression, with both single-channel recording and short-circuit current. Larger donor studies would need a prospectively specified F312del/F508del-versus-F508del/WT contrast to overcome the present wide confidence interval. These experiments would test whether the controlled channel phenotype translates to disease-relevant native tissue.

## Reproducibility

Run from `/app`:

```sh
python /app/analysis/analyze.py
python /app/analysis/structure_analysis.py
```

The workbook script writes [results.json](/app/analysis/results.json), [recalculated_observations.xlsx](/app/analysis/recalculated_observations.xlsx), and the figure. It uses two-sided Welch tests for the primary F312del–WT comparisons, 95% confidence intervals, Holm adjustment across the four channel endpoints, Dunnett comparisons for dose and processing controls, and 50,000 independent bootstrap resamples (seed 148841) for the `Po` ratio. The structural script writes [structure_results.json](/app/analysis/structure_results.json) and the residue-level [ivacaftor_contacts.csv](/app/analysis/ivacaftor_contacts.csv). Source URLs, coordinate and workbook hashes, and the RCSB query are in [sources.json](/app/analysis/sources.json).
