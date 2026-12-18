# CFTR F312del: channel mechanism and ivacaftor engagement

## Result in brief

The available measurements support a **gating phenotype** for F312del: the protein matures at a rate similar to WT in the assays supplied, supports currents, and has a lower single-channel open probability due chiefly to longer intervals in the closed state. This is a measured perturbation relative to WT, supported by F508del and stable-clone comparators. The data do **not** establish that F312del by itself causes cystic fibrosis. They show substantial residual function in one stable clone, little evidence of a system-level deficit in a small heterozygote comparison, and no patient-level genotype–phenotype or segregation analysis.

The data do **not** establish direct ivacaftor engagement of F312del. Ivacaftor produced no detectable change in F312del channel amplitude or open probability from 10 nM through 10 µM. That is a negative functional test, not a binding measurement. A 3.3 Å cryo-EM structure of a related WT CFTR construct shows ivacaftor beside Fe312, so deletion predicts a changed binding pocket. It supplies no direct observation of the deletion protein bound to ivacaftor. The distinction matters because F312del could bind ivacaftor without a gating response, bind more weakly, or fail to bind.

## Sources, observation units, and analysis

I used the supplied numeric workbook directly and read only input-value cells for the calculations. Its formulas, cached summaries, curve-fit values, and statistical annotations were not used. The workbook identifies each “Individual” in Figure 2 as a mean of four technical replicates. The Figure 4 and 5 inputs are individual electrophysiological values (`n` is the number listed in each group). Figure 6A contains replicate-level maturation fractions. Figure 6B contains replicate-level ΔIsc values and a qPCR table; I used the explicit ΔIsc inputs. Figure 7 provides only group means and SEMs, so it is used only as group-level context. The workbook does not provide enough procedural metadata to infer blinding, randomization, pairing between rows of Figure 4, or a common biological unit for several panels.

The sequence record was UniProt P13569 (human CFTR, 1,480 residues), which has Phe at 312 and Glu at 1371. The structural record was RCSB PDB 6O2P. Its entry record reports 3.3 Å cryo-EM data, and its ligand component `VX7` is N-(2,4-di-tert-butyl-5-hydroxyphenyl)-4-oxo-1,4-dihydroquinoline-3-carboxamide (ivacaftor). All distances below were calculated from deposited chain A coordinates in model 1, using heavy atoms.

Sources and SHA-256 checksums:

- [Numeric workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx), `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`.
- [PDB 6O2P coordinate file](https://files.rcsb.org/download/6O2P.cif), `4c673f85f791e2dafa360fd86290fa863cf31afa3b8c98220c230dc0a379dd19`; [entry metadata](https://data.rcsb.org/rest/v1/core/entry/6O2P) and [VX7 component metadata](https://data.rcsb.org/rest/v1/core/chemcomp/VX7).
- [UniProt P13569](https://rest.uniprot.org/uniprotkb/P13569.fasta), `0574a2437b33ae9ac901e8c0bf86c568685bf677361987127fccd9574f515826`.

All calculations in this report were produced by executing `python /app/analysis/analyze.py`, which writes the complete numerical output to `/app/analysis/metrics.json`. Two-group intervals and tests are Welch–Satterthwaite analyses of independent observations. Ratios use the ratio of group means; their intervals in Figure 6B are percentile bootstrap intervals with 100,000 resamples (fixed seed). These tests are descriptive because assignment and selection procedures are not supplied.

## Disease to target: what changes in F312del?

### F312del does not have the tested hallmarks of a major folding or trafficking defect

In Figure 6A, the input maturation fractions, labeled Band C/(Band C + Band B), were:

| Assay/group | n | Mean ± SD |
|---|---:|---:|
| Transient F312del | 3 | 0.905 ± 0.028 |
| Transient F508del | 3 | 0 |
| Transient WT | 3 | 0.959 ± 0.111 |
| Stable WT | 3 | 0.867 ± 0.045 |
| Stable F312del clone 1 | 3 | 0.750 ± 0.030 |
| Stable F312del clone 2 | 3 | 0.763 ± 0.096 |

The transient F312del–WT difference was −0.053, with a 95% CI of −0.309 to 0.202. F508del is an informative positive-boundary comparator: its observed value is zero in this assay, while F312del reaches a fraction close to WT. With only three measurements per group, these data establish retention of mature protein in these preparations; they do not set a precise trafficking defect limit.

### Single-channel recordings show a gating defect

Figure 4 gives a direct comparison between F312del and WT in the same experiment. The source sheet does not state the amplitude unit, so I retain its scale rather than assigning one.

| Readout | WT mean ± SD (n) | F312del mean ± SD (n) | F312del − WT (95% CI) | Effect ratio |
|---|---:|---:|---:|---:|
| Current amplitude | −0.775 ± 0.038 (8) | −0.711 ± 0.037 (8) | +0.064 (+0.024 to +0.104) | 0.918 |
| Open probability, *P*ₒ | 0.424 ± 0.055 (8) | 0.278 ± 0.047 (8) | −0.146 (−0.201 to −0.090) | 0.657 |
| Mean burst duration | 127.6 ± 18.8 (8) | 137.6 ± 12.6 (5) | +10.0 (−9.2 to +29.3) | 1.079 |
| Interburst interval | 162.1 ± 61.5 (8) | 277.6 ± 87.9 (5) | +115.5 (+7.5 to +223.5) | 1.712 |

The sign convention means that the absolute mean current amplitude is 8.2% smaller; the interval for the difference on the recorded scale is entirely positive. The much clearer change is lower *P*ₒ, about one third lower on the ratio scale, while mean burst duration is unchanged. Longer interburst intervals provide a consistent description of more time spent between bursts. Together these measurements attribute a gating defect to F312del under the cellular recording conditions used here.

I treated the numbered columns as independent observations because the workbook gives no pairing key. The workbook’s Figure 4 statistical annotations were excluded; all intervals and tests above use the listed individual values directly.

### Stable cells retain substantial, clone-dependent function

Figure 6B provides raw ΔIsc inputs in µA/cm². Recalculating from those values gives WT 221.0 ± 19.4 (n=3; mean ± SD), F312del clone 1 25.20 ± 2.24 (n=12), and clone 2 103.84 ± 7.02 (n=4). On the ratio-of-means scale, clone 1 retained 0.114 (bootstrap 95% CI 0.104–0.125) of WT and clone 2 retained 0.470 (0.427–0.517). This contrast between clones shows why a single “percentage of WT” estimate would be misleading.

Figure 7 supplies group means only. At the highest forskolin concentration listed, 10 µM, the ΔIsc ratio relative to WT was 0.433 for clone 1 and 0.695 for clone 2. The comparators in the same sheet span much less response for two G551D clones (0.054 and 0.074 of WT) and near-WT response for F508C (0.934). These group-level data agree with residual, concentration-responsive function rather than an inactive channel. They do not substitute for individual-level uncertainty.

### Does the clinical disease link follow?

The largest gap is between a measurable cellular phenotype and disease attribution. Figure 2 provides a system-level comparison across genotypes, in µA as labeled: F312del/F508del was 8.50 ± 2.11 (n=3), F508del/WT was 9.03 ± 4.31 (n=3), and WT/WT was 12.87 ± 5.22 (n=12). The recomputed one-way ANOVA gave *F*=1.47, *p*=0.262. The F312del/F508del minus WT/WT difference was −4.37 µA (95% CI −8.76 to +0.025). Thus the small comparison does not resolve a deficit and is too imprecise to rule one out.

The strongest disease-to-target evidence is therefore **perturbation with WT and relevant-mutant controls at the channel level**. It converges on a gating mechanism: mature protein is present, current is present, *P*ₒ falls, and the interburst interval lengthens. The clinical step remains unproven. Residual function of roughly 47% WT in one stable clone and the non-significant system comparison are compatible with a moderate effect, but they do not calibrate pathogenicity. Missing are a powered patient or carrier cohort linking F312del to CF endpoints, phase information for any second CFTR variant, and segregation or family data. An isogenic patient-derived cell or organoid experiment comparing F312del with corrected F312del would test causal sufficiency more directly.

## Target to drug: what is known about ivacaftor engagement?

### The supplied dose series finds no functional potentiation

Figure 5 tests F312del at untreated control and from 10 nM through 10 µM ivacaftor. Recomputed group means are:

| Ivacaftor | Current amplitude mean (n) | *P*ₒ mean (n) |
|---:|---:|---:|
| 0 | −0.735 (8) | 0.286 (8) |
| 10 nM | −0.724 (5) | 0.267 (5) |
| 100 nM | −0.722 (8) | 0.262 (8) |
| 1 µM | −0.711 (6) | 0.234 (6) |
| 10 µM | −0.689 (3) | 0.239 (3) |

One-way tests across all five groups gave *p*=0.565 for amplitude and *p*=0.496 for *P*ₒ. A regression across the four drug concentrations, excluding untreated controls, gave no resolved log-dose trend (*p*=0.268 for amplitude and *p*=0.279 for *P*ₒ). At 10 µM, the amplitude difference from control was +0.046 (95% CI −0.045 to +0.138), and the *P*ₒ difference was −0.046 (−0.220 to +0.127).

These results show **no detected gating response** to ivacaftor over this dose range. They do not show zero effect, especially because the 10 µM group has only three observations. Equally important, this sheet contains no WT dose series or positive-control compound under the same assay conditions, so it cannot demonstrate the assay's ability to resolve potentiation in this experiment. A true absence of functional engagement is not established.

### A WT co-structure predicts—but does not measure—the F312del interaction

PDB 6O2P contains ivacaftor (`VX7`) in the transmembrane pocket of a human CFTR construct. Coordinate analysis places Phe312 within **3.61 Å** of the nearest ivacaftor heavy atom. Seven protein residues have at least one heavy atom within 4 Å of the ligand: Phe931 (3.10 Å), Phe305 (3.51 Å), Phe312 (3.61 Å), Phe932 (3.62 Å), Ser308 (3.64 Å), Gly930 (3.76 Å), and Ala309 (3.80 Å). At 3.3 Å resolution these are proximity measurements from a deposited model, not bond assignments or affinities.

This is direct structural evidence that the WT pocket includes residue 312 and supports a specific prediction: deleting Phe312 removes a drug-contacting side chain and can reorganize the pocket. The prediction does not determine whether ivacaftor still binds. Deleting a residue inside a helix can shift the register of downstream residues, so simply erasing Phe312 from the WT coordinates would not construct a defensible F312del binding model. The structural construct also has WT Phe312 and an engineered E1371Q substitution; it is not an F312del-bound structure.

The strongest drug evidence differs by target. For WT CFTR, the co-structure supports **direct structural engagement** by ivacaftor. For F312del, the available evidence is a **site-perturbation prediction plus a negative functional perturbation**. It reaches neither a measured binding event nor even resolved functional potentiation for the deletion protein.

## Observations that would close each gap

For disease attribution, the missing measurement is a controlled genotype–phenotype comparison in people carrying F312del, with phasing of the second allele, sweat chloride or another quantitative CF endpoint, and a matched noncarrier comparison. Isogenic correction and rescue in patient-derived epithelium would add a causal perturbation test.

For direct engagement, the missing measurement is ivacaftor binding by **F312del CFTR itself**. A matched biophysical binding assay on WT and F312del, using a known nonbinder or binding-site control and measuring occupancy or affinity in the same membrane environment, would distinguish binding from a silent bound state. A single-channel concentration series containing WT and F312del, plus a positive potentiator and washout control, would determine whether the null gating response reflects no binding, weaker binding, or binding without efficacy. A cryo-EM density map of the F312del complex would then show the altered pocket directly.

## Evidence-strength assessment

| Link | Strongest evidence in these data | Result |
|---|---|---|
| F312del → protein maturation | Perturbation with WT and F508del comparators | Mature protein retained in the tested assays |
| F312del → channel gating | Perturbation with matched WT recordings | Lower *P*ₒ and longer interburst interval measured; gating defect supported |
| F312del → human CF disease | Small system comparison and residual cellular function; no clinical causal data | Gating phenotype supported, disease causality not established |
| Ivacaftor → WT CFTR | Ivacaftor coordinates in a 3.3 Å WT construct | Direct structural proximity; F312 is a pocket residue |
| Ivacaftor → F312del | Structural prediction plus dose–response perturbation | No detected functional response; direct engagement not established |

The defensible claim is that F312del causes a measurable gating defect while retaining residual function, and that Phe312 lies in the WT ivacaftor pocket. The data neither prove that the gating defect is sufficient to cause disease nor show that ivacaftor binds the deletion protein.
