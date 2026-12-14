# CFTR F312del mechanism and ivacaftor engagement

## Bottom line

| Link | Strongest evidence available | Evidence level | Judgment |
|---|---|---|---|
| Disease → target | WT versus F312del single-channel recordings, supported by genotype-group and clone current measurements and Band C maturation assays | **Perturbation with controls**, with **independent convergence** for a channel phenotype | F312del has a reproducible channel-gating phenotype in the recombinant assay: lower open probability, lower unitary current amplitude, and longer interburst intervals. The data support a disease-relevant CFTR channel phenotype, but not a complete causal chain from the variant to human disease. |
| Target → drug | VX-770 (ivacaftor) dose series in F312del-CFTR, plus a WT-like CFTR–ivacaftor structure used for residue mapping | **Perturbation with controls with a null functional result**; **structural prediction** for F312del; **direct measurement only for WT-like CFTR** | Direct ivacaftor engagement of F312del is **not established**. The functional data show no acute potentiation, and no F312del–ivacaftor binding or occupancy measurement is present. A null functional response does not prove absent binding. |

The key distinction is that the F312del channel defect is measured in the variant construct, whereas the ligand-bound structure is not F312del. The latter cannot be promoted to variant-specific engagement evidence.

## Sources, observation units, and comparators

The numeric source is the supplied [measurement workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx), saved as `/app/data/jci.insight.148841.sdd1.xlsx`. Sequence and coordinate sources are UniProt `P13569` (`/app/data/P13569.json`) and PDB `6O2P` (`/app/data/6O2P.pdb`, `/app/data/6O2P.cif`). No paper text, landing page, figure, answer database, or benchmark source was used.

| Workbook sheet and raw cells | Observation unit | Constructs/comparator | Why this comparator matters |
|---|---|---|---|
| Figure 2: `B7:B9`, `D7:D9`, `F7:F18` | 3 F312del/F508del individuals, 3 F508del/WT individuals, 12 WT/WT individuals; each value is already the mean of 4 technical replicates | F312del/F508del vs F508del/WT vs WT/WT | F508del/WT is the key allele-substitution comparator: both non-WT groups carry F508del, while the other allele is F312del or WT. WT/WT supplies the upper reference. |
| Figure 4: `B6:I7`, `B15:I16`, `B24:I25`, `B33:I34` | Numbered single-channel recordings; WT n=8 throughout, F312del n=8 for amplitude/Po and n=5 for burst duration/interburst interval | F312del vs WT in the same recombinant patch-clamp context | This is the most direct variant-versus-WT channel comparison. Blank F312del cells were not imputed. |
| Figure 5: `B6:I10`, `B18:I22` | Independent recordings at vehicle, 10 nM, 100 nM, 1 µM, and 10 µM VX-770; n=8, 5, 8, 6, 3 | Within-F312del dose response with vehicle control | Tests acute drug perturbation of the variant channel. A WT or G551D ivacaftor positive control is absent. |
| Figure 6A: `B6:D8`, `B21:D23` | Three measurements per construct; stable CFBE comparison contains one family | F312del, F508del, WT; two F312del clones | F508del is a severe maturation-loss control; WT tests whether F312del is maturation-equivalent. The two stable clones are not independent families. |
| Figure 6B: `C57:C68`, `C70:C73`, `C75:C77`, `C79:C82`, `C84:C87` | ΔIsc observations: F312del clone 1 n=12, clone 2 n=4; F508del clones n=3 and 4; WT clone n=4 | F312del clones vs F508del clones and WT clone | Demonstrates residual whole-cell current and its magnitude relative to a severe loss-of-function control. The WT clone is not documented as a same-plate paired control, so ratios are descriptive. |
| Figure 6B: `B4:E12` | Four qPCR sample columns, each with technical triplicates for CFTR2, CFTR5, and HPRT1 | F312del clone 2 only | Recalculation can estimate expression relative to HPRT1, but raw WT Ct values are absent, so ΔΔCt normalization to WT cannot be rebuilt. |
| Figure 7: `A6:A11` and mean/SEM/n blocks `B6:S11` | Six forskolin concentrations; group means, SEMs, and n=3 per point (F508C n=2), without individual values | F312del clones, WT, G551D clones, F508C | Tests residual forskolin-responsive current. Fits are necessarily to summary means, not raw replicates. |
| PDB `6O2P`, chain A, ligand `VX7` at residue 1512 | One 3.3 Å electron-microscopy coordinate model | WT-like CFTR with engineered Q1371 and a C-terminal expression tag | Provides direct WT-like ligand-bound structural context and maps F312 relative to ivacaftor. It is not an F312del structure. |

UniProt `P13569` is 1480 residues and encodes phenylalanine at position 312. Residue 312 lies in transmembrane helix 5 (299–319) and at the end of the annotated 278–312 helix. Thus the variant is in a channel transmembrane segment, not in a solubility tag.

## Analysis and audit choices

All reported effects were recalculated by `/app/analysis/analyze.py`. The script reads numeric raw cells with formulas disabled; it does not use workbook summary formulas, cached formula outputs, precomputed EC50 rows, or annotation p-values as evidence.

- Continuous summaries are mean, sample SD, and t-based 95% confidence interval.
- Two-group comparisons use two-sided Welch tests and Welch confidence intervals; Hedges g is reported for the single-channel endpoints. Pooled-variance Student p-values are retained only as a sensitivity analysis.
- The four Figure 4 endpoints are corrected by Benjamini–Hochberg false-discovery rate. The two stable-clone maturation comparisons are similarly corrected.
- Multi-dose current/Po comparisons use Welch ANOVA. No imputation was performed for missing recordings.
- Figure 7 was refit with a four-parameter logistic model. The primary descriptive fit is unweighted; SEM-weighted fits are a sensitivity analysis. Only two residual degrees of freedom remain, so these fits cannot substitute for raw-replicate inference.
- Structure distances are Euclidean heavy-atom distances in the deposited `6O2P` model. A 5 Å heavy-atom cutoff defines the listed pocket-contact set.

One audit discrepancy matters: the annotation in `Source Data for Figure 4!U6` gives p=0.141 for current amplitude, but the listed raw values `B6:I7` give Welch p=0.00419 and pooled-variance p=0.00418. The report uses the raw-cell recalculation and does not use `U6` as evidence.

## Link 1: F312del to a disease-relevant channel phenotype

### Direct single-channel perturbation

Current amplitude is reported as the absolute value of the negative recorded currents. Po is dimensionless. The workbook does not state units for amplitude, mean burst duration, or interburst interval, so those values remain in workbook units.

| Endpoint | WT mean ± SD | F312del mean ± SD | F312del − WT (95% CI) | Relative change | Welch p | BH q | Hedges g |
|---|---:|---:|---:|---:|---:|---:|---:|
| Current amplitude | 0.7752 ± 0.0382 (n=8) | 0.7114 ± 0.0366 (n=8) | −0.0638 [−0.1039, −0.0237] | −8.2% | 0.00419 | 0.00839 | −1.61 |
| Open probability | 0.4239 ± 0.0552 (n=8) | 0.2784 ± 0.0475 (n=8) | −0.1455 [−0.2009, −0.0902] | −34.3% | 6.51×10⁻⁵ | 0.000261 | −2.67 |
| Mean burst duration | 127.57 ± 18.77 (n=8) | 137.61 ± 12.64 (n=5) | +10.04 [−9.17, +29.26] | +7.9% | 0.274 | 0.274 | +0.56 |
| Interburst interval | 162.12 ± 61.47 (n=8) | 277.63 ± 87.92 (n=5) | +115.51 [+7.49, +223.52] | +71.2% | 0.0395 | 0.0527 | +1.49 |

The central finding is a large reduction in open probability, accompanied by lower unitary current amplitude and longer intervals between bursts. Mean burst duration is not clearly changed. This is a **gating defect with reduced open probability**, not merely an association. The interburst-interval result is nominally significant but just misses BH q<0.05 under the prespecified Welch analysis; the pooled-variance sensitivity p=0.0171 would be significant, so the conclusion does not depend on that endpoint. The open-probability and amplitude results remain strong under either variance model.

This experiment is a controlled recombinant perturbation and supports attribution of the channel phenotype to the F312del construct. It does not by itself establish the phenotype in an isogenic patient background or prove clinical disease causation.

### Maturation and expression context

The transient HEK293 Band C/(Band B+Band C) ratio, normalized to Na⁺/K⁺-ATPase, was 0.9051 ± 0.0283 for F312del and 0.9586 ± 0.1109 for WT (n=3 each). The difference was −0.0535 (95% CI −0.3088 to +0.2018; Welch p=0.495). F508del was 0 in all three measurements. This is not evidence of a severe F312del maturation defect, but the small sample and wide interval do not prove equivalence.

In stable CFBE cells, WT was 0.8667 ± 0.0451. F312del clone 1 was 0.7500 ± 0.0300, difference −0.1167 (95% CI −0.2088 to −0.0245; nominal p=0.0259), while clone 2 was 0.7633 ± 0.0961, difference −0.1033 (95% CI −0.3047 to +0.0981; p=0.195). Across the two clone comparisons, BH q=0.0519 for clone 1 and q=0.195 for clone 2. Because both clones come from one family, these results suggest possible clone-dependent maturation variation but cannot support a general claim of maturation loss.

For F312del clone 2, recalculation from raw Ct values gave CFTR/HPRT1 relative expression of 0.7977 (95% CI 0.6195–0.9760; n=4) for CFTR5 and 0.6276 (0.4167–0.8385; n=4) for CFTR2, using 2^−ΔCt after averaging each technical triplicate. The amplicons differ, and no raw WT calibrator is supplied. These data show detectable transcript but cannot establish whether F312del mRNA is reduced relative to WT.

### Residual current in cells and genotype groups

Raw ΔIsc values in Figure 6B give:

| Construct | Mean ΔIsc ± SD | n | Descriptive ratio to WT clone |
|---|---:|---:|---:|
| WT clone 1 | 217.91 ± 17.05 µA/cm² | 4 | 1.000 |
| F312del clone 1 | 25.20 ± 2.24 µA/cm² | 12 | 0.116 |
| F312del clone 2 | 103.84 ± 7.02 µA/cm² | 4 | 0.477 |
| F508del clone 1 | 0.877 ± 0.168 µA/cm² | 3 | 0.0040 |
| F508del clone 2 | 0.735 ± 0.214 µA/cm² | 4 | 0.0034 |

The F312del clones therefore retain substantial residual current relative to the nearly silent F508del clones, although clone 1 and clone 2 differ markedly. These ratios are not expression-normalized or documented as same-plate comparisons and are used only as descriptive functional evidence.

Independent four-parameter logistic refits to the Figure 7 summary series give:

| Construct | Fitted top ΔIsc | Fitted EC50 (µM) | R² |
|---|---:|---:|---:|
| F312del clone 1 | 67.64 | 0.373 | 0.99989 |
| F312del clone 2 | 107.21 | 0.404 | 0.99937 |
| WT | 157.68 | 0.212 | 0.99953 |
| G551D clone 4 | 9.50 | 1.564 | 0.99766 |
| G551D clone 5 | 14.53 | 2.037 | 0.99687 |
| F508C | 142.87 | 0.375 | 0.99878 |

Thus F312del clones have residual forskolin-responsive current with a higher fitted EC50 than WT. The qualitative pattern persists under SEM weighting: EC50=0.378 and 0.481 µM for the two F312del clones versus 0.257 µM for WT. Since only means/SEM/n are available, these are descriptive dose-response estimates rather than raw-replicate measurements.

The Figure 2 genotype-group currents were 8.50 ± 2.11 µA for F312del/F508del (n=3), 9.03 ± 4.31 µA for F508del/WT (n=3), and 12.87 ± 5.22 µA for WT/WT (n=12). F312del/F508del was 66.1% of the WT/WT mean. Importantly, F312del/F508del did not differ detectably from F508del/WT: difference −0.533 µA (95% CI −9.510 to +8.443; Welch p=0.860). The three-group Welch ANOVA gave p=0.193. This supports residual ΔIsc but provides weak allele-specific attribution, especially with only three individuals in each non-WT group and no CFTR-inhibitor or isogenic control in that sheet.

### Link 1 strength and missing observation

**Supported claim:** The recombinant data support a F312del-attributable, disease-relevant CFTR channel phenotype, most directly a reduction in open probability with altered gating kinetics and reduced unitary current. Residual cellular current and detectable Band C argue against complete absence of CFTR protein; detectable mRNA shows that transcript is present. Preserved or only modestly altered Band C maturation argues against F508del-like severe maturation loss.

**Strength:** perturbation with controls for the molecular phenotype; independent convergence between single-channel and cellular-current assays for a disease-relevant channel phenotype, with maturation assays arguing against severe biogenesis loss. It is not yet a causal demonstration in human disease.

**Missing observation for causal disease attribution:** an isogenic cellular pair differing only at CFTR residue 312, with WT rescue and inhibitor-sensitive, allele-specific CFTR current in a disease-relevant epithelial background. Multiple unrelated patients/families and clinical correlation would additionally be needed to connect the channel defect to disease severity.

## Link 2: F312del to direct ivacaftor engagement

### F312del-specific drug perturbation

The VX-770 series measured F312del single-channel amplitude and Po at increasing concentrations:

| VX-770 | n | Mean absolute current amplitude | Mean Po |
|---|---:|---:|---:|
| Vehicle | 8 | 0.7354 | 0.2859 |
| 10 nM | 5 | 0.7237 | 0.2675 |
| 100 nM | 8 | 0.7216 | 0.2624 |
| 1 µM | 6 | 0.7111 | 0.2342 |
| 10 µM | 3 | 0.6890 | 0.2394 |

There was no overall dose effect by Welch ANOVA for amplitude (p=0.643) or Po (p=0.600). At 10 µM, amplitude was 0.937 of vehicle (difference −0.0464; 95% CI −0.1382 to +0.0455; p=0.205), and Po was 0.838 of vehicle (difference −0.0464; 95% CI −0.2199 to +0.1270; p=0.445). Thus the experiment provides **no evidence of acute potentiation**; the point estimates are lower rather than higher. However, the top dose has only three recordings, the confidence intervals are wide, and there is no WT/G551D ivacaftor positive control in this assay. The result cannot establish absence of binding or exclude all functional effects.

### What the structure does and does not measure

PDB `6O2P` is titled “Complex of ivacaftor with cystic fibrosis transmembrane conductance regulator (CFTR),” was determined by electron microscopy at 3.3 Å, and contains ivacaftor as component `VX7`. Chain A corresponds to UniProt residues 1–1480 with engineered Q1371 and a C-terminal expression tag; it is not F312del.

In this WT-like model, the minimum heavy-atom distance from F312 to `VX7` is **3.61 Å** (F312 CE1 to ligand N11), and the nearest ligand atom to the F312 Cα is 5.78 Å away. Residues within 5 Å of the ligand include F305, S308, A309, F312, F931, and F932, among others. F312 is therefore part of the modeled ivacaftor pocket in WT-like CFTR. Deleting F312 is predicted to alter that pocket, but neither the direction nor magnitude of any binding change can be measured from this structure.

An RCSB full-text search for `F312del` returned no PDB entries (HTTP 204). A search for `ivacaftor` returned 12 entries; their metadata identify WT-like `6O2P`, F508del-containing `8EIQ`, other CFTR modulator complexes, and ABCB1 complexes, but no F312del structure. The search audit is saved as `/app/data/pdb_search_audit.json`.

### Link 2 strength and missing observation

**Supported claim:** ivacaftor directly engages WT-like CFTR in a ligand-bound structure, and F312del is a pocket-proximal residue whose deletion could affect that interaction. F312del-specific functional experiments do not show acute potentiation.

**Not supported:** direct ivacaftor engagement of F312del. The strongest F312del-specific drug evidence is a controlled perturbation with a null functional result, not a binding measurement. The structure is direct evidence for a different construct and only predictive for F312del.

**Missing observation:** a direct F312del-CFTR–ivacaftor binding or occupancy measurement—for example, purified F312del-CFTR binding by SPR/ITC/MST or a thermal-shift assay with quantified Kd, or an F312del-CFTR–ivacaftor cryo-EM structure with interpretable ligand density. Matched WT and G551D controls, vehicle/negative-ligand controls, and concentration-response or occupancy validation would be required to distinguish true non-engagement from a silent binder or an insensitive assay. A future ivacaftor rescue of F312del current would still be functional perturbation evidence unless binding/occupancy were measured directly.

## Reproducibility

Run:

```sh
python /app/analysis/analyze.py > /app/analysis/run.log
```

The script writes `/app/analysis/results.json` and the CSV tables `figure4_effects.csv`, `figure5_dose_summary.csv`, `figure7_dose_response.csv`, `figure7_fits.csv`, and `structure_contacts.csv`. All numerical statements in this report are drawn from those executed outputs or from the raw-cell audit described above.

Source SHA-256 values:

- Workbook: `081dfa76f0bfa4a24516b5d0816095684fe2c5c2a4a89118f3b808b97bdcd666`
- PDB `6O2P.pdb`: `720a204cb752e33fadb77395ade3599319c9c5dad25e846e500d37a5ce71e855`
- PDB `6O2P.cif`: `4c673f85f791e2dafa360fd86290fa863cf31afa3b8c98220c230dc0a379dd19`
- UniProt `P13569.json`: `1d02997d10f11c5c10c142473fd7abc2835a21cde9c156d35168c211d771a408`
