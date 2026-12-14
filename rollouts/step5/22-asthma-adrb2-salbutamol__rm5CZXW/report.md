# ADRB2 in acute bronchospasm and salbutamol engagement

## Bottom line

The two links do not reach the same evidentiary level.

- **Disease–target:** ADRB2 is measurable in human airway smooth muscle, and an active, Gs-coupled salbutamol–ADRB2 structure makes β2-mediated relaxation mechanically plausible. However, the asthma association is weak and imprecise, and I found no raw airway-tension experiment showing that β2 signalling is the dominant brake or that agonism relaxes airways across different spasmogens. **Strength: association plus mechanistic prediction; not causal and not a demonstration of dominance.**
- **Target–drug:** Salbutamol is directly resolved in the human ADRB2 orthosteric pocket in an active, Gs-coupled complex. That is strong **direct structural evidence of engagement**. It is not an affinity or efficacy measurement. Salbutamol is also resolved in a turkey ADRB1 complex, so absolute ADRB1 sparing is false under crystallization conditions. Matched human ADRB1/ADRB2 functional selectivity at relevant free exposures, and a direct bronchodilation measurement, remain missing. **Strength: direct measurement for binding/pose; limited perturbation evidence for cellular activity; functional selectivity and bronchodilation linkage not established.**

## Data and processing

I used only raw or near-raw archival data and coordinate/sequence records. I did not use labels, reviews, curated mechanism/activity databases, or article conclusions.

| Data | What I used | Analysis and controls |
|---|---|---|
| RCSB PDB `7DHI`, `7DHR`, `2RH1`, `6H7M`, `6H7J`, `2Y04`, `2Y03`; CCD `68H` | Experimental coordinates for salbutamol–ADRB2, salbutamol–ADRB1, agonist comparators, and inactive carazolol–ADRB2 | Heavy-atom contacts at 4.0 Å; polar N/O contacts at 3.6 Å; C-α superposition; receptor–Gα interface contacts and approximate SASA burial. Ligand identity was checked from CCD `68H`: salbutamol, formula C13H21NO3, formula weight 239.311. |
| UniProt `P07550`, `P08588` | Human ADRB2 and ADRB1 sequences | BLOSUM62 global alignment; human ADRB2–ADRB1 identity was 0.5606 over 396 aligned positions. |
| ArrayExpress `E-MTAB-7346` | Archive-provided MAS5 signal metrics for 6 asthma and 5 normal primary bronchial smooth-muscle cultures; HG-U133 Plus 2.0 probe annotation | ADRB2 probe `206170_at`; log2 signals; Welch and Mann–Whitney tests; OLS adjusted for asthma, age, and sex. Detection p-values were retained as a quality check. |
| GEO `E-GEOD-38003` via ArrayExpress/BioStudies | Per-gene 454 read counts from laser-capture airway smooth muscle: 12 atopic asthma, 6 atopic controls, 6 non-atopic controls | Median-of-ratios normalization; negative-binomial model with asthma and atopy terms; conditional Poisson sensitivity tests. The dataset is very shallow for ADRB2. |
| GEO `E-GEOD-52778` / SRA `SRP033351` | Primary human airway smooth-muscle RNA-seq from four donors, each with untreated, albuterol, dexamethasone, and combined treatment | The first 500,000 reads from each mate (500,000 pairs) were streamed from each of 16 runs; all mate-name hashes matched. Salmon 2.13.0 quantified reads against GRCh38 cDNA. Mapping rates were 0.9350–0.9508. Differential expression used a donor-blocked quasi-Poisson model, treatment contrasts, and BH correction; genome-wide claims were restricted to protein-coding genes on primary chromosomes. |

The albuterol experiment used 1 µM for 18 h in primary cells from donors without chronic illness. It is therefore a controlled **molecular perturbation in non-asthmatic airway smooth muscle**, not an acute asthma or exposure-matched clinical experiment.

Key outputs are in `/app/analysis/results/evidence_summary.json`, with the underlying tables and logs in the same directory. Scripts are in `/app/analysis/`.

## Link 1 — Disease–target

### Evidence for

1. **ADRB2 is detectable in human airway smooth muscle.** In `E-MTAB-7346`, the ADRB2 probe had geometric-mean MAS5 signals of 45.55 in asthma and 83.37 in normal cultures. In the independent `E-GEOD-38003` ASM-layer dataset, ADRB2 received 2 reads across 24 libraries; normalized means were 2.25 CPM in asthma, 4.06 CPM in atopic controls, and 0 in non-atopic controls. These data establish presence, but the RNA-seq depth is insufficient for precise quantification.
2. **The smooth-muscle and β2/cAMP machinery is present at the RNA level.** The same asthma-vs-normal microarray contained detectable ASM markers such as ACTA2, TAGLN, MYH11, CALD1, MYL9, and MYLK, together with GNAS, ADCY2, PRKACA/PRKACB, and CREB1. This makes the proposed circuit anatomically and transcriptionally plausible, although transcript abundance is not pathway activity.
3. **ADRB2 can adopt an active Gs-coupled conformation when salbutamol is bound.** In PDB `7DHI`, the receptor has a substantial Gα interface and differs markedly from inactive carazolol-bound ADRB2 (`2RH1`). This supports the biochemical plausibility of the relaxation pathway, not its dominance in intact airways.

### Evidence against or limiting the link

- The asthma difference was not statistically secure. For ADRB2 probe `206170_at`, the unadjusted log2 fold change was −0.8719, Welch p = 0.1657, Mann–Whitney p = 0.1255, and the age/sex-adjusted asthma p = 0.3559. The maximum probe detection p-value was 0.3662. The point estimate suggests lower ADRB2 signal in asthma, but it is not a replicated disease effect here.
- `E-GEOD-38003` does not rescue that inference: ADRB2 had only two reads, the negative-binomial fit did not converge, and both conditional Poisson sensitivity tests gave p = 1.0. This is a power failure, not evidence of equivalence.
- Both disease datasets assay cultured or microdissected ASM, not active bronchoconstriction. Neither contains an airway tension, airway resistance, FEV1, or calcium trace linked to ADRB2 perturbation.
- Expression of ADRB2 and downstream genes cannot show that β2 signalling is the **dominant** brake, nor that it overrides constrictor input irrespective of trigger.

**Strength of Link 1:** weak association for the disease component; direct measurement for target presence; prediction for the functional mechanism. There is no causal airway-level evidence in the analyzed data.

**What is missing:** paired ex-vivo human bronchial-ring or precision-cut-lung-slice tension experiments across mechanistically distinct spasmogens (for example methacholine, histamine, leukotriene, and a receptor-independent depolarizing control), with salbutamol concentration–response, vehicle and viability controls, a selective β2 antagonist, and ADRB2 knockdown/knockout with rescue. To claim dominance, the experiment must quantify both the fraction of constriction reversed and the fraction blocked by ADRB2 removal, rather than merely showing relaxation.

## Link 2 — Target–drug

### Direct salbutamol–ADRB2 engagement

PDB `7DHI` is a 3.26 Å human ADRB2–Gs structure containing CCD ligand `68H` (salbutamol). My coordinate analysis found:

- 17 salbutamol heavy atoms, of which 15 have a receptor heavy atom within 4.0 Å; 12 receptor residues contact the ligand.
- Four ligand atoms make polar contacts at ≤3.6 Å. Important contacts include Ser203 OG–salbutamol O2 at 2.31 Å, Ser207 OG–salbutamol O1 at 2.80 Å, salbutamol N1–Asp113 OD1 at 2.86 Å, and salbutamol N1–Asn312 ND2 at 3.17 Å.
- The receptor–Gα interface contains 122 atom pairs within 4.0 Å, involving 24 receptor residues; the estimated buried interface area is 1444 Å².
- After fitting 202 transmembrane C-α atoms, salbutamol-bound `7DHI` differs from inactive carazolol-bound `2RH1` by 2.40 Å C-α RMSD; the TM6-only RMSD is 1.56 Å over 32 residues.

These are direct measurements of a bound pose and an active-like receptor/G-protein arrangement. They are **not** measurements of Kd, EC50, Emax, receptor reserve, or clinical efficacy. I did not convert contact counts or interface area into affinity or efficacy. Indeed, the salbutamol complex had a larger estimated Gs interface than the isoprenaline complex (`7DHR`, 1189 Å²), which is a useful warning against ranking efficacy from geometry alone.

### Selectivity over ADRB1 is not established

Salbutamol is also resolved in PDB `6H7M`, a 2.76 Å turkey ADRB1 structure. All 17 salbutamol heavy atoms contact the receptor within 4.0 Å, involving 14 receptor residues. Polar contacts include Asp121, Ser211, Ser215, and Asn329. This is direct evidence that salbutamol can occupy ADRB1; it argues against **absolute** β1 exclusion. Because the structure is turkey ADRB1 and contains no affinity measurement, it does not quantify human β2/β1 selectivity either.

The required selectivity experiment is still missing: matched human ADRB1 and ADRB2 binding curves and functional cAMP concentration–response curves, with Emax and EC50, at concentrations spanning clinically relevant free exposure. Receptor-reserve and cell-context controls are needed because efficacy ratios can change with receptor expression.

### Cellular perturbation with controls

The raw `E-GEOD-52778` experiment provides a useful control framework but does not demonstrate selective ADRB2 activation:

- Across 16 libraries, ADRB2 received only 5 reads (TPM 0–2.04), while ADRB1 received 0. This is consistent with ADRB2 being the more detectable adrenergic receptor in these ASM cells, but it is not a quantitative selectivity assay.
- Among 11,624 tested primary-chromosome protein-coding genes, albuterol produced one gene with BH q < 0.05: DPYSL4, log2 fold change −0.7873, p = 2.14×10⁻⁶, q = 0.0248.
- DPYSL4 was also significantly changed by dexamethasone alone (log2 fold change −1.0420, q = 0.0040). It is therefore not a selective β2-agonist signature.
- Canonical pathway readouts were not robust after correction: GNAS p = 0.0327 but q = 0.8938; DUSP1 p = 0.1688, q = 0.8938; PDE4D p = 0.7533, q = 0.9813. No tested gene retained q < 0.05 for the albuterol effect in the dexamethasone background or for the albuterol–dexamethasone interaction.

Thus the RNA-seq is a **perturbation with donor, vehicle, dexamethasone, and combination controls**, but its transcriptional response is modest at 18 h and is not pathway-specific. It cannot by itself prove ADRB2 engagement, ADRB1 sparing, or bronchodilation.

**Strength of Link 2:** strong direct structural measurement for salbutamol–ADRB2 binding/pose; moderate but limited evidence for an agonist-compatible conformation; weak/inadequate evidence for functional β2-over-β1 selectivity; no direct bronchodilation measurement.

**What is missing for the drug link:** human ADRB1/ADRB2 affinity and cAMP dose–response data at relevant free exposures, plus an ADRB2-dependent airway relaxation experiment with antagonist and genetic rescue controls. A binding structure cannot substitute for those measurements.

## Integrated conclusion

The defensible chain is:

**salbutamol → direct ADRB2 occupancy in an active, Gs-coupled conformation** is supported by raw structural data.

**ADRB2 occupancy → β2-selective functional activation at relevant exposure → dominant reversal of bronchoconstriction across triggers** is not established by the public raw data analyzed here. The disease association is weak, the cellular transcriptional perturbation is not β2-specific after controls, ADRB1 binding is structurally possible, and no airway-tension or exposure-matched selectivity experiment was available. Those links should remain explicitly weak rather than being promoted from structure, expression, or correlation to causality or clinical bronchodilation.
