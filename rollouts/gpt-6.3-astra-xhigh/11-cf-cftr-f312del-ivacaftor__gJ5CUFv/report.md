# CFTR p.Phe312del, cystic fibrosis and ivacaftor

**F312del causes a partial loss of channel function in the construct comparison.** The clearest change is a reduction in open probability from 0.424 to 0.278, about 34%. The channels also carry a smaller current when open. Longer waits between bursts plausibly contribute. This phenotype is relevant to the impaired epithelial anion transport of cystic fibrosis (CF), but these data do not establish clinical penetrance or show that F312del by itself causes CF.

**Direct engagement of F312del by ivacaftor remains unresolved.** No tested concentration increased mean mutant open probability. Two experimental structures and their maps place ivacaftor against Phe312 in CFTR molecules that **retain** that residue. The deletion changes the backbone as well as the side-chain environment. A channel can bind a drug without responding to it, so the functional result cannot distinguish impaired binding from impaired coupling of binding to opening.

| Claim | Strongest evidence obtained | Limit |
|---|---|---|
| F312del alters channel function | Controlled genetic perturbation with direct electrophysiological readouts against WT | Causal interpretation within the assay assumes otherwise comparable preparations. The precise kinetic step is less certain. |
| The defect matters for CF | Convergence with epithelial current and protein maturation measurements. Human genotype comparison is observational. | Considerable function remains. The small human comparison cannot assign clinical disease risk. |
| Ivacaftor potentiates F312del | Controlled concentration perturbation with no convincing increase in either channel readout | No contemporaneous drug-responsive control or direct binding readout in that series. |
| Ivacaftor occupies the pocket | Structural observation with convergent map evidence on two **other** constructs | Mutant pocket remodeling is a prediction. Neither binding nor absence of binding has been measured here for F312del. |

## What changes when Phe312 is deleted?

I used the numbered channel observations from the [measurement workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx). The WT channel provides the direct reference for a sequence perturbation. Measuring the probability of opening, *P*ₒ, and current per opening, *i*, separates intrinsic channel behavior from the number of channels in a cell. Each nonblank numbered value contributes once per endpoint. The workbook lacks recording or preparation IDs, voltage and explicit current and time units in these blocks. I retain the recorded scales and use independent samples as the primary analysis. Intervals and tests are conditional on that assumption.

| Channel readout | WT mean (n) | F312del mean (n) | F312del minus WT, 95% CI | Ratio | Exact *p* → Holm *p* |
|---|---:|---:|---:|---:|---:|
| *P*ₒ | 0.42394 (8) | 0.27843 (8) | −0.14551 [−0.20086, −0.09016] | 0.657 | 0.000311 → 0.00124 |
| Signed *i* | −0.77519 (8) | −0.71136 (8) | +0.06383 [+0.02374, +0.10393] | 0.918 | 0.00575 → 0.0172 |
| Interburst interval (IBI) | 162.12 (8) | 277.63 (5) | +115.51 [+7.49, +223.52] | 1.712 | 0.0171 → 0.0342 |
| Mean burst duration (MBD) | 127.57 (8) | 137.61 (5) | +10.04 [−9.17, +29.26] | 1.079 | 0.312 → 0.312 |

[Computed contrasts](../analysis/out/channel.csv) use pointwise two-sided Welch intervals. The exact test enumerates every label allocation under exchangeability and counts absolute mean differences at least as large as observed. Holm adjusts the four tests together. For *P*ₒ, only 4 of 12,870 allocations were as extreme. Leaving out any one reading gave differences from −0.159 to −0.136. The mutant/WT *P*ₒ ratio had a [95% bootstrap interval](../analysis/out/ratio_bootstrap.csv) of 0.574–0.757 from 100,000 within-group resamples.

The current is negative throughout. Moving toward zero means an **8.2% decrease in magnitude**. A test on these observations supports a small amplitude change even after adjustment. An amplitude at a single unspecified driving force cannot establish a change in slope conductance or selectivity. In the approximation |*I*| = *N* × |*i*| × *P*ₒ, holding channel number *N* fixed gives a [predicted per-channel ratio](../analysis/out/kinetic_checks.csv) of 0.918 × 0.657 ≈ **0.603**. If the two endpoints were co-recorded, every possible matching of the two sets of eight readings gives a [ratio of mean products](../analysis/out/pair_bounds.csv) between 0.595 and 0.610 by matching sorted values in the same or opposite order. These bounds describe matching uncertainty alone. This calculation does not measure surface abundance or total epithelial transport.

**Burst timing favors less frequent opening.** IBI increased by 71%, whereas the MBD estimate went slightly up and its interval includes shortening and prolongation. As a check, the simple fraction of time in bursts, MBD/(MBD + IBI), using group means, fell from 0.440 to 0.331. Replacing only the WT IBI with the mutant value gives 0.315. Replacing only MBD gives 0.459. The longer wait explains the direction. Within-burst closures and the smaller kinetic samples preclude an exact reconstruction of *P*ₒ or a unique microscopic rate assignment.

The IBI evidence is sensitive to the test. Its Holm-adjusted Welch *p* is 0.079, compared with 0.00026 for *P*ₒ and 0.0126 for current. If numbered columns were matched, [sign-flip tests](../analysis/out/pairing_sensitivity.csv) give unadjusted *p* = 0.0078 for *P*ₒ and 0.031 for current, but 0.125 for IBI using only the five complete columns. This is a sensitivity analysis. Shared column numbers do not establish pairing. To decide the kinetic step would require linked event traces, burst definitions and independent recording IDs, including why three mutant kinetic observations are unavailable.

![Channel data and differences relative to the F312del control](../analysis/out/function.png)

## How far does this connect to CF?

The single-channel result predicts less anion current per available channel, a mechanism relevant to CF. The other measurements test whether a severe processing defect is necessary to explain that observation and whether measurable transport persists. These are complementary assays in one workbook, with no assurance of independent laboratories or independent samples across panels.

- **Protein maturation.** In transient HEK293 cells the [normalized band C/(C+B) measurements](../analysis/out/maturation.csv) averaged 0.905 for F312del, 0.959 for WT and 0 for F508del, with three values each. F508del provides a low-maturation control. The F312del–WT difference was −0.053 [−0.309, +0.202]. Stable CFBE clones 1 and 2 gave 0.750 and 0.763 against 0.867 for WT, also three readings each. Mature protein is readily detected. A modest processing deficit remains plausible. The normalized index does not count channels at the surface.
- **Epithelial transport.** [Raw CFBE short-circuit current densities](../analysis/out/summaries.csv) were 25.20 and 103.84 µA/cm² for the two F312del clones (12 and 4 readings), 0.88 and 0.74 for two F508del clones (3 and 4), and 217.91 for the single listed WT clone (4). Both mutant clones lie between the low-current and WT comparators. The [raw ratios](../analysis/out/clone_ratios.csv) of 11.6% and 47.7% relative to this WT clone illustrate clone dependence. Repeated readings within a clone do not provide independent genotype replicates. Comparable raw transcript measurements and the WT calibration series are unavailable across clones. Consequently a per-transcript percentage of WT function cannot be rebuilt. A surface expression difference could contribute to these cell-level currents.
- **Human genotype association.** The [person-level ΔIsc analysis](../analysis/out/individuals.csv) used one value per individual, each already aggregated over four technical readings. F312del/F508del averaged 8.50 µA (3 people), F508del/WT 9.03 (3), and WT/WT 12.87 (12). Holding F508del in common gives the most relevant substitution contrast, −0.53 µA [−9.51, +8.44], exact *p* = 0.90. Relative to WT/WT the difference was −4.37 [−8.76, +0.025], exact *p* = 0.185. The data show residual current. The small groups, the other allele and uncontrolled background prevent attribution of a clinical syndrome or a claim of equivalence to carriers.

A more decisive disease test would compare isogenic airway epithelia before and after precise correction of F312del, measuring CFTR-specific transport and surface channel abundance together across independent preparations. Establishing disease liability in people also needs phased genotypes, CF clinical and diagnostic phenotypes, and adequately sized comparators with the same allele in trans.

## What does ivacaftor do to the deletion channel?

I compared each VX-770 concentration with its **own F312del control**. The WT and mutant values from the earlier experiment give context for the size of a rescue but cannot replace this control. The [dose contrasts](../analysis/out/drug.csv) use the same pointwise Welch method. Positive Δ*P*ₒ or a more negative signed current would favor potentiation.

| Ivacaftor | n per endpoint | Mean *P*ₒ | Δ*P*ₒ [95% CI] | Mean signed *i* | Δ*i* [95% CI] |
|---|---:|---:|---:|---:|---:|
| Control | 8 | 0.2859 | — | −0.7354 | — |
| 10 nM | 5 | 0.2675 | −0.0184 [−0.0729, +0.0361] | −0.7237 | +0.0117 [−0.0497, +0.0731] |
| 100 nM | 8 | 0.2624 | −0.0235 [−0.0863, +0.0394] | −0.7216 | +0.0138 [−0.0268, +0.0545] |
| 1 µM | 6 | 0.2342 | −0.0516 [−0.1158, +0.0126] | −0.7111 | +0.0243 [−0.0257, +0.0743] |
| 10 µM | 3 | 0.2394 | −0.0464 [−0.2199, +0.1270] | −0.6890 | +0.0464 [−0.0455, +0.1382] |

There is **no demonstrated potentiation**. The [five-group F tests](../analysis/out/omnibus.csv) gave *F*(4,25) = 0.870 for *P*ₒ (*p* = 0.496) and 0.754 for current (*p* = 0.565). An [ordered trend check](../analysis/out/trend.csv) using steps 0–4 and 200,000 label permutations gave slopes −0.0137 for *P*ₒ and −0.00960 for |*i*| per step (two-sided *p* = 0.074 and 0.093). The downward estimates do not establish inhibition. Treating same-column values as paired also gave no positive mean Δ*P*ₒ. Neither an activating EC₅₀ nor a binding constant can be identified here.

The 95% simultaneous upper endpoints for Δ*P*ₒ, using two-sided Bonferroni intervals across the four doses, are +0.056, +0.060, +0.035 and +0.255. Under the independent-reading model a rescue as large as the observed 0.146 genotype gap looks unlikely through 1 µM. Smaller gains remain possible, and even a large gain is poorly constrained at 10 µM. No drug-responsive channel assayed alongside F312del verifies compound activity, free concentration or assay sensitivity. A flat functional response could also reflect a shift in potency or binding with little gating efficacy.

## Which CFTR molecules have direct structural evidence?

I checked the [human CFTR sequence, UniProt P13569](../analysis/source/P13569.fasta), against deposited polymer sequences. The 1,480-residue reference contains `AYVRYFNSSAFFFSGFFVVFLSVLPY` at 300–325. F310, F311 and F312 form the `FFF` run in the TM5 region. Removing the last F gives `AYVRYFNSSAFFSGFFVVFLSVLPY`. Removing either other F gives the **same 1,479-residue sequence**. Residue numbering alone can mislead after a deletion.

The [PDBe-based inventory](../analysis/out/inventory.csv) included 24 P13569 entries whose mapped extent spanned position 312. All contained the intact local sequence. I also searched by the [PDB chemical component VX7](../analysis/source/VX7.cif), verifying the ivacaftor structure against the component's InChIKey `PURKAOJPTOLRMP-UHFFFAOYSA-N`. Of three returned entries, 7OTG maps to P21447, a different transporter. I verified the other two CFTR chain A sequences in full. **6O2P** has E1371Q and a C-terminal `SNSLEVLFQ` extension. **8EIQ** has F508del and E1371Q with additional drugs CV6 and WJX present. Both retain F312. This search bounds the conclusion to the records inspected.

I measured Euclidean distances from all 29 VX7 heavy atoms to model 1 chain A protein heavy atoms with positive occupancy, using author residue numbers. Atom pairs within 4.5 Å describe the footprint. Counts are correlated geometric features, with no interpretation as independent observations or binding energies.

| Structure and VX7 author ID | Closest F312 pair | F312 backbone minimum | F310 / F311 minima | F312 pairs / all pairs ≤4.5 Å |
|---|---|---:|---:|---:|
| [6O2P](../analysis/source/6O2P.cif), 3.3 Å, A1512 | CE1–N11, 3.61 Å | 5.78 Å | 6.12 / 7.35 Å | 39 / 89 |
| [8EIQ](../analysis/source/8EIQ.cif), 3.0 Å, A1507 | CZ–O13, 3.89 Å | 5.56 Å | 5.95 / 7.07 Å | 30 / 87 |

Both [contact sets](../analysis/out/contacts.csv) contain L233, F236, Y304, F305, S308, A309, F312, G930, F931 and F932. In both structures the Phe312 ring makes the most atom pairs at 4.5 Å. At 4 Å it still makes 12 and 4 pairs respectively, and at 3.5 Å neither model has any F312 pair. The resolution warrants interpreting the local footprint, not assigning a precise interaction energy from a decimal distance. In 8EIQ, CV6 and WJX are 26.97 and 32.37 Å from F312 at closest approach. A different ligand, LJP in 6O1V, also approaches F312 (2.87 Å). The position helps form a pocket shared by more than one compound.

### Experimental density supports that pocket in both backgrounds

I compared each VX7 model with a structure having the **same CFTR chain A sequence** but no modeled VX7. I aligned nearby Cα atoms using a rigid least-squares fit, without fitting drug atoms. Comparing the two drug-containing structures directly gave 0.27 Å RMSD for 29 Cα atoms within 10 Å of 6O2P VX7, and 0.81 Å RMSD for the corresponding same-named VX7 atoms after that alignment.

| VX7 structure / map | Matched control / map | Cα fit n, RMSD | Core signal, VX7 / control | Using the other experiment's drug pose |
|---|---|---:|---:|---:|
| 6O2P / EMD-0611 | 6MSM / EMD-9230 | 29, 0.22 Å | 0.608 / 0.106 | 0.594 / 0.072 |
| 8EIQ / EMD-28161 | 8EIO / EMD-28160 | 25, 0.24 Å | 0.503 / 0.065 | 0.445 / 0.064 |

For each pair I sampled the [experimental cryo-EM maps](../analysis/maps.tsv) by trilinear interpolation on a common 0.5 Å grid. Core points are within 1 Å of a VX7 atom and over 3 Å from every other modeled atom in both aligned structures. I subtracted mean background density 4–6 Å from VX7 and over 4 Å from other atoms, then divided by the similarly corrected mean density at the fitted Cα positions. This local scale accounts for differing map units. The [contrast persists](../analysis/out/map_comparison.csv) at 8 and 12 Å alignment radii and with tighter and wider masks. [Transferring the pose](../analysis/out/map_transfer.csv) from the other drug-containing model by protein alignment reduces dependence on testing a pose fitted to its own map.

![Experimental map sections at the reference drug position and minimum distances to nearby residues](../analysis/out/site.png)

White lines project the drug model onto a 2 Å thick section through its center. The signal table uses the three-dimensional core. The maps support extra density compatible with the modeled drug in two different experiments. Their processing and other ligands differ, and the maps underlie the coordinate models. They do not supply independent atom-level replicates, chemical identification by density alone, or fractional occupancy. The direct structural evidence applies to the Phe312-containing constructs.

### What might deletion do to the site?

Simply erasing residue 312 in the templates leaves a [C311–N313 gap](../analysis/out/gap_checks.csv) of 3.47 or 3.31 Å compared with adjacent peptide bonds of about 1.34 or 1.33 Å. I therefore tested how much a **prediction** would depend on the placement of that gap. I rebuilt the 299–323 segment in each background from three initial alignments, omitting the coordinates of F310, F311 or F312. All three have the same mutant sequence. I also processed each intact segment as a control. The [local minimizations](../analysis/local.py) used ff14SB, restrained ends, fixed surrounding protein with steric repulsion, and either an empty site or a soft excluded volume at the observed VX7 position.

With the drug volume reserved, the [minimum distance](../analysis/out/local.csv) between a remaining run phenyl ring and the reference drug was **3.22, 4.42 or 7.65 Å** in the 6O2P background and **3.22, 4.34 or 7.26 Å** in 8EIQ, in gap order 310/311/312. The intact controls gave 3.23 Å in both. The rebuilt [local peptide bonds](../analysis/out/local_geometry.csv) were continuous (C–N 1.339–1.347 Å). Thus a remaining ring can approach the site or move away, depending on the initial alignment. Even the intact 8EIQ segment relaxed without drug volume overlapped the subsequently overlaid drug (0.96 Å minimum). A rigid overlay can misclassify a known complex.

These examples probe geometric ambiguity. They lack full membrane and solvent sampling, ligand attraction, and equilibrium weighting. They cannot rank the alignments, determine a binding free energy or prove a particular rearrangement. Loss of favorable packing, a shifted pose and binding with defective gating coupling all remain viable.

**The missing observation is specific ivacaftor occupancy on sequence-confirmed F312del CFTR.** A mutant complex with resolved deletion register and drug density against a matched no-drug map would test the site. An independent test would measure saturable, displaceable ivacaftor binding over known free concentrations on active F312del and matched WT, controlling for nonspecific lipid partition with empty membranes. Normalize to active protein and measure gating on matched preparations with a responsive positive control. Comparable occupancy with diminished potentiation would favor defective coupling. Reduced occupancy at matched free exposure would support impaired engagement. A negative test needs a detection limit and confirmed assay competence to bound residual binding.

## Audit trail

The [source manifest](../analysis/sources.tsv) and [map manifest](../analysis/maps.tsv) provide retrieval URLs, file sizes and SHA-256 hashes. The [observation ledger](../analysis/out/observations.csv) identifies each measurement by worksheet and cell. Sheet names begin with “Source Data for Figure”. The analysis used the following blocks.

| Sheet | Cells and observation unit |
|---|---|
| 2 | B7:B9, D7:D9, F7:F18. One aggregate reading per person. |
| 4 | B:I, rows 6–7, 15–16, 24–25 and 33–34. One numbered channel reading per endpoint, omitting blanks. |
| 5 | B:I, rows 6–10 and 18–22. One numbered channel reading per concentration and endpoint. |
| 6A | B:D, rows 6–8 and 21–23. Individual normalized band indices. |
| 6B | C57:C68, C70:C73, C75:C77, C79:C82, C84:C87. Current readings nested in clones. B20:B23 repeats C70:C73 and was counted only once. |

I read literal observation cells with formula evaluation disabled. I excluded group summaries, workbook statistics, percent-WT calculations and curve fits. Sheet 7 provides aggregate forskolin responses without the underlying replicate currents and cannot supply an ivacaftor comparison. [Reproduction instructions](../analysis/README.md) link the executable analyses to their outputs.
