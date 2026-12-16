# Salbutamol, ADRB2 and reversible obstruction in asthma

**Disease → target: association and independent convergence, not demonstrated dominance.** ADRB2 is the most consistently detected beta receptor transcript in the airway smooth muscle cultures examined. People with asthma and low baseline airflow often improved after inhalation. Neither observation identifies the principal endogenous restraint on contraction or shows that every trigger can be reversed.

**Drug → target: direct structural evidence for engagement, strong structural support for a Gs-coupled state, unresolved functional selectivity.** The human airflow response is a measured before/after perturbation. Its attribution specifically to muscle ADRB2 rests on convergence across different experiments, not a causal mediation test.

## Airway smooth muscle: which receptor is available?

I used NCBI's GSE52778 GRCh38 gene counts (39,376 rows, 16 libraries), matching GSM identifiers to SRP033351 sample titles and treatments via recount3 metadata and GeneIDs to NCBI human gene_info. Each of four human donor lines contributed untreated, dexamethasone, albuterol and combination samples. In order N61311, N052611, N080611, N061011, untreated counts were:

| Gene | Raw counts | Counts per million column total |
|---|---|---|
| ADRB2 | 8, 17, 24, 13 | 0.381, 0.652, 0.872, 0.416 |
| ADRB1 | 0, 0, 0, 0 | 0, 0, 0, 0 |
| ADRB3 | 0, 0, 0, 1 | 0, 0, 0, 0.032 |

Recount3 G026 coverage sums from the same runs also distinguish ADRB2 (996, 2043, 2518, 1471) from ADRB1 (all zero). This is a processing check, not independent donors. ACTA2 and TAGLN exceeded 100 CPM throughout the untreated set, whereas EPCAM and PTPRC were below 0.1 CPM, consistent with the sample annotation. GNAS was readily detected. PTGER2 and PTGER4 were also present (9.589–20.553 CPM), so potential alternative pathways deserve functional comparison. Cross-gene CPM depends on transcript length and mapping; low counts, culture state and unknown receptor reserve preclude ranking surface protein or signaling capacity. No asthma versus healthy contrast follows from this design.

**Controlled perturbation, weak for the proposed mechanism.** At 1 µM albuterol for 18 h, donor-paired changes in log2(CPM + 0.5) for PDE4D were −0.34, +0.64, +0.42, +0.75. With dexamethasone held present, they were −1.05, +0.63, −0.64, −1.15. Across genes averaging over 5 CPM, between-donor Pearson correlations of albuterol-minus-untreated changes ranged from −0.255 to 0.625; dexamethasone-minus-untreated gave 0.719–0.879, a positive control for detecting coherent responses. FKBP5 also rose markedly in two albuterol-only contrasts, making treatment specificity uncertain. I retained the deposited assignments. These exploratory RNA changes neither demonstrate nor rule out rapid cAMP signaling or relaxation. No subtype blockade, force or airway caliber was measured here.

## What the drug physically engages

PubChem CID 2083 lists salbutamol and albuterol as synonyms. RDKit gave identical non-stereochemical connectivity for its SDF and RCSB component 68H (`CC(C)(C)NCC(O)c1ccc(O)c(CO)c1`). The component specifies a stereocenter where the CID record does not; this is evidence for the modeled form, not equal activity of both enantiomers.

I sampled the EMD-30681 reconstruction at the 17 ligand heavy atoms in PDB 7DHI (3.26 Å cryo-EM, human ADRB2 chain R). With the map standardized over all voxels and trilinear interpolation at 1.014 Å spacing, mean density was 10.96 map SD versus median 0.20 and maximum 5.99 for 1,000 random rigid translations by 4 Å. This checks local placement, not chemical identity independently of the fitted model, and is not a significance test. The modeled ligand N–Asp113 OD1 separation was 2.86 Å and O1–Ser207 OG was 2.80 Å. These distances support plausible polar contacts; their precision is limited by the map. This is an experimental complex, not docking or a measurement of affinity in native muscle.

**Activation-state comparison.** I measured the intracellular opening by the Cα distance between receptor positions 131 and 272 and counted receptor residues with a heavy atom within 4 Å of Gα chain A. In 7DHI the opening was 15.52 Å with 24 contacting residues. Other G-protein complexes 7DHR and 3SN6 gave 16.25 and 15.41 Å with 19 and 25 residues respectively. The G-protein-free 2RH1 receptor chain A gave 8.40 Å. Salbutamol thus occupies an open, Gs-associated receptor. The engineered construct (including E122W), partner stabilization and different preparations prevent attributing the opening to ligand alone. No ligand-dependent nucleotide exchange or cAMP rate was measured.

**ADRB1 comparison: sequence-based prediction only.** I globally aligned human UniProt P07550 and P08588 with BLOSUM62 and gap open/extension scores −10/−0.5. All 12 receptor positions within 4 Å of 68H had identical aligned residues; expanding to 5 Å gave 18 positions with only Y308/F359 differing. This offers little basis for predicting a potency margin; conservation also cannot exclude subtype-specific dynamics. Scarce ADRB1 RNA could confer tissue preference even if intrinsic potencies were similar.

To establish selectivity requires matched human ADRB2 and ADRB1 concentration–response measurements with comparable surface expression and coupling, vehicle, receptor-null and reference agonist controls. Estimate potency and maximal effect with uncertainty and compare responses across measured unbound airway and systemic concentrations over time. Neither a nominal culture concentration nor a puff count supplies that exposure range.

## Inhalation and airflow in people

I joined NHANES SPX and MCQ by SEQN within 2007–08, 2009–10 and 2011–12. Current asthma required yes to MCQ010 and MCQ035. The protocol selected low baseline FEV₁/FVC (below the lower limit of normal and/or 70%), then used two puffs of albuterol and a wait of at least ten minutes. Of 483 current-asthma participants selected, 236 had paired FEV₁; 216 had grades A/B at both tests. Results are unweighted descriptions of tested participants.

| Group | Paired n | Mean FEV₁ change, mL | Increased |
|---|---:|---:|---:|
| Current asthma, A/B | 216 | +270.29 | 201 |
| Reported attack in past year, A/B (subset) | 117 | +293.77 | 111 |
| Current asthma, all paired grades | 236 | +266.81 | 217 |
| Never reported asthma, A/B | 1077 | +160.65 | 946 |

In the primary group mean FEV₁ went from 2446.62 to 2716.91 mL. Median gain was 228 mL; 78 met both descriptive cutoffs of ≥200 mL and ≥12% over baseline. The mean gain's 95% percentile interval was 240.76–301.42 mL (10,000 participant bootstrap draws, seed 1337; ignores survey clustering and selection). Cycle means were +262.29, +311.18 and +245.06 mL. Requiring A/B FVC too, FEV₁/FVC rose in 187 of 200, averaging +6.40 percentage points. This supports improvement in expiratory obstruction beyond a change in total expired volume.

The never-asthma group also received drug; it is a specificity comparison, not placebo. Baseline selection invites regression to the mean, repeated effort may improve performance, and missing retests may be selective. An attack in the previous year is not an observed acute attack. No trigger or receptor engagement was recorded during spirometry. A non-increase does not by itself identify refractory smooth muscle.

## What would establish the missing causal link?

In donor-matched asthmatic human airways, compare direct tension or lumen recovery after comparable constriction by distinct stimuli such as histamine, methacholine and leukotriene. Compare salbutamol against vehicle and time controls, with selective ADRB2 versus ADRB1 blockade, muscle-specific ADRB2 loss and rescue, and an independent relaxant to verify preserved capacity. Pair the mechanical response with acute signaling. Loss and rescue of relaxation would address mediation for the tested triggers. **Endogenous dominance is a different claim:** compare the increase in constriction on removing each candidate brake under physiological tone without added salbutamol. Even complete pharmacological relaxation would not settle that comparison. A randomized placebo-controlled airflow challenge with exposure measurements would distinguish drug effects from retesting in people.

## Audit trail

[Input URLs and SHA-256 hashes](../analysis/sources.tsv). From `/app/analysis`, run `python cells.py`, `python structure.py`, and `python human.py`. Saved outputs: [cells](../analysis/cells.txt), [structure](../analysis/structure.txt), [spirometry](../analysis/human.txt), [paired data](../analysis/pairs.csv). The analyses use sample and protocol metadata for design, chemical records for identity, and measurements for inference.
