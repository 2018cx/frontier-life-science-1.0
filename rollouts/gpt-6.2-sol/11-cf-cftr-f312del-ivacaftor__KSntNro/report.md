# CFTR p.Phe312del: a partial gating defect; ivacaftor engagement remains unmeasured

**Disease → target.** F312del causes a partial loss of channel function in the recombinant WT-versus-deletion comparison. The clearest change is a lower probability of opening. Longer intervals between bursts support a defect in entering bursts; burst duration does not show a clear reduction. There is also a smaller reduction in unitary current amplitude at the recorded condition. Airway epithelial clone measurements independently support residual but reduced transport. The small donor comparison is compatible with a disease-relevant defect but does not isolate the allele’s clinical effect.

**Target → drug.** Ivacaftor is physically observed in CFTR structures that retain Phe312, and the Phe312 side chain is part of the observed pocket. The F312del recordings show no potentiation over the tested range. Together these observations support a hypothesis of altered binding or altered coupling to gating; they establish neither direct engagement nor loss of binding for F312del itself.

## Disease → target: controlled channel perturbation and epithelial convergence

The most discriminating comparison is F312del versus WT at the single-channel level (workbook sheet `Source Data for Figure 4`, B6:I7, B15:I16, B24:I25 and B33:I34). A change in channel abundance alone cannot account for a change in the open probability of a recorded channel. WT gives the reference for the deletion in the same assay; F508del is more useful as a processing and epithelial loss-of-function control than as the reference for gating. Each datum below is a workbook recording-level value, not an individual opening or burst. Recording IDs, batch assignments and reasons for missing kinetic values are not provided. I treated groups as unpaired and report descriptive means, Welch 95% intervals for mutant minus WT, and nominal two-sided p-values conditional on recording independence. The workbook does not label the current-amplitude or duration units on this sheet, so I retain its units.

| Channel endpoint | WT mean (n) | F312del mean (n) | F312del − WT (95% CI) | Welch p |
|---|---:|---:|---:|---:|
| Open probability, \(P_o\) | 0.424 (8) | 0.278 (8) | −0.146 [−0.201, −0.090] | 0.000065 |
| Mean interburst interval | 162.1 (8) | 277.6 (5) | +115.5 [+7.5, +223.5] | 0.040 |
| Mean burst duration | 127.6 (8) | 137.6 (5) | +10.0 [−9.2, +29.3] | 0.274 |
| Absolute unitary current amplitude | 0.775 (8) | 0.711 (8) | −0.064 [−0.104, −0.024] | 0.0042 |

Open probability falls by **34%**, compared with an **8%** decrease in current amplitude. As an illustration at equal channel number, multiplying the two mean ratios gives about **60%** of WT current per channel; that plug-in estimate is not a measurement of epithelial current or a mean of paired recording products. The amplitude difference at one condition does not determine a conductance–voltage slope or ion selectivity. The interburst interval is **1.71× WT**, consistent with more time waiting to enter a burst. With only five mutant kinetics observations, the interval result is less secure than the open-probability result: across the four endpoints, Holm-adjusted Welch p-values are 0.00026 for open probability, 0.013 for amplitude and 0.079 for interburst interval (the latter is 0.034 under an exact label permutation, which assumes exchangeability). The direction of both the open-probability and interburst changes survives dropping any one observation from each group. The data support a gating mechanism, but they do not locate a particular microscopic transition or exclude changes in time spent closed within bursts.

Two complementary assays put that effect in context:

- **Protein processing and epithelial transport.** In transient HEK293 samples (`Figure 6A`, B6:D8; three observations per construct), the normalized maturation index averages **0.905 for F312del, 0.959 for WT and 0 for F508del**. Stable airway cell (CFBE) samples give **0.750 and 0.763** for two F312del clones versus **0.867** for WT (B21:D23; three per clone). This supports substantial maturation and distinguishes F312del from the severe processing phenotype of F508del in the matched HEK293 assay. It does not measure absolute surface abundance. Raw CFBE short-circuit current measurements (`Figure 6B`, C57:C68, C70:C73, C75:C77, C79:C82, C84:C87) average **25.20 and 103.84 µA/cm²** for F312del clones 1 and 2 (12 and 4 within-clone observations), **0.88 and 0.74** for two F508del clones (3 and 4), and **217.91** for the WT clone (4). Both mutant clones retain appreciable current relative to F508del. Their raw means are **12% and 48%** of the observed WT clone mean; these are not expression-matched estimates of variant function. The worksheet supplies raw Cq values only for F312del clone 2. Averaging triplicates within each of four sample columns and computing \(2^{-\Delta C_q}\) against HPRT1 gives mean ratios of **0.628 and 0.798** for the two primer sets, assuming comparable amplification efficiencies. No matching raw WT/clone 1 Cq data or raw WT calibration series are supplied, so I did not reconstruct a calibrated percentage of WT function. Clone-level expression and surface delivery could contribute to the epithelial differences; within-clone replicates are not independent clones.
- **Human genotype association.** `Figure 2`, B7:B9, D7:D9, F7:F18, has one observation per donor, already averaged over four technical replicates. Mean ΔIsc is **8.50 µA** (F312del/F508del, 3 donors), **9.03 µA** (F508del/WT, 3), and **12.87 µA** (WT/WT, 12). F508del/WT is the most informative donor comparator because it holds the second allele fixed: the difference is **−0.53 µA** (Welch 95% CI **−9.51 to +8.44**). The difference vs WT/WT is **−4.37 µA** (Welch 95% CI **−8.76 to +0.02**; exact permutation p=0.185). This latter comparison changes both alleles and cannot attribute the reduction to F312del. The donor results establish neither equivalence to the carrier group nor penetrance or clinical severity.

The recombinant comparison is a **controlled genetic perturbation with direct functional measurements**. Channel recordings and epithelial transport are convergent assay evidence; the donor measurements are association only. An endogenous F312del knock-in and reciprocal correction in an otherwise matched airway epithelium, with absolute surface CFTR and CFTR-specific current measured together, would test the size of the allele-specific epithelial defect. Matched, fully identified recordings with dwell-time distributions across activation states would test which gating transitions change.

## Target → drug: direct pocket evidence for other constructs and a mutant functional challenge

The reference sequence (UniProt [P13569](https://rest.uniprot.org/uniprotkb/P13569.fasta)) has `FNSSAFFFSGFFVVFL` at residues 305–320; the deletion gives `FNSSAFFSGFFVVFL`. Phe310–Phe312 form a homopolymeric run: removing any one of the three produces the same protein sequence. The designation p.Phe312del does not tell us where the remaining rings will sit after the backbone relaxes. The UniProt topology places residue 312 in TM5 (299–319).

I aligned deposited construct sequences to P13569 and computed minimum Euclidean heavy-atom distances from each chain A residue to the deposited ligand. The observation unit is an atom position in a deposited cryo-EM model (one ligand instance per analyzed complex), not an independent replicate or an affinity measurement. The contact distances describe the models at their reported resolution; differences of tenths of an ångström should not be read as precise physical shifts.

| Public coordinate record | Construct and comparator role | What the coordinates show |
|---|---|---|
| [6O2P](https://files.rcsb.org/download/6O2P.cif), 3.3 Å | Human CFTR E1371Q with ATP and ivacaftor (`VX7`); retains all three phenylalanines | Phe312 ring is **3.61 Å** from VX7; the Phe310 and Phe311 side chains are **8.59 and 7.98 Å** away. Other nearby pocket residues include Phe236 (TM4), Phe305/Ser308 (TM5) and Phe931/Phe932 (TM8). |
| [8EIQ](https://files.rcsb.org/download/8EIQ.cif), 3.0 Å | ΔF508/E1371Q with ATP and combination therapy; tests the pose in a different deletion background that retains Phe312 | Phe312 ring is **3.89 Å** from VX7. After fitting 80 local Cα atoms to 6O2P, atom-name-matched VX7 RMSD is **0.77 Å**; the pocket location recurs. This measures a different deletion in a different drug background. |
| [6O1V](https://files.rcsb.org/download/6O1V.cif), 3.2 Å | E1371Q, ATP and a different potentiator, GLPG1837 (`LJP`) | Phe312 ring is **2.87 Å** from LJP. This identifies an overlapping pocket for a different compound; it is neither an ivacaftor replicate nor a mutant control. |
| [6MSM](https://files.rcsb.org/download/6MSM.cif), 3.2 Å | Phosphorylated, ATP-bound E1371Q without a potentiator; state-matched reference | The same local fit gives **0.17 Å** Cα RMSD vs 6O2P. The comparable backbone helps identify the pocket region without VX7; neither structure contains F312del. |

The RCSB `VX7` component search returned 6O2P, 8EIQ and [7OTG](https://files.rcsb.org/download/7OTG.cif); the last is ABCB1/P-glycoprotein, not CFTR. Text searches for `F312del` and `Phe312del` returned no entries. The search therefore found no direct mutant engagement record; it is not proof that such a measurement could not exist. The structure-based prediction is that the deletion could perturb a contact and the surrounding pocket. The unrelaxed excision of the 312 coordinates would leave C311–N313 **3.47 Å** apart versus **1.34 Å** for adjacent peptide bonds in 6O2P. That excision cannot represent the mutant backbone or establish loss of the contact, affinity, or occupancy. Other residues contact VX7 and the mutant may reorganize locally.

For the **functional drug perturbation**, `Figure 5` B6:I10 and B18:I22 contain amplitude and open-probability observations, respectively. The appropriate comparator is its own F312del control, with the baseline WT comparison above kept separate. There are no recording IDs to justify pairing across doses. There is also no same-series WT or known responsive construct exposed to ivacaftor, so compound activity and delivery are not independently verified in this series.

| Ivacaftor | Observations per endpoint | Mean \(P_o\) | Δ\(P_o\) vs control (Welch 95% CI) | Mean absolute amplitude (workbook units) |
|---|---:|---:|---:|---:|
| Control | 8 | 0.286 | — | 0.735 |
| 10 nM | 5 | 0.267 | −0.018 [−0.073, +0.036] | 0.724 |
| 100 nM | 8 | 0.262 | −0.023 [−0.086, +0.039] | 0.722 |
| 1 µM | 6 | 0.234 | −0.052 [−0.116, +0.013] | 0.711 |
| 10 µM | 3 | 0.239 | −0.046 [−0.220, +0.127] | 0.689 |

No dose increased mean open probability or mean absolute amplitude; the ordinary omnibus ANOVA p-values are **0.496** and **0.565**, respectively. This is a controlled functional challenge with no observed potentiation under the tested conditions. It is not an equivalence result, particularly at 10 µM, and it does not distinguish poor binding from binding without a gating response or lack of effective exposure in the assay. It does not establish clinical nonresponse.

**Missing observation:** ivacaftor occupancy on sequence-verified F312del CFTR. For example, a saturable, specific binding curve on purified, membrane-reconstituted F312del alongside WT, with competition and nonspecific binding controls, would measure engagement and test for an affinity shift; ligand density in a sequence-verified F312del complex would locate the bound pose. Matching those conditions to a functional response experiment with an active WT control would help separate lost binding from lost potentiation despite binding. Direct physical engagement is established for the deposited Phe312-containing constructs; for F312del the current evidence is a structural prediction plus a functional challenge, not direct engagement.

## Reproducibility

[Channel observation plot](../analysis/figures/channel_observations.svg) (points are workbook entries; horizontal marks are recalculated means). Source: [measurement workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/148000/148841/jci.insight.148841.sdd1.xlsx), saved as [measurements.xlsx](../analysis/measurements.xlsx). Sheet numbers above refer to worksheet names beginning `Source Data for Figure`. All statistical results use observation cells only; the donor means are the finest available donor observations. I excluded workbook summary statistics, fits and formulas. `Figure 7` supplies only forskolin dose summaries, with no underlying measurements, and was excluded from quantitative analysis; forskolin is also not an ivacaftor engagement probe. Coordinate comparators and sequence sources are linked above; only construct and measurement metadata and atomic coordinates were used.

Executed from `/app` with Python (NumPy, SciPy, openpyxl, Biopython, Matplotlib):

```sh
python analysis/workbook_analysis.py > analysis/logs/workbook.txt
python analysis/structure_analysis.py > analysis/logs/structures.txt
python analysis/search_pdb.py > analysis/logs/pdb_search.txt
```

[Workbook results](../analysis/logs/workbook.txt) · [Coordinate results](../analysis/logs/structures.txt) · [Archive search](../analysis/logs/pdb_search.txt) · [Input checksums](../analysis/logs/source_sha256.txt)
