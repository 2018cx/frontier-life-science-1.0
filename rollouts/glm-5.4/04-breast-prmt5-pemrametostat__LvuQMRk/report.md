# PRMT5 in ER-positive / RB-deficient breast cancer, and pemrametostat engagement

**Verdict.** The two links do not hold equally.

1. **Disease → target: not supported by public perturbation data.** PRMT5 is a *common-essential* gene in DepMap (it is in the Hart/Blomen control list; 95.8 % of 1,150 cell lines have a gene effect below −0.5). Breast lines are typical (mean −1.11 vs −1.09 pan-cancer), ER-positive and ER-negative breast lines depend on it equally (−1.09 vs −1.11, d = 0.04, p = 0.92, replicated in an independent library), and lines with RB1 loss-of-function are *less* dependent than other lines, pan-cancer (−0.96 vs −1.10, p = 0.0009) and in breast. No ER-positive, RB1-null breast model exists in DepMap (0 of 51), so the exact subgroup cannot be tested directly; every proxy that can be tested points away from selectivity.
2. **Target → drug: binding is a direct measurement; inhibition is only weakly supported from public raw data.** PDB entry 9MGL contains a molecule whose InChIKey equals PubChem's pemrametostat (CID 90241742), seated in the PRMT5 substrate-arginine site next to the cofactor, with experimental density comparable to that of an average protein residue. I found no public raw measurement of enzymatic inhibition or of target engagement in cells that I was allowed to use; a small public RNA-seq experiment shows a modest transcriptional response to the drug but cannot attribute it to PRMT5.

Every number below was produced by the scripts in `/app/analysis/` (s01–s08) from raw files in `/app/data/raw/`; logs are in `/app/analysis/logs/`.

---

## Link 1 — Is PRMT5 a selective dependency in ER-positive, RB-deficient breast cancer?

### Data

| Source | File | Used for |
|---|---|---|
| DepMap Public 24Q2 (figshare 25880521) | `CRISPRGeneEffect.csv` (1,150 models × 18,443 genes, Chronos, Avana) | dependency |
| same | `ScreenGeneEffect.csv` + `CRISPRScreenMap.csv` (KY = Sanger Project Score library, 315 models) | independent replication |
| same | `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | ESR1 (ER status), RB1 and other expression |
| same | `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsCNGene.csv` | RB1 / MTAP loss; copy number (relative, diploid = 1) |
| same | `AchillesCommonEssentialControls.csv`, `AchillesNonessentialControls.csv` | screen-quality controls |

I did not use any DepMap "dependency probability" or portal annotation; gene effects are the Chronos output, which is already normalised so that non-essential genes centre at 0 and common essentials at −1 using the control lists above.

**Definitions (set before looking at PRMT5).**
*ER status*: ESR1 expression is bimodal in breast lines with a clear gap between 2.57 and 3.30 log2(TPM+1); lines above 2.94 are "ER+". This agrees with the legacy ERpos/ERneg annotation for 46 of 47 annotated lines (the discordant line is SUM-52PE, annotated ER-positive but ESR1 = 0.14). A two-component Gaussian mixture gave a worse split (it classified six lines annotated ER-negative as ER-positive), so the gap threshold was kept.
*RB1 loss-of-function*: at least one damaging mutation (matrix value 1 or 2; 2 means summed variant allele fraction > 0.95) **or** relative copy number < 0.3 (homozygous deletion). Pan-cancer this gives 78 lines (70 mutated, 9 deleted, one overlapping).

### Results

**Breast lines (51 with gene effect; 47 with ESR1).** PRMT5 gene effect by group (`s04`, figure `fig_breast_PRMT5_by_ER_RB1.png`):

| Group | n | mean | median |
|---|---|---|---|
| ER+, RB1 intact | 11 | −1.091 | −0.955 |
| ER−, RB1 intact | 33 | −1.133 | −1.102 |
| ER−, RB1 loss | 3 | −0.797 | −0.772 |
| ESR1 unavailable, RB1 intact | 4 | −1.231 | −1.121 |
| **ER+, RB1 loss** | **0** | — | — |

* ER effect: difference 0.014, Cohen's d 0.04, Welch p = 0.92, Mann–Whitney p = 0.54. In the KY library (25 breast lines) ER+ −1.25 (n = 4) vs ER− −1.27 (n = 19), p = 0.93.
* Screen quality does not differ between groups: mean effect of common-essential control genes −1.066 (ER+) vs −1.072 (ER−); non-essential controls −0.017 vs −0.013.
* The three RB1-loss breast lines (DU4475, COLO 824, MDA-MB-468; all ER-negative) are *less* dependent than ER-negative RB1-intact lines (−0.80 vs −1.13).
* Regression `PRMT5 ~ ER + RB1 expression (z) + interaction` in 47 breast lines: ER coefficient 0.055 (p = 0.75), RB1 expression −0.123 per SD (p = 0.043), interaction 0.078 (p = 0.74). Lower RB1 *expression* (not RB1 loss) tracks slightly stronger PRMT5 dependency in ER-negative lines only (Pearson r = −0.36, p = 0.033; ER+ lines r = −0.05, p = 0.87).

**Pan-cancer RB1 loss (`s05`, figure `fig_pancancer_RB1_MTAP_loss.png`).**

| Contrast | Avana | KY (Sanger) |
|---|---|---|
| RB1 loss (78 / 22 lines) vs others | −0.962 vs −1.100; diff +0.139, d = 0.42; Welch p = 0.0009; lineage-stratified permutation p = 0.0003 | −0.919 vs −1.082; Welch p = 0.014; permutation p = 0.12 |
| Positive control: MTAP loss (210 / 55 lines) vs others | −1.290 vs −1.047; permutation p = 0.00005 | −1.398 vs −1.001; permutation p = 0.00005 |

The MTAP contrast shows the pipeline detects a genuine selective dependency of the expected sign in both libraries. The RB1-loss contrast has the opposite sign to the claim in both libraries.

**Is PRMT5 "selective" in breast cancer at all?** Pan-cancer mean −1.091, median −1.104; 95.8 % of lines below −0.5 and 64.8 % below −1. PRMT5 appears in the common-essential control list. Breast lines rank 9th of 30 lineages (mean −1.112), their median percentile in the pan-cancer distribution is 0.51, and 98 % of them are below −0.5. The breast mean common-essential effect (−1.07) is within 0.04 of the PRMT5 effect.

**Genome-wide check.** Fitting the same ER × RB1-expression interaction model to all 18,443 genes in the 47 breast lines, PRMT5 ranks 13,957 by absolute interaction t-statistic (t = 0.33); no ER × RB1 interaction is detectable for it.

**Which markers track PRMT5 dependency in breast lines?** (Spearman, 13 markers, BH-FDR; `breast_PRMT5_vs_RBpathway_markers.csv`): PRMT5 expression ρ = −0.41 (FDR 0.03), CDKN2A copy number +0.38 (FDR 0.03), MTAP copy number +0.37 (FDR 0.03), CCND1 expression −0.33 (FDR 0.07); RB1 expression −0.18 (FDR 0.41), RB1 copy number −0.15 (FDR 0.45), ESR1 0.06 (FDR 0.75). The CDKN2A/MTAP signal is the expected 9p21 co-deletion effect (MTAP loss is a known PRMT5-dependency marker and served as the positive control above); RB-pathway markers other than MTAP/CDKN2A do not reach significance.

**ER-positive lines across all lineages.** Among 24 ESR1-high lines from lineages that also contain ESR1-low lines, PRMT5 effect −1.163 vs −1.092 (lineage-stratified permutation p = 0.29; KY p = 0.32).

### Strength and what is missing

The measurements are **perturbation with controls** (genome-wide CRISPR knockout with non-essential and common-essential normalisation, replicated in two libraries), so the *negative* result is well founded: in the available cell models, PRMT5 is a pan-dependency and neither ER status nor RB1 loss marks a subset with stronger dependency; RB1 loss marks weaker dependency. The specific claim (ER-positive **and** RB-deficient) is untestable directly because DepMap contains no such breast model. What would be needed: ER-positive breast models with confirmed biallelic RB1 loss (or RB pathway inactivation measured functionally, e.g. by E2F activity or RB phosphorylation, which CCLE does not measure), CRISPR or knockdown dose-response in isogenic RB1-null/ER-positive pairs, and — for the drug side — a pemrametostat sensitivity matrix across such models (none is included in the 24Q2 release files). Gene effect also measures the consequence of full knockout, which is not the same as sensitivity to a catalytic inhibitor.

---

## Link 2 — Does pemrametostat bind the human PRMT5 catalytic pocket and inhibit it?

### Drug identity

PubChem CID 90241742 ("pemrametostat", synonyms GSK3326595 / EPZ015938, CAS 1616392-22-3): C24H32N6O3, InChIKey `JLCCNYVTIWRPIZ-NRFANRHFSA-N`. The RCSB chemical component **A1BLM** gives the same InChIKey through three routes computed in `s01`: from the PubChem SMILES with RDKit, from the component's canonical SMILES, and from a molecular graph rebuilt from the component's own atom/bond tables with stereochemistry assigned from the deposited 3-D coordinates. The single stereocentre is (S) in both (`ligand_identity.json`).

### Where the molecule sits

A chemical-identity search of the RCSB was not possible with the API's schema, so I enumerated all 105 entries matching "PRMT5", pulled their non-polymer components and matched component names/InChIKeys locally (`ligands.py`). A1BLM occurs in exactly one entry, **9MGL** (X-ray, 2.25 Å, space group I222; one PRMT5 chain A, residues 13–637, one MEP50 chain B; ligands A1BLM, MTA, 3 sulfate, 7 ethylene glycol, PEG). I did not read the associated publication.

* **Contacts (`ligand_contacts.csv`).** 24 protein residues are within 4 Å of the ligand: Phe577 (1.83 Å), Leu312 (1.87), Phe580 (2.01), Glu444 (2.03), Phe300, Ser439, Lys333, Gln309, Trp579, Leu319, Tyr304, Ser578, Val326, Tyr324, Phe327, Thr323, Val503, Glu435, Ala301, Gly438, Tyr334, Lys329, Leu437, Glu328. Polar contacts ≤ 3.6 Å: ligand O2 … Glu444 OE2 (2.42 Å), ligand O1 … Phe580 backbone N (2.83 Å), ligand N1 … Phe577 backbone O (3.25 Å), ligand O1 … Ser578 O (3.25 Å), plus two waters (3.20, 3.40 Å). MTA, co-purified in the same entry, is 3.01 Å away.
* **Relation to the cofactor site (`pocket_reference_distances.json`).** 6V0N is a human PRMT5:MEP50 entry with the cofactor analogue sinefungin; its PRMT5 chain aligns to 9MGL with 100 % sequence identity over 624 Cα atoms (RMSD 0.66 Å). Pemrametostat comes within 2.97 Å of the amino-acid (methionine) arm of sinefungin, 6.07 Å of the ribose and 9.01 Å of the adenine; no sinefungin atom lies within 2 Å of the ligand. The compound therefore occupies the volume next to the cofactor's methionine arm without displacing the adenosine.
* **Relation to the substrate site.** 4GQB is a human PRMT5:MEP50 entry with a histone H4 peptide whose Arg3 is engaged in a bisubstrate analogue; alignment RMSD 0.67 Å over 625 Cα. Pemrametostat overlaps the H4 Arg3 guanidinium (minimum distance 0.77 Å). It occupies the substrate-arginine position in the catalytic pocket.
* **Burial (`ligand_burial.json`).** With a Shrake–Rupley calculation on the deposited coordinates, 77.3 % of the ligand's solvent-accessible surface (880 of 3,876 Å²) is buried by the protein, similar to MTA (80.5 %). Ligand B-factors average 58.0 Å² versus 44.2 Å² for protein atoms (both high, consistent with a 2.25 Å model).

### Is the ligand supported by the experimental data? (`s02`)

The deposited structure-factor file has 58,476 reflections, but only 24,878 carry a measured amplitude (status o/f; 1,192 in the R-free set); the rest are flagged `x` with no amplitude, and nothing is measured beyond 34.6 Å resolution. I computed structure factors from the coordinates with gemmi (spherical atoms, no bulk-solvent or anisotropic correction) and built maps myself:

* Sanity: my model phases differ from the phases implied by the deposited Hendrickson–Lattman coefficients by 18.4° on average (figure of merit 0.785); my 2mFo−DFc amplitudes correlate 0.92 with the deposited map coefficients on measured reflections. R-work 0.336 / R-free 0.517 without bulk correction — high, reflecting the incomplete data and the crude model.
* **Ligand fit:** real-space correlation 0.459 against my 2mFo−DFc map and 0.468 against the deposited 2mFo−DFc coefficients. For reference, the 929 protein residues have median RSCC 0.486 (10th–90th percentile 0.305–0.646); the ligand sits at the 45th percentile of protein residues, i.e. it is supported as well as a typical residue of this model.
* **Omit map** (ligand removed from the calculated structure factors): +1.63 σ at ligand atoms. The other ligands, which were *not* omitted, give values between −1.49 and +0.29 σ, so the positive density is specific to the omitted ligand.
* **Difference density:** mean −0.18 σ at ligand atoms, no ligand atom below −3 σ.
* **Decoys:** the same ligand model translated by 4–6 Å in eight directions gives RSCC −0.23 to 0.19 (mean 0.019).

### Does the drug produce an interpretable inhibition?

* **Enzymatic inhibition:** no public raw dataset that I am permitted to use reports pemrametostat activity on PRMT5 (ChEMBL, BindingDB, PubChem BioAssay and DrugBank were excluded by the task rules). No Ki/IC50 is claimed here.
* **Cellular perturbation (`s07`, GSE209753):** HTSeq gene counts for A375 cells treated with 500 nM GSK3326595 or DMSO for 72 h (two replicates each), with palbociclib as a comparison arm. 297 genes change by more than 2-fold (8 by more than 4-fold) under pemrametostat versus 1,043 (71) under palbociclib; the two fold-change vectors correlate at 0.59. PRMT5 transcript itself rises 0.42 log2. With two replicates I claim no per-gene p-values, the series has no PRMT5-knockdown comparator, and only gene-level counts are available (no intron counts, so intron retention — the characteristic PRMT5-loss splicing readout — cannot be computed). This shows the compound is bioactive in cells at 500 nM but does not tie the response to PRMT5.

### Strength and what is missing

* **Binding to the human PRMT5 catalytic pocket: direct measurement** (X-ray co-structure, ligand identity verified chemically, pose consistent with both the substrate and cofactor sites, density consistent with the rest of the model, decoy controls near zero). Limits: 2.25 Å resolution, only 43 % of reflections measured, ligand B-factors above the protein average, and the map statistics are modest in absolute terms (protein RSCC median 0.49).
* **Inhibition: weak / incomplete.** The pose is interpretable (substrate-competitive, abutting the cofactor), but interpretability of a pose is not a measurement of inhibition. What is missing: a raw enzymatic dose-response (PRMT5/MEP50 methyltransferase assay with a methyl-accepting substrate) or a cellular pharmacodynamic readout (loss of symmetric dimethyl-arginine, or intron retention in drug-treated versus PRMT5-knockout cells in the same background). Molecular docking or MD were not performed (AutoDock VINA could not be installed in this environment), and would in any case only be a prediction next to the co-structure.

---

## Methods and controls in brief

| Step | Script | Control |
|---|---|---|
| Ligand identity (three InChIKey routes, stereo from 3-D) | s01 | PubChem vs PDB chemical component |
| Pocket location by superposing human cofactor- and substrate-bound entries | s01 | 100 % sequence identity and < 0.7 Å Cα RMSD required; a non-human entry (4G56, 85 % identity) was rejected |
| Density fit from deposited structure factors | s02 | protein-residue RSCC distribution, other ligands, ligand-omitted map, translated decoys |
| Surface burial | s06 | co-purified MTA |
| ER / RB1 groups, Welch tests, OLS with interaction, lineage-stratified permutation | s04, s05 | common-essential and non-essential control genes per group; independent KY library; MTAP-loss positive control; genome-wide interaction ranking |

## Files

`/app/analysis/s01_structure_identity.py`, `s02_structure_density.py`, `s03_depmap_load.py`, `s04_depmap_dependency.py`, `s05_depmap_context_controls.py`, `s06_ligand_burial.py`, `s07_geo_perturbation.py`, `s08_figures.py`; tables in `/app/analysis/tables/`, figures in `/app/analysis/figures/`, logs in `/app/analysis/logs/`.
