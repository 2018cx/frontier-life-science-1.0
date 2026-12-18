# TNIK in idiopathic pulmonary fibrosis and engagement by rentosertib

## Conclusion

The two links have very different strengths.

**Rentosertib directly engages the human TNIK kinase domain in a deposited crystal structure, and the pose has a clear ATP-competitive interpretation.** This is direct structural measurement, not a docking result. Rentosertib occupies the adenine end of the ATP site, makes the same backbone contact as the adenine ring of ATP, lies next to the gatekeeper and the conserved catalytic lysine, and overlaps adenosine in two independently deposited nucleotide-bound TNIK structures. The remaining deficit is functional: the raw structural evidence demonstrates binding and an ATP-site pose, but not a measured enzyme-inhibition mechanism. Direct kinetic competition is therefore a prediction from structure rather than a measured result here.

**The disease–target link is much weaker.** TNIK is transcribed in IPF lung tissue and in primary human lung fibroblasts, but whole-tissue direction is not reproducible: one large case–control cohort has lower TNIK mRNA in IPF, another paired-region cohort has no IPF effect, and neither objective lung-function measure supports higher TNIK in worse disease. A small primary-fibroblast dataset has a borderline higher TNIK signal in IPF cultures. TNIK also changes in the same direction as a transcriptional activation score during a controlled transition to senescence, but that association is fragile and does not establish that TNIK activates fibroblasts. No TNIK-specific genetic perturbation with activation controls was available in the analyzed data. Thus the evidence supports disease association and a tentative context-specific relationship to fibroblast state, not a causal role in fibroblast activation.

## Data and analysis

I used deposited count matrices, sample records, coordinates, and validation data. No target annotation, mechanism, connectivity, or activity aggregator was used to set a conclusion. PubChem was used only to resolve the name `rentosertib` to a chemical structure. PubChem bioassay summaries encountered during exploration pointed back to an excluded ChEMBL record and excluded publication metadata; I did not use them, removed those files, and no result from them appears in this report.

### IPF tissue

**GSE150910.** The deposited gene-level count file contains 103 IPF and 103 control lung samples, in addition to a separate chronic hypersensitivity-pneumonitis group that I excluded. I summed all deposited gene counts to obtain library size and analyzed `log2(CPM + 0.5)`. The primary model compared IPF with control; a sensitivity model additionally adjusted for biopsy versus explant, ever smoking, age, sex, sequencing batch, and institution, with heteroskedasticity-robust HC3 standard errors.

**GSE213001.** This deposit contains 61 IPF samples from 20 donors and 40 non-diseased-control (NDC) samples from 14 donors with paired upper-apex and lower-base lung regions. I used the deposited raw count matrix, identified TNIK as Ensembl gene `ENSG00000154310`, and again transformed raw counts to `log2(CPM + 0.5)`. Because a donor contributes multiple regions, IPF versus NDC models adjusted for region and clustered standard errors by donor. To avoid pseudoreplication, objective severity analyses aggregated regions to one value per donor. I correlated donor-mean TNIK expression with forced vital capacity (FVC) percent predicted and diffusing capacity (DLCO) percent predicted. Implausible fractional entries such as `0.92` for a percent-predicted value were treated as missing rather than rescaled.

### Primary lung fibroblasts

**GSE328392.** I analyzed the deposited raw-count-scale h5ad file containing untreated primary human lung fibroblast cultures. Some entries are fractional count-scale estimates from the upstream dataset; I retained them without rounding. I selected the original untreated cultures and excluded the later time-course experiments that repeat a subset of cell lines. The proliferating baseline contains 16 biological cultures, nine from IPF lines and seven from normal lines. It also contains paired proliferating and ionizing-radiation-associated senescent cultures for 16 lines, allowing within-line state comparisons.

TNIK expression was normalized as `log2(CPM + 1)`. To measure activated fibroblast state without using TNIK, I formed a composite from 18 canonical transcripts: collagens `COL1A1`, `COL1A2`, `COL3A1`, `COL5A1`, `COL8A1`; contractile genes `ACTA2`, `TAGLN`, `MYL9`, `TNS1`, `TYMP`; and matrix-remodeling genes `FN1`, `POSTN`, `TNC`, `CCN2`, `COMP`, `FAP`, `THBS1`, `LOX`. Each marker was standardized before averaging. This composite is a transcriptional proxy. It is not a validated myofibroblast phenotype measured by protein, contraction, or extracellular matrix deposition.

### TNIK and rentosertib

I resolved the drug through PubChem CID 164938183. Its formula, connectivity, and InChIKey match PDB chemical component `A1D8H`; the component's preferred name is rentosertib and its synonym is `INS018_055`. The matched InChIKey is `ZVDNXHUSIKGTSF-UHFFFAOYSA-N`.

The direct complex is PDB **8ZML**, an X-ray structure at 2.489 Å resolution of human TNIK (UniProt `Q9UKE5`) with rentosertib. I parsed all coordinates from the deposited mmCIF and ligand fit statistics from 8ZML's deposited validation report. I aligned TNIK C-alpha coordinates from 8ZML to independent nucleotide-bound TNIK structures 7XZR (AMPPNP) and 8WM0 (adenosine), then calculated atom overlap and residue-contact overlap in the common frame. I also calculated ligand-to-protein polar contacts using a 3.5 Å heavy-atom cutoff. These geometric comparisons do not estimate binding free energy. Docking was unnecessary once the deposited experimental complex was available.

The scripts, complete numeric output, input hashes, and retrieved metadata are under `/app/analysis/`. Principal outputs are `disease_bulk_results.json`, `fibroblast_activation_results.json`, `tnik_rentosertib_structure.json`, `drug_identity_match.json`, and `input_sha256.txt`.

## Disease–target link

### Whole-tissue association

The two tissue cohorts do not give a consistent positive IPF–TNIK association.

In GSE150910, median raw TNIK counts were 224 in IPF and 387 in control. Mean normalized expression was 3.044 and 3.587 log2 CPM, respectively: IPF was **0.543 lower** (unadjusted HC3 estimate −0.543, 95% CI −0.708 to −0.377, p = 1.3×10⁻¹⁰). Adjustment for sample type, smoking, age, sex, batch, and institution gave a nearly identical estimate, **−0.556 log2 CPM** (95% CI −0.755 to −0.357, p = 4.1×10⁻⁸). This is a clear association in the deposited measurements, but its direction is opposite to the hypothesis that increased TNIK marks IPF. It is also observational and potentially affected by tissue composition and residual site or sampling differences.

GSE213001 does not reproduce a disease enrichment. Mean TNIK expression was 5.202 log2 CPM in IPF and 5.321 in NDC. After adjusting for lung region and clustering by donor, the IPF estimate was **−0.120 log2 CPM** (95% CI −0.318 to 0.078, p = 0.234). The disease-by-region interaction was small and uncertain (+0.048 log2 CPM for IPF base relative to apex, p = 0.760). Among 19 IPF donors and 12 NDC donors with both regions, the mean base-minus-apex change was 0.024 log2 CPM in IPF and 0.061 in NDC (Welch p = 0.854; Mann–Whitney p = 0.700). There is therefore no fibrotic lower-lobe enrichment of TNIK mRNA detectable in this design.

This evidence is **association evidence with discordant direction**, not causal evidence. TNIK is expressed in both cases and controls; these results do not justify saying that TNIK is absent from IPF lung.

### Severity

GSE213001 supplies objective clinical severity measures. Across 18 IPF donors with a plausible FVC value, TNIK correlated **positively** with FVC percent predicted (Pearson r = 0.440, p = 0.067; Spearman ρ = 0.431, p = 0.074). Higher FVC means better lung function, so this trend runs against greater TNIK expression in more severe disease. Across 15 donors with DLCO, the correlation was essentially null (Pearson r = −0.092, p = 0.744; Spearman ρ = 0.034, p = 0.904).

The deposited severity-category means do not show a monotonic increase either: moderate 5.233, severe 5.131, and advanced 5.197 log2 CPM. These categories are small and have no stated common ordinal scale, so the physiological correlations are more informative. The data are compatible with no severity association or a weak opposite trend, not with a demonstrated positive severity gradient.

### Fibroblast association and controlled state change

The cell-specific culture dataset changes the picture slightly. In the 16 baseline untreated primary fibroblast cultures, mean TNIK was 6.178 log2 CPM in IPF and 5.739 in normal cells, a **+0.439 log2 CPM** IPF–normal difference. The Welch p value was 0.050, the two-sided Mann–Whitney p value was 0.071, and an exact two-sided label permutation with 9 IPF and 7 normal labels gave p = 0.063. This is a weak, borderline fibroblast-specific signal in a small set of cultured lines. It does not resolve the two discordant tissue cohorts.

At baseline, TNIK did not track the activation composite: Pearson r = 0.149, p = 0.581; Spearman ρ = 0.115, p = 0.672. After adjusting for IPF status, TNIK changed by −0.244 log2 CPM per standard deviation of the activation score (HC3 SE 0.262, p = 0.352).

The paired proliferating-to-senescent transition gives a stronger but fragile result. Across 16 biological lines, the change in TNIK correlated with the change in the activation composite: Pearson r = 0.742, p = 9.9×10⁻⁴; Spearman ρ = 0.779, p = 3.7×10⁻⁴. This comparison control-links two within-line measurements and removes stable line-to-line differences. It weakens under the two small-sample adjustments: adding IPF status and using HC3 errors gave a slope of 0.549 with p = 0.106, while a paired culture model controlling for cell line and state estimated 0.583 log2 CPM per activation SD with p = 0.085. The unadjusted co-variation is therefore suggestive, but effect-size uncertainty and diagnosis heterogeneity make the controlled result inconclusive.

This is an **observational association within a perturbation of fibroblast state**. The experiment changes proliferating fibroblasts into a senescence state; it does not perturb TNIK. It cannot determine whether TNIK drives any part of the transcriptional change, and it is not a myofibroblast differentiation experiment.

### Missing disease–target evidence

A causal disease–target claim would require an intervention on TNIK itself in relevant human IPF fibroblasts, such as CRISPR knockout or reproducible knockdown, followed by an activation endpoint that is independent of TNIK mRNA, such as ACTA2 and collagen protein, matrix deposition, or contraction under TGF-beta or mechanical-stiffness stimulation. Matched non-target and rescue controls are needed to rule out off-target effects. Tissue evidence would additionally benefit from UIP extent or longitudinal FVC/DLCO in a larger donor cohort, protein and phosphoprotein measurements, and colocalization in myofibroblast-rich regions. Those observations are not supplied by the deposited transcript datasets analyzed here.

## Target–drug link

### Direct complex and ligand fit

PDB 8ZML directly records the human TNIK kinase domain with rentosertib in two protein chains. Each copy contains all 36 heavy atoms of rentosertib at occupancy 1.00. The crystallographic validation report gives ligand real-space correlation coefficients of **0.930** and **0.903** and real-space R values of 0.089 and 0.119. Those statistics show that the deposited rentosertib model is well supported by the experimental electron-density map, in two independent copies.

There is a real limitation in the coordinate model: the validation report gives ligand bond RMSZ values of 2.71 and 2.70 and angle RMSZ values of 1.59 and 1.51. That is evidence of strained or locally distorted ligand geometry. It argues for caution about exact atomic positions and bond lengths even though the high map correlation, full occupancy, repeated pocket placement, and concordant ATP-site contacts support the presence and placement of rentosertib.

### ATP-site interpretation

Alignment of 8ZML to 8WM0, which contains adenosine in TNIK, gives C-alpha RMSDs of 1.08 Å and 0.97 Å for the two 8ZML copies over 298 residues. In that shared frame, **16 of 19 adenosine heavy atoms** in one comparison and **17 of 19** in the other lie within 2.0 Å of a rentosertib heavy atom. Rentosertib–adenosine centroid distances are 1.56 Å and 1.87 Å. This is direct spatial overlap with the ATP adenine/ribose region.

Alignment to 7XZR with AMPPNP gives backbone RMSDs of 1.29 Å and 1.15 Å. Eighteen of 31 and 19 of 31 AMPPNP heavy atoms, respectively, lie within 2.0 Å of rentosertib. The residue-contact Jaccard overlap at 4.5 Å is 0.52 and 0.55. The incomplete overlap is expected: the nucleotide's phosphate chain extends through the phosphate-binding region while rentosertib instead extends into the inhibitor pocket. Rentosertib is thus an ATP-site binder, not a full ATP analog in size or shape.

The residue geometry explains why this is interpretable as competitive inhibition:

- **Cys108 is the hinge anchor.** Its backbone nitrogen is 3.04 Å from the rentosertib carbonyl oxygen `O01` in chain A and 3.19 Å in chain B. In the nucleotide structures, the same Cys108 backbone nitrogen contacts adenine `N1` at 3.06 Å in 7XZR and 3.32 Å in 8WM0. Rentosertib therefore places a carbonyl acceptor in the position normally occupied by an adenine hinge-contact acceptor.
- **Met105 is the gatekeeper.** Its sulfur contacts a rentosertib nitrogen at 3.44 and 3.45 Å, while it also contacts the ATP adenine exocyclic nitrogen at 3.44 Å in 7XZR. Rentosertib sits beside the residue that controls access to the deeper ATP pocket.
- **Lys54 is the conserved ATP-position lysine.** UniProt annotates Lys54 as an ATP-binding residue. Its terminal nitrogen contacts rentosertib at 3.37 and 3.40 Å; in 7XZR it is also within 2.83–3.33 Å of AMPPNP atoms. Rentosertib therefore occupies the electrostatic neighborhood used to stabilize nucleotide phosphate.

Rentosertib contacts 25 protein residues within 4.5 Å in chain A and 23 in chain B, with nearly the same contact core in both copies. Together with the atom overlap and conserved hinge contact, this is strong evidence for a reversible-looking ATP-site binding pose. The deposited structure does not itself distinguish a rapid-equilibrium competitive inhibitor from a slow-onset, covalent, or other noncompetitive mechanism, nor does it measure potency or selectivity.

### Missing target–drug evidence

An inhibition mechanism expressed as functional enzyme competition is still a **structural prediction**. Direct proof requires independent human TNIK kinase assays at at least two ATP concentrations, ideally several concentrations used to fit initial-velocity inhibition and compare competitive, noncompetitive, and uncompetitive models. A competitive fit should recover a common ATP-independent Ki with IC50 increasing with ATP concentration. A solution binding measurement such as SPR or ITC with independent replicates would address direct affinity without relying on crystallographic ordering, and a cellular TNIK target-engagement measurement would connect the biochemical site to living IPF fibroblasts. None of those functional measurements is present in the raw data analyzed here.

## Overall assessment

| Proposed link | Strongest result from this analysis | Evidence level |
|---|---|---|
| TNIK is associated with IPF whole lung | Lower in 103 IPF versus 103 controls in GSE150910; no difference in paired-region GSE213001 | Association only, with discordant direction |
| TNIK tracks fibrosis severity | No positive association: FVC correlation is modestly positive (r = 0.44, p = 0.067); DLCO is null | No supportive association |
| TNIK is associated with activated fibroblasts | Borderline elevation in cultured IPF fibroblasts; baseline activation correlation null; state-change correlation strong but model-dependent | Weak association; perturbation association, not causality |
| TNIK perturbation causes fibroblast activation | No TNIK-specific perturbation and activation controls were analyzed | Missing |
| Rentosertib binds human TNIK kinase domain | Two full-occupancy complexes in 8ZML with high ligand map correlation | Direct structural measurement |
| Rentosertib can act by ATP competition | Adenosine-region overlap and the same Cys108, Met105, and Lys54 contacts as ATP/analogs | Strong structural mechanism prediction; direct enzyme kinetics missing |

The target–drug link is established at the level of direct structural engagement and a well-supported competitive-site interpretation. The disease–target link remains an association result: tissue expression is inconsistent across cohorts, severity does not show the expected trend, fibroblast-specific evidence is small and borderline, and there is no causal perturbation. The full triplet therefore has a strong rentosertib–TNIK structural link but an incompletely established disease-role and inhibition-mechanism chain.
