# BUB1 in malignant pleural mesothelioma and engagement by BAY-1816032

**The full chain is not established.** BUB1 disruption reduces competitive fitness in MPM cultures. The screens do not establish preferential dependence over normal mesothelium or mediation by checkpoint failure or aneuploidy. **BAY-1816032 is a preclinical compound.** Its binding to the human BUB1 kinase domain is directly supported by diffraction data. Nucleotide exclusion is a compelling structural prediction; catalytic inhibition and its magnitude remain unmeasured here.

## Disease–target: perturbation with controls

I used [DepMap 24Q4 Public](https://api.figshare.com/v2/articles/27993248), specifically [Avana raw counts](https://ndownloader.figshare.com/files/51064568), AvanaGuideMap, ScreenSequenceMap, Model and the two Achilles essential/nonessential control lists. I took 21-day untreated, QC-passing Avana replicates accepted for the combined screen. The pleural mesothelioma disease label selected 36 replicates from 20 models with distinct patient IDs. I used the model as the unit of inference.

I retrieved count rows by guide sequence using HTTP byte ranges, including neighboring rows around the genes below and the first 600 data rows for background. After deduplication and restricting to single-alignment guides marked UsedByChronos, 1,214 guides remained. For each replicate I calculated log2[(endpoint+1)/(batch plasmid+1)] and subtracted the median across sampled guides. I averaged replicates per guide and took the median across guides per gene. This is a targeted reanalysis, not a genome-wide normalized or copy-number-corrected score. Background selection by sequence can bias centering; paired contrasts cancel the shared offset.

| MPM readout | Result |
|---|---:|
| Median BUB1 score | −0.823 |
| Median of within-model nonessential controls (39 guides) | +0.178 |
| Median of within-model common essential controls (97 guides) | −1.186 |
| Individual BUB1 guide medians | −0.729, −1.355, −0.109, −0.766 |
| Range of cohort medians omitting one BUB1 guide at a time | −0.963 to −0.706 |

BUB1 scored below nonessential controls in every MPM model (two-sided paired Wilcoxon p=1.91×10⁻⁶). Three guides depleted in every model; the weak guide depleted in 13/20. This supports loss of competitive fitness, which could reflect slower growth or death. Multiple guides mitigate individual off-target effects but cannot rule out locus-specific cutting toxicity. No rescue was measured.

**Selectivity remains open.** Among 1,023 other models, 97.0% also had negative scores; the median was −0.583 (two-sided Mann–Whitney comparison with MPM p=0.068). In linear regression adjusting for plasmid batch and each model's essential and nonessential control medians, the MPM coefficient was −0.046 log2 units (HC3 95% CI −0.137 to +0.044; p=0.317). This gives little evidence of unusual sensitivity across this panel. It does not establish equivalence. The 12 models labeled non-cancerous included HA1E, prostate and RPE1 lines; none was identified as normal mesothelium. A decisive contrast requires parallel perturbation in proliferating primary pleural mesothelial cultures from multiple donors and MPM lines, with comparable target depletion, growth-rate correction and guide-resistant rescue.

## Checkpoint and aneuploidy: associations only

I compared BUB1 with the mean score of MAD1L1, MAD2L1, BUB3, BUB1B and TTK, excluding BUB1 itself. Their respective MPM medians were +0.027, −2.268, −2.261, −1.650 and −1.193. Checkpoint co-depletion was appreciable (Spearman ρ=0.704, nominal p=0.000535), but similar to a broader mitotic comparison (PLK1, CDK1, KIF11 mean, ρ=0.656). BUB1 tracked common essential controls even more closely (ρ=0.824). After residualizing both ranks on the rank of common essential depletion, checkpoint and mitotic correlations were −0.157 and −0.149. General screen sensitivity or shared growth biology can explain much of the pattern; adjustment could also remove genuine shared biology.

I linked the released OmicsSignaturesProfile **Aneuploidy** covariate via default DNA ProfileID, not an inferred karyotype from the guide counts. Among 19 MPM models with data, ρ=−0.164 (p=0.502; partial ρ=+0.023). In 814 other models the weak inverse association (ρ=−0.096, p=0.0059) also attenuated (partial ρ=−0.030). These exploratory tests have limited power within MPM. Baseline imbalance is not a readout of new chromosome segregation errors.

To establish mediation, measure checkpoint arrest and mitotic timing, segregation errors and subsequent daughter-cell fate after BUB1 loss, then compare wild-type and kinase-dead rescue. Matched cells differing in chromosome imbalance would test whether pre-existing aneuploidy modifies dependency. Whole-gene loss also removes scaffold functions; it cannot stand in for catalytic inhibition.

## Target–drug: direct structural measurement

I regenerated the InChIKey from [PubChem CID 118958833](https://pubchem.ncbi.nlm.nih.gov/compound/118958833) connectivity with RDKit. It matches [PDB component CVQ](https://files.rcsb.org/ligands/download/CVQ.cif): `QVOGVAVHOLLLAZ-UHFFFAOYSA-N`. [6F7B](https://files.rcsb.org/download/6F7B.pdb) is a 2.00 Å X-ray model. Its chain A maps to human [O43683](https://rest.uniprot.org/uniprotkb/O43683.json); all 289 modeled Cα positions in the annotated 787–1085 kinase region matched the reference. CVQ at A1101 contacts Lys821 NZ to N1 at 3.10 Å and Tyr869 backbone N to N33 at 2.94 Å.

I recalculated an approximate ligand-omit difference map from [measured amplitudes](https://files.rcsb.org/download/6f7b-sf.cif) with Gemmi. I removed CVQ, computed model phases and amplitudes by FFT, least-squares scaled amplitudes in 30 resolution bins and transformed unweighted (Fo−Fc) with model phases using 25,251 reflections at 1.99–6 Å. At all 39 ligand atom positions the difference exceeded three map standard deviations (median 5.84, minimum 3.48). Repeating with ligand included gave median 0.048 and no positions above three. The deposited validation XML gives ligand RSCC 0.954 and RSR 0.061. This is strong support for occupancy in the crystal. The omit calculation retains refined surroundings and model phases, without re-refinement or bulk-solvent fitting; validation uses the same experiment. Neither provides solution affinity or cellular occupancy.

**Inhibition: mechanistic prediction.** Independently superposing each ADP-bound chain of [5DMZ](https://files.rcsb.org/download/5DMZ.pdb) by least squares on 286 shared kinase Cα positions gave RMSDs of 1.24 and 1.27 Å. In both fits, 17 of 27 ADP heavy atoms came within 2 Å of CVQ, with closest separation about 0.51 Å. The observed poses are sterically incompatible. This predicts blockade of nucleotide binding, but ADP overlap alone cannot establish ATP-competitive kinetics. I did not obtain raw catalytic rates. Resolving this requires replicated initial-rate curves across inhibitor and ATP concentrations with active human BUB1, substrate, vehicle, no-enzyme and readout-interference controls, and comparison of competitive and alternative kinetic fits. Cellular engagement and rescue by an inhibitor-resistant active allele would be needed to attribute an MPM drug phenotype to BUB1.

## Audit trail

From `/app/analysis`, run `python test.py panel.csv` (retained count extracts `baseline.csv`, `panel.csv`; results `screen.out`, `scores.csv`, `guide.csv`) and `python structure.py` (`struct.out`). `fig` records file IDs and checksums; `panel.py` and `ranges.py` document count extraction. Only the extracted counts, not partial whole-file downloads or released gene-effect scores, enter the screen calculation.
