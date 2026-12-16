# Human TNIK, IPF and rentosertib: what the measurements establish

**The full chain is only partly established.** Several lung datasets associate IPF with *lower* TNIK RNA, with a clear counterexample. TNIK RNA also falls during experimentally induced fibroblast activation. Lung function tracks TNIK in one large subgroup but replication is weak. These results do not establish that TNIK activity drives fibrosis. In contrast, the human TNIK–rentosertib crystal provides direct physical evidence of binding. The pose strongly predicts exclusion of ATP; it does not measure inhibition kinetics.

## Lung association

I joined GEO series matrices to exact platform gene symbols, using the submitted normalized values, averaging available probes per gene within sample. For GPL17586 I used the first gene assignment. I used only IPF (including explicit UIP/IPF) and designated controls, excluding other ILDs, mixed diagnoses and COPD. GSE24206 lobes were averaged by subject suffix before inference. For GSE150910 I matched all count columns by sample name and divided gene counts by sample median ratios to gene geometric means over 12,319 genes positive in every sample, then took log2(normalized count + 0.5). Normalization included CHP, contrasts did not.

Case minus control means in study units, with two-sided 95% HC3 robust t intervals from separate regressions. COL3A1 is a positive tissue control. Magnitudes across platforms are not interchangeable.

|GEO / platform|IPF : control|TNIK difference [CI]|COL3A1 difference|
|---|---:|---:|---:|
|150910 RNA-seq|103 : 103|−0.599 [−0.764, −0.434]|+2.295|
|47460 GPL14550|122 : 91|−0.332 [−0.432, −0.232]|+2.113|
|47460 GPL6480|38 : 17|−0.560 [−0.795, −0.324]|+2.216|
|32537 GPL6244|119 : 50|−0.097 [−0.203, +0.010]|+1.617|
|53845 GPL6480|40 : 8|−0.230 [−0.426, −0.033]|+1.521|
|24206 GPL570|11 : 6|−0.258 [−0.459, −0.057]|+1.627|
|110147 GPL6244|22 : 11|**+0.544 [+0.248, +0.839]**|+3.073|

GSE150910 adjusting for age, sex, smoking, institution, biopsy/explant and batch gave −0.627 [−0.828, −0.426] (191 complete cases); excluding LTRC still gave −0.593 [−0.942, −0.245] (89). With age, sex, smoking and plate, substituting log2(CPM + 0.1) gave −0.570. In GSE47460 age/sex/smoking adjustment gave −0.323 and −0.548; adding DCN, PTPRC, PECAM1 and EPCAM as imperfect cell-mixture proxies attenuated these to −0.190 and −0.229 (second interval includes zero). In GSE32537 the corresponding estimate shifted from −0.194 to +0.106. These markers may themselves change in disease; adjustment cannot isolate cell-intrinsic effects.

I found 85 overlapping ID prefixes (first eight title characters) between selected GSE32537 and GSE47460 samples. Removing matches from GSE32537 left 34 cases and 50 controls, difference −0.242 [−0.414, −0.071]. Other overlap cannot be ruled out; I did not pool series as independent. GSE47460 had already collapsed probes by signal, retaining A_24_P350576. In GSE53845 that probe gave −0.369 versus −0.090 for A_23_P135568. All four GSE24206 probe estimates were negative but two intervals included zero. The opposite GSE110147 result used the same 8092095 probe as GSE32537, so platform alone cannot explain heterogeneity. **Moderate, converging association; no universal direction or evidence of increased kinase activity.**

## Severity within IPF

Spearman correlations with percent-predicted pre-bronchodilator FVC and percent-predicted DLCO, omitting unavailable outcomes separately. Positive means lower RNA accompanies poorer function. Holm correction covers all six rank tests.

|Series/platform|FVC: n, rho, adjusted p|DLCO: n, rho, adjusted p|
|---|---|---|
|47460/14550|119, 0.435, 4.47×10⁻⁶|110, 0.305, 0.00597|
|47460/6480|38, 0.055, 1|35, 0.254, 0.566|
|32537/6244|117, 0.091, 0.990|99, −0.006, 1|

In GPL14550, adjusting for age, sex, smoking and the four mixture proxies still gave +16.85 [9.09, 24.60] FVC and +13.30 [1.39, 25.22] DLCO percentage points per expression unit. In GSE24206 advanced explants versus early biopsies gave −0.092 [−0.320, +0.137] (5 vs 6 donors), confounded with procurement. **Limited association with functional impairment.** Neither physiology nor procurement is a direct scar score. A reproducible fibrosis gradient needs matched quantitative histology or CT fibrosis burden; progression needs repeated measurements.

## Fibroblast activation

GSE129164 pairs 24 h TGF-β1 with unstimulated lung fibroblasts by donor label (NL-59/NL59 harmonized). TNIK probe TC03001998.hg.1 fell in all ten pairs, mean −0.974 (paired t 95% CI −1.423 to −0.524; exact two-sided sign-flip p=0.00195). Means were −0.680 in five controls and −1.268 in five IPF donors. Baseline IPF minus control was +0.281 (Welch p=0.585). COL1A1, ACTA2 and SERPINE1 rose by 2.570, 2.999 and 5.107; reference RPLP0 changed slightly (−0.088). TNIK change did not clearly scale with mean change of COL1A1, COL3A1, POSTN, FN1, ACTA2 and SERPINE1 (rho −0.285, p=0.425).

In GSE135065 all three TNIK probes declined at 24 h in both groups. IPF means untreated → 24 h → 5 days were 6.503 → 5.027 → 6.134, normal 6.555 → 5.972 → 5.643. IPF ACTA2 remained high at day 5 (9.142 vs 6.534 untreated) despite TNIK rebound. Three arrays per condition; descriptive because replicate labels alone do not prove independent donors. **Controlled perturbation of the stimulus**, not of TNIK. To establish necessity, compare TNIK loss with matched non-targeting controls and rescue with wild-type versus kinase-inactive TNIK, measuring protein/activity, matrix deposition, contraction and viability. RNA direction alone cannot predict the effect of inhibiting the protein.

### Tissue fibroblasts are not equivalent to acute stimulation

In GSE135893 I extracted raw Matrix Market rows by gene and joined unique barcodes to the supplied cell annotations (114,396 matches). I pooled all fibroblast-labelled types including myofibroblasts by Sample_Name, combining libraries and dividing summed TNIK by summed nCount_RNA in millions. Median CPM was 22.41 in 12 IPF donors vs 19.53 in 9 controls (Mann–Whitney p=0.455); requiring ≥10 cells left 9 vs 6, p=0.776. HAS1 High fibroblasts came from just one IPF donor. Cells are not replicates.

Across 20 donors with both states, myofibroblasts had higher median TNIK CPM than other fibroblasts (25.18 vs 7.21; paired Wilcoxon p=0.055). The activation control (mean log2 CPM of COL1A1, ACTA2, COL3A1, POSTN, FN1 with 0.5 count added and library size +1) clearly separated states (11.25 vs 8.31, p=0.000019). TNIK p varied from 0.040 to 0.077 requiring ≥5 or ≥10 cells per state. Exploratory, sparse and threshold-sensitive: **suggestive enrichment in a tissue state, no clear fibroblast-wide disease effect**. Comparing distinct states in situ does not measure a time course in the same cells. The bulk decrease cannot be assigned specifically to fibroblasts.

## Rentosertib and human TNIK

**Direct binding in a crystal, strong evidence.** I obtained [PubChem CID 164938183](https://pubchem.ncbi.nlm.nih.gov/compound/164938183) as SDF by name and queried PDBe structural mappings for human UniProt Q9UKE5. In [8ZML](https://www.ebi.ac.uk/pdbe/entry/pdb/8zml) both chains map to residues 10–312. All 299 and 298 observed standard-residue Cα identities matched the human FASTA by author numbering. I rebuilt A1D8H from deposited atoms and bond orders. Both it and the SDF gave 36 heavy atoms, 40 bonds and RDKit standard InChIKey `ZVDNXHUSIKGTSF-UHFFFAOYSA-N`. The imidazole hydrogen placement differs in canonical SMILES; the standardized match does not resolve that tautomer.

The X-ray model is at 2.489 Å with Rwork/Rfree 0.2556/0.3263. For each ligand I sampled the PDBe full-cell map by periodic trilinear interpolation after standardizing grid values. Median densities were 2.15 and 1.98 σ; 35/36 and 31/36 atoms exceeded 1 σ. None of 1,000 random rigid translations of 4 Å per copy equalled the observed median. Difference density at sampled atoms stayed between −2.22 and +2.30 σ. Deposited validation XML independently of my interpolation reports ligand RSCC 0.930/0.903 but bond RMSZ 2.71/2.70. The substantial free R, geometric outliers and weaker peripheral density counsel against fine pose claims. These are model-phased maps, not omit maps; translations check localization, not statistical independence. Occupancy modeled at unity and two copies in one crystal are neither affinity measurements nor independent experiments.

**ATP-site exclusion: strong structural prediction.** Ligand O01 is 3.04/3.19 Å from Cys108 backbone N. I fitted [7XZR](https://www.ebi.ac.uk/pdbe/entry/pdb/7xzr) TNIK with bound ANP (ATP analogue) onto each 8ZML chain by least-squares rotation/translation of common Cα atoms within 9 Å of ANP, without fitting either ligand. Across all chain combinations, 43–54 paired positions gave 0.95–1.14 Å RMSD. Between 15 and 18 drug heavy atoms came within 2 Å of ANP atoms, including extensive adenine overlap. Whole-domain fits still gave 16–18. Thus the observed poses cannot coexist; this is much stronger than docking but does not measure turnover.

**ATP-competitive inhibition remains unestablished kinetically.** I obtained no raw ATP-by-rentosertib initial-rate series. A compound-to-assay ID listing is not evidence of activity; I did not use curated activity values. Neither potency, selectivity nor a solution Kd follows from the crystal. The decisive dataset would measure replicated human TNIK initial rates over ATP spanning its Km and a drug dilution series at fixed peptide and controlled free Mg, with vehicle, no-enzyme, interference and known competitive controls. Verify linear rates and reversibility, exclude aggregation and tight-binding depletion or model it, and confirm with an orthogonal product readout. Fit all rates jointly to `v = Vmax A / (Km (1 + I/Ki) + A)` versus mixed, noncompetitive and uncompetitive alternatives. Look for a common Vmax, increasing apparent ATP Km, rescue at high ATP, identifiable Ki with uncertainty and adequate residuals. A single IC50 cannot decide this. A solution binding titration and cellular engagement plus drug-resistant rescue would separately connect physical occupancy to fibroblast effects.

## Audit trail

Under `/app/analysis`, `urls` records retrieval paths including exploratory attempts. The disease analyses use `extract.py` → `lung.py`, `sensitivity.py`, `fibro.py` and their CSV and text outputs (`extracted`, `lung.out`, `sensitivity.out`, `fibro.out`). `singlefetch.py` identifies the full GSE135893 matrix; `stream.sh` extracted the seven rows into `sparse` from a range-assembled gzip stream with successful CRC check. To regenerate from a fresh full download use `gzip -dc matrix.gz` in place of `python stream.py | gzip -dc` in that script. `sc.py` runs on the retained subset and annotations. `structure.py` → `structure.out` uses the two mmCIFs, `tn.fa`, `rent.sdf`, `map.ccp4` and `diff.ccp4`; refinement and validation fields are in `8zml.cif` and `validation.xml`. Reported intervals and p values outside the Holm family are nominal. These are retrospective dataset checks, not a systematic search proving that other measurements do not exist.
