# PRMT5–ER+/RB-deficient breast cancer and pemrametostat: an evidence audit

## Verdict

**The full chain is not established by the public measurements I could retrieve and analyze with adequate mapping and controls.**

| Link | What the measurements support | Strength reached | What is not established |
|---|---|---|---|
| ER-positive, RB-deficient breast cancer – PRMT5 | CRISPR knockout depletes PRMT5-sensitive growth in breast-cell models in pooled screens, but public screen coverage of the exact co-stratum is inadequate to demonstrate *selectivity*. | Pooled perturbation, with screen/control QC; not a validated context-specific dependency or clinical causal link. | A positive, controlled parental-versus-RB-loss interaction on cell growth, causally attributable to PRMT5 rather than off-target cutting/general sickness. |
| Human PRMT5 pocket – pemrametostat | An experimental crystal contains a ligand whose stereochemical graph exactly matches pemrametostat, modeled throughout the pocket, with quantified density and contacts. | **Direct structural measurement of a bound complex.** | Neither an affinity nor a catalytic-inhibition value follows from coordinates. No interpretable IC50/Ki under stated substrate and cofactor conditions was obtained from the examined coordinates. |

This is not a claim that either proposed relationship is false. It is a refusal to promote the evidence beyond what it measures. Experimental coordinates cannot establish disease selectivity, and pooled dependency data cannot establish a drug’s inhibition mechanism.

## Evidence boundaries

Three qualifiers are important throughout. First, pooled/early CRISPR evidence is a forced gene perturbation, but only the lineage containing ER+/RB-null models can answer this claim, not an arbitrary cancer-background comparison. Second, ligand fitting and validation measures describe the **experimentally refined complex**, not a new electron-density experiment carried out by me: refinement reused deposited coordinates,, so a fitted ligand–pocket complex is not a direct affinity or catalytic-inhibition measurement. Third, none of the RBKO-only GEO files are used as valid selective-growth proof or successfully target-QC-confirmed downstream readouts in this audit. Convergence across assays that measure different endpoints is not called independent replication.

## Data and analysis

### Disease association and perturbation (DepMap 24Q2)

**Raw source.** I downloaded the Figshare DepMap Public 24Q2 release, article 25880521 (`https://api.figshare.com/v2/articles/25880521`). Downloads were streaming HTTP only; a random file-ID probe was deliberately not used to infer archive contents. The archive was obtained with `analysis/depmap_download.py`; logged MD5 values matched the archive manifest (`analysis/depmap_download.log` and `analysis/depmap_download_more.log`).

Files: `CRISPRGeneEffect.csv` (419,330,454 bytes; MD5 `d10d73692672380b3792231549e97d5a`), `Model.csv`, `OmicsCNGene.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsSomaticMutations.csv`, `AvanaGuideMap.csv`, `AvanaRawReadcounts.csv`, and `AchillesScreenQCReport.csv`. Source descriptions and processing notes are the archive `README.txt` and recorded `analysis/depmap_article.json`. Files and code are retained under `analysis/depmap24q2/`.

**Join and contrast.** `ModelID` was used to join lineage, expression (`log2(TPM+1)`), and relative-gene-copy measurements. For ER stratification I used the supplied ER-positive annotation and an alternative, not clinically equivalent, `ESR1 > 1` (log2(TPM+1)) cutoff. For RB status I used measured RB1 relative copy loss, `RB1 copy < 0.25`, with sensitivity cutoffs 0.35 and 0.50. These thresholds are data-defined operational definitions, not surrogates for immunoblot-level functional RB loss. Missing values were never assigned an intact status.

`analysis/breast_gene_effects.pkl` is a 51-model × 18,443-gene subset of the full Chronos effect table. Median PRMT5 effect was −1.0962, and it ranked 759/18,443 by most negative median depletion; 60.8% of the 51 models had a score below −1. In the 12 supplied-annotation ER-positive models the median was −0.9105 (rank 977/18,443). This is a negative depletion phenotype, not a rare/context-exclusive selectivity signal. Negative values mean dependency in the normalized Chronos convention; higher (less negative) values are lower dependency.

**The decisive negative result.** In 51 screened breast models, only Du4475, MDA-MB-468 and COLO 824 had RB1 copy < 0.25. Their mean PRMT5 score was −0.7973 versus −1.1314 in the remaining 48, Mann–Whitney `P=0.0831`. The deficient group’s mean was **less negative**, rather than a positive selective-depletion difference; this comparison is only three models and is not a controlled or causal protective-effect test. More importantly, **0/12 ER-positive annotated screened models** had RB1 copy < 0.25. At the permissive RNA-only ER definition, one RNA-positive model appears—the ER-negative/data-annotation-outlier MDA-MB-468, PRMT5 score −1.0820 versus −1.1253 in 21 intact lines. No inferential contrast is valid at n=1. `analysis/depmap_last.py`, `analysis/depmap_last.log`, `analysis/depmap_essential.py` and `analysis/final_dependency_coverage.json` contain these calculations and the sensitivity analysis.

This undercoverage means that the public panel cannot be used as an unbiased answer for the exact co-stratum. Copy-loss thresholds also can mislabel intact/partial states when protein confirmation and allelic status are unavailable. Partial deletions, splice alleles, and truncating alleles need specific functional validation.

**Raw perturbation controls.** `AvanaRawReadcounts.csv` is the sequence-indexed read-count matrix. I retrieved all four PRMT5 guides from `AvanaGuideMap.csv`; all are single-alignment, non-dropped and Chronos-used. Two input/output controls for MCF7 (Avana-3) illustrate the measured signal rather than independent biological replication:

| Charge/count field | Guide 1 | Guide 2 | Guide 3 | Guide 4 |
|---|---:|---:|---:|---:|
| pDNA Avana-3 | 5,620 | 16,552.5 | 2,430.5 | 6,579.5 |
| MCF7 sequence Rep A | 248 | 1,006 | 158 | 202 |
| MCF7 sequence Rep B | 278 | 1,492 | 101 | 370 |

Those are two raw read-count libraries within one MCF7 screen, not two independent lineages, and the matrices are Chronos-normalized quantities rather than a new independent assay. Four guide sequences reduce dependence on a single sgRNA’s behavior; they do not make perturbations specificity-exclusive. Achilles screen QC per model reports MCF7 Avana NNMD −3.9925, ROC AUC 0.9096 and `PassesQC=True`, while T47D Avana NNMD −9.9196, ROC AUC 0.9695, `PassesQC=True`. The available Avana-3 count slice for MCF7 contains the raw four-guide reductions versus pDNA (`analysis/prmt5_raw_guide_counts.csv`). Screen controls establish interpretable general perturbation signal, not context-causality.

### Isogenic raw RNA screens: scope and caveat

A public archive search located GSE236499 (`GSM7548859`–`GSM7548870`), four groups of three replicates: MCF7/RBKO siRNA-non-targeting, MCF7/RBKO siPRMT5, T47D/RBKO siRNA-non-targeting, and T47D/RBKO siPRMT5. I extracted the 12 gzip files from `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236499/suppl/GSE236499_RAW.tar`; the archive is exactly 8,058,880 bytes. `analysis/geo/GSE236499_RAW.tar`, `analysis/geo/GSE236499_manifest.json`, and literal tab-separated transcript tables remain cached. **All four groups carry RBKO labels: there is no parental, non-RBKO control group in these 12 file titles, sources and experimental labels.** Therefore this data cannot measure a PRMT5 × RB1 interaction and cannot establish synthetic lethality.

The files supply four tables inside one gzip text stream: STAR QC/read-unmapping values, forward-strand counts, reverse-strand counts, and RefSeq transcript-count rows. The first four lines are QC (`N_unmapped`, multimapping, noFeature, ambiguous) followed by 153,726 RefSeq rows. Column-2 totals in the 12 samples are 8.47–11.08 million reads assigned by the second count field; canonical target `NM_006109.4` nevertheless has zero counts in all three of the examined fields. The GEO sample protocol names TruSeq Stranded mRNA, aligned by STAR to hg38 and quantified by featureCounts (Subread v1.6.3). However, the supplied table layout is not a conventional single-sample featureCounts table: the extra first field is four STAR QC records while many RefSeq feature IDs are aggregate rather than gene-summation rows. Without the exact featureCounts annotation file, output header, `-s/-p/-L` options or gene-level table, I cannot safely pick a strand column or demonstrate siRNA target reduction from this downloaded format. **This remains a data/interface limitation of my audit, not evidence that KD failed.**

Hence these 12 samples could be used to identify the design but have not produced a valid target-QC pass in my reanalysis. No knockdown percentage, intron effect, gene-expression differential-expression result or downstream synthetic-lethal inference is reported. A correct re-run needs sample-level featureCounts outputs (gene IDs, `N_unassigned` fields and `-s` option), aligned reads with verified PRMT5 locus coverage, or protein quantification (western blot or PRMT5 mass-spectrometry) in each experimental arm. Archive sample titles are not confirmation of target engagement. Until then RBKO-only transcript comparisons, even if executed, cannot establish the requested parent-versus-RBloss viability interaction.
### Direct structure and chemistry (PDB 9MGL; PubChem; UniProt)

A raw-structure search for the target/ligand name returned only PDB **9MGL** and detail record `https://data.rcsb.org/rest/v1/core/entry/9MGL`. I downloaded `https://files.rcsb.org/download/9MGL.cif` (1,799,025 bytes; MD5 `6528ef5611ce4fc35c1d5dc585d52b3f`), ligand component `https://files.rcsb.org/ligands/view/A1BLM.cif`, and two processed validation inputs, `9mgl_validation.xml.gz` and experimental structure-factor record `9MGL-sf.cif.gz`.

The deposited metadata was used only to identify the experimental molecule and human source, not to inherit the claim. The record describes human PRMT5 (UniProt O14744) and cognate complex partner MEP50. Protein chain A was parsed as 625 modeled standard residues; the deposited 645-aa construct begins `MDYKDDDDKA` then continues through the 637-aa human sequence. That is 8 leading construct residues. Local alignment of the modeled protein chain to UniProt O14744 shows author residue numbers are identical to native UniProt positions in this pocket (Q309/Q309, E444/E444, F580/F580); there is no 8-residue offset in author numbering. Model atom contacts show an occupied inhibitor in the substrate-binding pocket at the modeled MTA site, not a prediction or docking calculation.

I independently verified chemistry using **stereochemical molecular graphs**, not names: PDB ideal component A1BLM versus PubChem CID 90241742 raw SDF. Both are C24H32N6O3, canonical stereo-SMILES `CC(=O)N1CCC(Nc2cc(C(=O)NC[C@H](O)CN3CCc4ccccc4C3)ncn2)CC1`, and InChIKey `JLCCNYVTIWRPIZ-NRFANRHFSA-N`; RDKit identity test returned `STEREO_GRAPH_MATCH True`. This establishes composition and graph identity, not diffraction density’s independent discrimination of every rotamer. The coordinate model contains 65 atom(s) including hydrogen; the validation record fits 65 atom(s), not a physically independent count of hydrogen positions.

The molecule is a nonpolymeric component of a human-PRMT5-chain X-ray model, with one model. At 2.25 A, this is the proper method level for pocket engagement: atomic complex data, not docking.Bio.PDB-computed contacts (`Bio.PDB`) within 4 A:

| Ligand atom / neighbor | Heavy-atom distance (A) |
|---|---:|
| ligand O2 – PRMT5 E444:OE2 | 2.418 |
| ligand O1 – PRMT5 F580:N | 2.833 |
| ligand N1 – PRMT5 F577:O | 3.250 |
| ligand C10 – PRMT5 Q309:NE2 | 3.344 |
| ligand C16 – PRMT5 E435:OE2 | 3.351 |
| ligand C/H – PRMT5 F327 ring atoms | 3.137 |
| ligand O1 – PRMT5 S578:O | 3.251 |
| ligand C18 – MTA S5′ (any heavy atom minimum 3.012) | 3.914 |

These contacts are geometric indications of hydrogen-bonding close packing, not individually measured bond energies. A putative H-bond needs donor/acceptor assignment and angle plausibility, which crystal coordinates alone do not fully supply. The B-factor median for all ligand coordinates was 56.67 (range 36.54–88.50), so not every tail atom should be treated as a certain pose, and modeled occupancy 1.0 is a modelling choice.

Density validation (model-derived comparison to X-ray electron density, not new independent experimental measurement): component A1BLM `RSCC=0.895`, `RSR=0.111`, `NatomsEDS=65`, average modeled occupancy 1.0, Mogul bond RMSZ 0.30 and angle RMSZ 0.96. Neighboring E444 has RSCC 0.965, RSR 0.066 and F580 0.952, 0.070, corroborating local model fit rather than unrelated coordinates. MTA RSCC was 0.947 and RSR 0.072, so a cofactor complex is modeled too. Entry validation reports 2.25 A, R/R-free 0.1920/0.2677, 24,878 reflections, Fo–Fc correlation 0.925. **The completeness field is only 42.62%; this must not be presented as a routine high-completeness diffraction data set, nor may these R/R-free percentages be confused with binding confidence or fractional occupancy.** `analysis/structure_9mgl/struct_validation_final.log`, `structure_final.log`, `contacts_under_6A.csv`, and code `structure_final.py`/`structural_analysis.py` are the reproducible outputs.

### No raw inhibition benchmark, and limits of “MTA cooperation”

The coordinates show a PRMT5–MEP50–pemrametostat–MTA complex, including an MTA close contact. That makes a *substrate/cofactor-state-dependent* mechanism plausible, but no **DCA / methyl-arginine product / enzyme turnover** or **ligand displacement/Ki** measurement was made. Two otherwise equally compatible explanations remain open: true MTA-enriched catalytic pocket engagement versus crystallographic MTA occupancy causing or accompanying an inhibitor-favored non-native state. No IC50, affinity, or fraction of enzyme activity can be responsibly inferred. No inhibitor treatment-versus-vehicle response curve across parental versus RB-null cells was measured in the data used here.

To turn structural direct binding into *direct measured inhibition*, one needs purified human PRMT5–MEP50 activity across pemrametostat concentrations, with identical SAM/MTA and peptide-substrate conditions, blank controls and product readout; fitted IC50 for each cofactor state with confidence intervals; or orthogonal thermal-shift/ITC/SPR/displacement data quantifying a binding affinity and kinetic state. Ideally, target-mutant rescue and a nonbinding stereoisomer/analog distinguish target engagement from generic cytotoxicity in the matched cell system.

## What would actually close each link

**Disease target.** For at least MCF7 and T47D parental clones and independently engineered RB1-null clones, run parallel PRMT5 knockouts using 2+ nonoverlapping guides plus an sgRNA-resistant cDNA rescue. Measure clonal cell number/growth for vector, non-targeting and PRMT5-targeting perturbations and normalize within parental lineage. Obtain time/replicate-resolved 2×2 interaction `PRMT5 loss × RB1 loss`, with controls for Cas9 cutting, chromosome dosage, clone growth rate and viability. Confirm ERα, functional RB protein absence, and PRMT5 loss by protein assay; include an ER-negative/RB-null comparator and at least two independent affected patient models. Confirm selective growth rescue by an inhibitor-resistant mutant designed not to perturb basal function before claiming dependency selectivity. A priori held-out clones and blinding guide-label independence reduce selection bias.

**Target drug.** Purified-enzyme competition/inhibition and direct affinity measurements as above, with MTA-low/high matrices, substrate titrations indicating competitive/noncompetitive behavior and controls known to be pocket mutants. Convergence of catalytic product suppression plus pocket-dependent affinity is the stronger test than crystal orientation alone.

**Disease-then-drug chain.** Require/forbid an inhibitor-versus-prmt5-knockout phenocopy in parental versus RB-null matched pairs with rescue, known non-binding controls, matched ER states, and target-product measurements. Only this *context-dependent drug response plus confirmed on-target mechanism* can connect the already-demonstrated X-ray pocket ligand to the *unproven* disease selective-dependency hypothesis. Biomarker/response in multiple independent models and orthotopic/in-vivo combinations would then be a foundation, not proof of clinical efficacy.

## Reproducibility and scope

All raw inputs and scripts remain under `/app/analysis/`. Most useful compact artifacts are:

- `depmap_download.log`, `depmap24q2/README.txt`, `depmap24q2/AchillesScreenQCReport.csv`, `prmt5_raw_guide_counts.csv`
- `depmap_last.py`, `depmap_last.log`, `depmap_essential.py`, `depmap_essential.log`, `breast_gene_effects.pkl`, `final_dependency_coverage.json`
- `geo/GSE236499_RAW.tar`, `geo/GSE236499_manifest.json`, `rna_raw_simple_final.py`, `rna_raw_simple_final.log`; 12 raw RNA tables are retained
- `structure_9mgl/9MGL.cif`, `structure_9mgl/A1BLM.cif`, `structure_9mgl/structure_final.py`, `structure_final.log`, `struct_validation_final.log`, `all_heavy_atom_contacts_under_4A.csv`, `chemical_identity_test.log`

Non-data dependencies include RDKit/BioPython, scipy/statsmodels/pandas/numpy; all external data are public. Analysis script bugs, strand-protocol ambiguities and interrupted large-unneeded GEO archive streams (GSE236496/GSE236500) were retained in logs, and none are used as positive evidence. In particular, no findings are extracted from a PubMed/Europe-Med/DrugBank/ChEMBL/BindingDB/docking-based synthesis or a binding-publication abstract. Public structure metadata and PubChem identity records were used only for retrieval and identity graph matching; all claimed numeric results above come from executed local data analysis or directly parsed experimental/model-quality records.

This report is intentionally conservative in its final labels: **direct, quantitative pocket-binding observation (9MGL)**; **inhibition consequence not directly measured here**; **general CRISPR dependency but requested ER/RB-specific dependency not established**.
