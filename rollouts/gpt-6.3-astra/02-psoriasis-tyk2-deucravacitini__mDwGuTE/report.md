# TYK2, psoriasis and deucravacitinib: what the data establish

**Disease → target: strong human genetic evidence for a causal contribution of TYK2, strongest for P1104A.** A protein-altering allele leads the regional association in two populations, with lower odds of psoriasis in both. The evidence goes beyond a single correlated marker, but does not measure the effect of the substitution on TYK2 activity. In particular, protection by the allele does not by itself establish protection by pharmacological inhibition.

**Drug → target: direct crystallographic evidence for the drug scaffold in TYK2 JH2; strong inference for the exact drug; structural prediction of selectivity.** The deposited molecule differs from the drug in isotope labeling. Protein-only phases recover density for the ligand. Related JAK pockets fit the same pose less well, but these data do not establish comparative binding constants, cellular engagement or selective inhibition. The full chain is supported, not proven at every step.

## Human genetic experiment

I used the [FinnGen R12 L12_PSORIASIS summary file](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_L12_PSORIASIS.gz) ([endpoint metadata](https://r12.finngen.fi/api/phenos): 12,760 cases, 482,181 controls) and the European ancestry columns of [Pan-UKB ICD10 L40, both sexes](https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/icd10-L40-both_sexes.tsv.bgz) ([code definition](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=131742)). I did not count overlapping UK phenotypes or earlier Finnish releases as replications.

I retrieved indexed blocks, kept chr19 positions strictly between 10.0 and 10.7 Mb in each native assembly, mapped FinnGen GRCh38 to GRCh37 with the [UCSC chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz), and required unique forward mapping, identical position/REF/ALT and a false UK EUR low-confidence flag. This retained 2,505 matches from 5,504 Finnish and 7,510 UK rows. This is the intersection, not exhaustive sequencing. In particular the G/C orientation is fixed by reference sequence, not guessed from strand-ambiguous letters. I checked Ensembl variant consequences (`rest.ensembl.org/vep/human/id/{rsid}`) for the observed ALT on canonical TYK2 ENST00000525621 and verified each reference residue against UniProt P29597 FASTA. The four substitutions below were examined as candidates, not an unselected burden test.

|ALT on GRCh38 chr19; change|FinnGen OR (95% CI); P|UK EUR OR (95% CI); P|Fixed-effect OR (95% CI); Wald P|
|---|---|---|---|
|rs34536443 10352442 G>C; P1104A|0.738 (0.682–0.800); 8.32e-14|0.668 (0.585–0.763); 2.98e-9|0.719 (0.672–0.770); 3.33e-21|
|rs12720356 10359299 A>C; I684S|0.883 (0.843–0.926); 2.46e-7|0.830 (0.760–0.907); 3.86e-5|0.871 (0.836–0.908); 8.61e-11|
|rs35018800 10354167 G>A; A928V|0.845 (0.727–0.982); 0.0281|0.692 (0.517–0.925); 0.0131|0.810 (0.709–0.926); 0.00201|
|rs2304256 10364976 C>A; V362F|0.903 (0.877–0.930); 8.64e-12|0.841 (0.793–0.891); 5.20e-9|0.890 (0.868–0.914); 2.76e-18|

These are per-ALT exp(beta), intervals exp(beta ± 1.96 SE), cohort P values from the files (UK converted from −log10 P), and inverse-variance pooled log odds assuming independent cohorts. P1104A ranked first by reported P in each matched set. ALT frequencies in cases versus controls were 0.02276 versus 0.03038 and 0.02948 versus 0.04609 respectively. The between-cohort beta difference divided by its combined SE gave two-sided P=0.207 for P1104A but 0.031 for V362F; pooling the latter hides some variation.

### Is it just one linked haplotype?

I matched phased [1000 Genomes phase 3 chr19](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz) alleles by position and both bases, ordering samples by VCF header and population panel. Among 503 Europeans, only one chromosome carried both P1104A and I684S (29 and 93 copies respectively; signed r=−0.034). By contrast all 29 P1104A copies and 92 of 93 I684S copies carried V362F. The strong V362F marginal result cannot be counted as independent confirmation. A928V had only three reference copies.

For marginal Wald scores z and haplotype correlation R, I approximated joint scores as `(R⁻¹z)i / sqrt((R⁻¹)ii)`. In table order, adjusting all four together gave Finnish z = −6.41, −3.36, −2.19, −2.04 and UK z = −4.93, −2.44, −2.44, −2.07. Using only the 99 Finnish reference individuals for FinnGen and non-Finnish Europeans for UK gave P1104A z = −6.72 and −4.86; I684S −3.08 and −2.46. Only three Finnish reference copies of P1104A make the exact adjustments uncertain. These are external-LD approximations, not participant-level regression.

I then challenged each substitution with replacement markers, holding the other three fixed. Among 2,366 polymorphic matched reference markers I residualized each score against the fixed set J using `a = R_iJ R_JJ⁻¹`, `v = 1 − a R_Ji`, `z* = (z_i − a z_J)/sqrt(v)`, `SE* = SE_i/sqrt(v)` and excluded v ≤ 0.05. For a normal log-odds prior of SD W, I summed `0.5 [log(1−s) + s z*²]`, `s = W²/(W²+SE*²)`, across cohorts and normalized exponentials over alternatives (equal variant priors, independent effect sizes). At W=0.1 and 0.3, P1104A received 0.99949 and 0.99995 of the relative weight among 2,361 alternatives. Its closest measured proxy rs74956615 (r²=0.833) received 0.00030 at W=0.1. In contrast I684S received only 0.036 and 0.019 across the broad set, versus 0.216 and 0.237 restricting to |r|>0.45 with I684S. A928V and V362F each received <0.004 in the broad comparison at either prior.

**Interpretation:** those weights are conditional model comparisons, not calibrated causal probabilities. They assume one remaining signal, the specified background, accurate LD and adequate variant coverage. Other regional signals can compete in the broad test. Selection in the same data, ancestry structure, imputation, untyped linked alleles and effects on neighboring genes remain possible. The low mutual LD and replication support an allelic series, but only P1104A is sharply prioritized here.

### Functional interpretation

[Pfam locations](https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/P29597/) place the two kinase-like repeats at 590–866 (JH2) and 898–1167 (JH1). In PDB 3LXN and 4OLI, P1104 packs against F1066, W1067 and V1089 (side-chain minima 3.40–4.11 Å across these contacts); the aligned residue is proline in human JAK1/2/3. It is not a direct ligand contact: 16.23 Å from MI1 in 3LXN and 15.71 Å from the nearer 2TT in 4OLI. A928 instead approaches MI1 at 3.21 Å. I684 is in JH2 but >11 Å from LB7. These observations make altered packing plausible; they do not assign an activity sign. Germline sequence precedes disease, reducing reverse causation. To establish protein mediation and direction, the missing observation is altered TYK2-dependent signaling from the specific allele at matched abundance, ideally with isogenic correction/rescue and neighboring-gene controls. There is no measured activity exposure here for a causal estimate per unit of inhibition.

## What occupies TYK2, and how selective is the pocket?

**Identity control.** I read the [PubChem deucravacitinib SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/deucravacitinib/SDF) (CID 134821691) in RDKit. The computed InChIKey was `BZZKEPGENYLQSC-FIBGUPNXSA-N`. Three deuteria attach to the same amide methyl carbon. Searching the [PDB component dictionary](https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz) for that connectivity block returned only [LB7](https://files.rcsb.org/ligands/download/LB7.cif), `BZZKEPGENYLQSC-UHFFFAOYSA-N`. Removing isotope labels from the drug produced exactly the LB7 key and canonical SMILES. [PDBe component occurrences](https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/LB7) yielded 6NZP. This is an isotopologue match, not a generic similarity hit. Neither the record nor ordinary X-ray electron density establishes whether the physical sample contained CD3. The same geometry is a strong expectation for the drug, not an isotope-specific measurement.

**Direct structural observation.** In [6NZP coordinates](https://files.rcsb.org/download/6NZP.pdb) at 2.35 Å, all 259 and 260 modeled protein residues in A and B matched TYK2 P29597 at their numbered positions. The construct spans 575–869, identifying JH2, separate from the catalytic JH1 site. Both copies have the same heavy-atom contacts within 4 Å:

`L595 Q597 G598 V603 V640 K642 A671 T687 E688 Y689 V690 E691 H692 G693 P694 R738 N739 L741 S758`.

Examples in A/B (Å): V690 backbone N–ligand N2 2.93/3.03, V690 O–N3 2.94/2.87, K642 NZ–O1 2.88/2.67. These are compatible with polar anchoring. The copies are internal controls in one crystal, not independent binding experiments.

**Check against observations, not just model coordinates.** From [deposited structure factors](https://files.rcsb.org/download/6NZP-sf.cif) I used 15,013 finite measured amplitudes between approximately 2.35 and 6 Å. I removed ligands, waters and hydrogens, recalculated protein structure factors by Gemmi density FFT, least-squares scaled calculated amplitudes to observed in 20 equal-count resolution bins, and Fourier transformed `(Fo − k|Fc|) exp(iφprotein)`. In the normalized difference map, mean density at the 31 heavy atoms was 4.12 and 3.91 map SD; 26 and 22 atoms exceeded 3 SD. For 2,000 random rigid rotations per ligand about its centroid, the 99th percentiles of mean density were 1.46 and 1.36; none reached the modeled pose. This tests pose-specific missing scattering. It is an unweighted omit check without re-refinement or bulk solvent; protein coordinates were refined in the complex and rotations can clash. It does not give a formal binding P value. The [archive validation XML](https://files.rcsb.org/pub/pdb/validation_reports/nz/6nzp/6nzp_validation.xml.gz) independently of my calculation reports ligand real-space correlations 0.964/0.955 from the same experiment.

### Family selectivity: a controlled geometric prediction

I aligned human UniProt FASTAs P29597, P23458, O60674 and P52333 globally (BLOSUM62, gap open −10, extension −0.5). For each 6NZP pose I least-squares aligned corresponding Cα atoms of residues within 10 Å of the ligand, then counted **distinct ligand heavy atoms** whose distance to any protein heavy atom fell more than 0.8 Å below summed radii (C 1.70, N 1.55, O 1.52, S 1.80 Å). Only protein was retained in comparators. No docking scores or affinity conversion were used.

|Receptor placed over TYK2 JH2|Clashing ligand atoms, pose A / B|Interpretation|
|---|---:|---|
|6NZP B|0 / 0|Cross-copy / self control|
|4OLI TYK2 A|1 / 2|Different ligand-bound conformation, not apo|
|4L00 JAK1 A; B|5 / 7; 3 / 3|Experimental JH2 conformers|
|4FVQ JAK2 A|3 / 4|ATP-bound construct with engineered substitutions|
|AlphaFold TYK2; JAK1|0 / 1; 3 / 6|Predicted structures|
|AlphaFold JAK2; JAK3|5 / 6; 5 / 7|Predicted structures only for this comparison|

The 10 Å experimental JH2 fits used 67 Cα pairs, RMSD 0.64–0.65 Å for JAK1 and 0.91–0.96 Å for JAK2. At 8 and 12 Å fit cutoffs, experimental JAK1/2 still had at least three clashing atoms versus at most two for 4OLI. TYK2 T687 aligns to JAK1 E667 and JAK2 Q626: in pose A, their side-chain oxygens approach the ligand methyl C6 at 2.17 Å (4L00 A) and 1.00 Å (4FVQ). But even TYK2 T687 clashes in 4OLI. Conserved contacts such as the aligned V690 and K642 and possible side-chain movement argue against treating overlaps as exclusion. JAK3 evidence is weaker because it relies on a predicted conformation.

I also tested catalytic domains by aligning TYK2 residues 590–866 to the C-terminal kinase regions. These transfers are less reliable. For example, 3LXN TYK2 JH1 had zero pose-A clashes at a poor 3.59 Å fit, changing to five after three rounds of discarding Cα pairs ≥3 Å apart (1.26 Å retained RMSD). Thus JH2 occupancy is directly localized, but exclusion of JH1 is not established. Nor does an isolated domain prove allosteric inhibition in intact TYK2.

**What would close the drug link:** verified isotope identity of the assayed material, direct concentration-dependent binding or competition data for that material against TYK2 and matched JAK1/2/3 JH2 and JH1 constructs, and orthogonal full-length cellular engagement with target-specific controls. A pocket substitution that preserves baseline function but shifts engagement would test the steric explanation. No selectivity ratio, kinome-wide specificity, clinical effect or causal connection between this binding pose and psoriasis improvement follows from these data alone.

## Reproduction key

`/app/analysis/README.md` gives run order. `genetics.out`, `fine.out`, `broad.out` contain association, LD and replacement analyses; `structure.out`, `omit.out`, `cross.out`, `robust.out` contain the geometry, diffraction and sensitivity results. Raw coordinates from `https://files.rcsb.org/download/{ID}.pdb` are `p` 6NZP, `apo` 4OLI (filename only), `kin` 3LXN, `jak1` 4L00, `a2` 4FVQ and `a1` 4IVC. `af0`–`af3` are `https://alphafold.ebi.ac.uk/files/AF-{accession}-F1-model_v6.pdb` in the FASTA order above. `drug`, `lb`, `sf`, `val` are the SDF, component CIF, reflections and validation XML. All genetic calculations start from summary rows and reference genotypes, not curated disease associations.
