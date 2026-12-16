# GLA–Fabry disease and migalastat engagement: pilot data audit

## Scope and evidence standard
This pilot did **not** establish either requested link. The fetched structural and molecular files were useful inputs, but the disease-variant analysis and the decisive ligand-contact calculation were not completed. I therefore distinguish *unestablished in this analysis* from *evidence against* the biological hypotheses.

## Data actually retrieved and processed

### GLA sequence
A raw UniProt FASTA for **P06280, AGAL_HUMAN, gene GLA** was parsed by removing its header and concatenating the sequence. Executed output gave:

- 429 amino acids;
- no stop character;
- sequence checks agreeing with the requested numbering at D170, D231, W209, C142, C172, E203, K168, R227 and R363;
- cysteines at precursor positions 12, 52, 56, 63, 90, 94, 142, 172, 174, 202, 223, 378 and 382.

These are sequence landmarks only. They are **not pathogenic-variant observations** and do not demonstrate that any variant causes Fabry disease.

### Coordinate models and drug identity
Raw mmCIF coordinate files were obtained for 3S5Z, 1R47, 1R46 and 3S5Y. Parsing that completed successfully showed:

- **3S5Z:** X-ray diffraction, reported high-resolution limit 2.001 Å; two protein chains with 394 modelled Cα positions each; heterocompounds labelled NAG, BMA, XYP, MAN, FUC, GLA, GAL and GOL.
- **1R47:** X-ray diffraction, 3.45 Å; two protein chains with 390 and 391 modelled Cα positions; two 12-atom GAL-labelled ligands plus carbohydrate components.
- **1R46 and 3S5Y:** files were retrieved, but their contents were not successfully quantified by the final parser.

A PubChem name-based SDF request for **migalastat** returned CID **176077**. Direct parsing of its V2000 counts and atom block produced 24 atoms, 24 bonds and element counts **C6 H13 N1 O4**. This verifies the retrieved molecular representation, not target binding.

## Link 1: GLA as the causal genetic target in Fabry disease
**Status: unestablished; no strength level assigned.**

No raw patient genotypes, variant classifications, allele frequencies, family segregation, enzyme activities, GLA-null/rescue perturbations or independent case–control measurements were analysed. Consequently, this pilot cannot support association, causality, variant penetrance or a structure-based pathogenic mechanism. The sequence-length and residue checks must not be mistaken for disease evidence.

**Missing decisive observation:** a reproducible genotype–enzyme–phenotype dataset with appropriate controls, ideally including rare protein-altering GLA variants, segregation or case enrichment, measured α-galactosidase A activity, and rescue by wild-type GLA. Structural mapping could then test whether individually validated variants cluster at catalytic, ligand-contact, disulfide or folding-sensitive sites.

## Link 2: direct engagement of human GLA by migalastat
**Status: unestablished by the completed calculations; no strength level assigned.**

The 2D SDF and the availability of coordinate files do not demonstrate engagement. Although the attempted final calculation was designed to measure ligand–protein distances and Cα superpositions, its output contained empty ligand and contact sets and zero common Cα positions. Those are parser failures, **not measurements of zero contacts or physical absence of binding**. No pocket residues, interaction distances, RMSD values or conformational changes are therefore reported.

No related-human-glycosidase structures or activity/binding measurements were analysed, so selectivity is likewise **not evaluated**.

**Missing decisive observations:** correctly parsed experimental electron-density-supported migalastat–GLA coordinates with residue-level contacts; a ligand-free control processed in the same way; and independent direct-binding or inhibition measurements. Selectivity requires matched measurements across named related human glycosidases, not docking scores.

## Controls and limitations
The GAL-containing coordinate models were intended as ligand-state controls, and the migalastat SDF as an independent chemical-identity control. Neither was successfully carried through a validated comparative analysis. No epidemiological, statistical, docking or dynamics result is claimed. The appropriate overall conclusion is **insufficient executed evidence for both links**, rather than rejection of either hypothesis.