# Evidence rebuild: TTR in ATTR cardiomyopathy and tafamidis engagement

Date of analysis: 2026-12-12. All numbers below were produced by commands run in
this workspace; scripts are under `/app/analysis/scripts/`, raw/near-raw downloads
under `/app/analysis/data/`, machine-readable outputs under `/app/analysis/results/`.
No curated drug-target database (ChEMBL, BindingDB, DrugBank, Open Targets, etc.),
no literature conclusion, and no precomputed mechanism answer was used. Where a
source only supplied *raw material* (coordinates, variant calls, expression
matrices, chemical structures), the analysis underneath each number is my own.

## Evidence-strength vocabulary used

- **Association/curation** — curated disease labels or case-overrepresentation; no mechanism.
- **Population-genetic** — allele frequencies/segregation-scale data in unselected populations.
- **Prediction** — model-derived (docking, conformer prediction, annotation-based scores).
- **Perturbation with controls** — a manipulated variable plus matched controls, re-analysed from raw-ish data.
- **Direct measurement** — physical structure/chemistry measured on the actual molecule/fibril/tissue.
- **Independent convergence** — the same conclusion reached from unrelated data types/sources.
- **Causal** — interventional evidence in the disease system (largely *not* achievable from public archives here; gaps are stated).

---

# Link 1 — Disease → TTR: do variants and wild-type ageing drive tetramer dissociation and myocardial amyloid?

## 1.1 Data used and processing

| Source (raw material) | What was pulled | Local file |
|---|---|---|
| Ensembl REST `lookup/symbol/human/TTR` | gene bounds GRCh38 chr18:31,557,008–31,606,585, ENSG00000118271 | `data/ensembl_TTR_gene.json` |
| Ensembl REST `overlap/region ... feature=variation` | all 17,796 annotated variations in the TTR locus with clinical-significance flags | `data/ensembl_TTR_variations.json` |
| Ensembl VEP (batched POST, 98 P/LP + 121 B/LB rsIDs) | consequence, protein position, Polyphen/SIFT | `data/vep_plp.json`, `data/vep_ben.json` |
| Ensembl VEP `pops=1` per rsID | gnomAD exome/genome frequencies | `results/gnomad_variant_freqs.json` |
| UniProt P02766 REST JSON | sequence, 87 natural-variant features, subunit annotation | `data/uniprot_P02766.json` |
| RCSB PDB coordinates | 1TTA (apo WT), 1TTR (V122I), 8E7D (WT cardiac fibril), 7OB4 (V30M fibril), 3TCT/6E6Z/4HIS/6E72/6E77/6FFT/8YQD | `data/*.pdb` |
| Expression Atlas E-MTAB-5214 (GTEx reprocessing) | 44.6 MB donor TPM matrix | `data/E-MTAB-5214-tpms.tsv` |
| BioStudies E-GEOD-44856 | six RMA sample tables + SDRF/IDF | `data/geod44856/` |
| Ensembl BioMart | Entrez→symbol annotation | `data/biomart_entrez_map.tsv` |

Tetramers were rebuilt from PDB `REMARK 350 BIOMT` symmetry matrices in
`scripts/struct_lib.py` (apo 1TTA and every co-crystal); all geometry uses
Biopython on the rebuilt four-chain biological unit.

## 1.2 A large, mutation-diverse, dominantly-inherited variant burden (association/curation, independently converged)

From the raw Ensembl variation pull (`results/master_summary.json`,
`scripts/parse_vep_variants.py`):

- 17,796 variations occur in the TTR locus; 17,491 carry no clinical significance.
- ClinVar-classified entries inside the locus: **79 pathogenic, 62 likely pathogenic,
  108 likely benign, 33 benign, 137 VUS**.
- After VEP mapping, the 98 unique P/LP variant IDs resolve to **96 missense
  substitutions at 58 distinct mature-chain residues** (plus 2 stop-gained),
  whereas the 121 B/LB IDs contain only 37 missense substitutions at 31 residues.
- Independent check against UniProt's own natural-variant feature table: 87
  variants at exactly **58 mature positions**, overlapping the ClinVar P/LP
  position set with Jaccard 0.71 (48 shared positions;
  `scripts/parse_vep_variants.py`, `results/ttr_clinvar_variants.tsv`). Two
  independent curation systems therefore converge on the same structural sites.

Strength: **association** (clinical curation) elevated by **independent
convergence** of two databases and by the sheer density: 58 of 127 mature
residues (46%) have a documented pathogenic substitution, an unusual burden for
a 127-residue secreted protein. Curation is not mechanism, so this alone does not
prove how TTR causes disease.

## 1.3 Population genetics: a common cardiomyopathy variant and ultra-rare severe ones (population-genetic)

gnomAD frequencies served through Ensembl VEP (`scripts/vep_freqs.py`,
`results/gnomad_variant_freqs.json`):

| Variant | ClinVar | gnomAD exome AF, African | gnomAD exome AF, European (NFE) | global exome AF |
|---|---|---|---|---|
| V122I (rs76992529) | P/LP | **0.0175** | 2.61e-05 | 4.94e-04 |
| V30M (rs28933979) | pathogenic | 2.99e-05 | 5.31e-05 | 5.82e-05 |
| T60A (rs121918070) | P/LP | 0 | 1.62e-05 | 1.72e-05 |
| L55P, S52R | P/LP | **no gnomAD record** (below detection) | — | — |

V122I exact carrier frequency in the African/African-American exome subset:
2p(1-p)+p² = **3.47%** (genomes 3.28%). A pathogenic allele at several-percent
carrier frequency, contrasted with 10⁻⁵-scale neuropathy alleles and
undetectable L55P/S52R, is the population-scale signature of a variant that
produces late-onset, incompletely penetrant cardiac disease — consistent with
age-dependent deposition rather than early developmental failure. I cannot
estimate penetrance from these data (no age-stratified outcomes are present);
that quantity remains uncomputed here.

## 1.4 Where the pathogenic variants sit: buried fold-destabilisers, not interface hot-spots (my own structural statistics)

Per-residue SASA was computed on the rebuilt apo WT tetramer (Shrake–Rupley,
`scripts/variant_structural_mapping.py`; relative SASA normalised to Tien et al.
empirical maxima; buried = RSA < 0.20).

- **49 of 58 P/LP positions (84.5%) are buried**, against 86 of 127 residues
  (67.7%) for the whole chain: Fisher OR **4.71, p = 1.7e-04**.
- Against the benign-only set (12 positions), P/LP burial OR **16.3, p = 1.1e-04**
  (49/9 vs 3/9); the B/LB set shows no burial enrichment (OR 0.88, p = 0.70).
- A deliberately negative test: P/LP sites are **not** enriched at the
  dimer–dimer interface (OR 0.81, p = 0.74), tight-dimer interface (OR 0.87) or
  tafamidis/T4 pocket (OR 0.75); P/LP residues are actually slightly farther
  from the pocket centroid than benign ones (Mann–Whitney p = 0.029, medians
  61.1 vs 53.6 Å).

This is an informative *negative*: pathogenesis does not map to one contact
surface. Pathogenic substitutions are distributed through the hydrophobic core
of every subunit — the pattern expected for variants that lower the free-energy
barrier to monomer unfolding/tetramer dissociation globally, rather than
breaking a single interface. The interface itself, derived independently from
the apo structure at 4.5 Å heavy-atom cutoff, contains 17 residues (17–24,
110–123); the tight dimer interface contains 21 β-sheet residues (87–96,
105–122), and the tetramer buries 6,180 Å² with PISA ΔG −44 kcal/mol in the raw
3TCT header — a stable but non-covalent quaternary state whose subunits are
kinetically trapped.

## 1.5 Direct observation of the disease product: wild-type TTR in amyloid fibrils from human heart (direct measurement)

`8E7D` is a 3.31 Å cryo-EM structure of fibrils extracted from cardiac tissue;
`7OB4` a 3.22 Å fibril from eye vitreous (`scripts/fibril_analysis.py`,
`scripts/fibril_axis.py`, `results/fibril_analysis.json`).

- SEQRES identity check: the cardiac fibril's mature chain is **100% identical
  to wild-type TTR (zero mismatches across 127 residues)**. A TTR amyloid fibril
  from heart therefore exists with *no pathogenic variant* — direct structural
  evidence that wild-type TTR alone can form the deposited species.
- The eye fibril differs from WT at exactly one position, **V30M** — the same
  allele independently called pathogenic by ClinVar/VEP above.
- Fibril architecture: resolved ordered core = residues 11–123 (90 residues;
  disordered loop 35–57 and termini excluded). Axial rise between successive
  layers in the cardiac fibril = **4.83 ± 0.03 Å** (4.80, 4.79, 4.87, 4.85), the
  canonical cross-β rung spacing; in-chain Cα spacing 3.8 Å (extended β-strand).
- 36.7% of the fibril-core residues coincide with native tetramer-interface
  residues, including the entire dimer–dimer interface set (17–24, 110–123).
  The deposited fibril is not a tetramer and is built from interface-bearing
  segments in a new cross-β architecture — structural evidence that the native
  quaternary state must rupture/reorganise before deposition.

## 1.6 Where cardiac TTR comes from (near-raw GTEx reprocessing)

The Atlas TPM column labels were found to be misaligned with the supplied
configuration, so tissues were assigned empirically from marker genes
(ALB/ALDOB → liver; TNNI3/MYL7/MYL2 → heart; HBB → blood; INS → pancreas;
`scripts/atlas_tissue_empirical.py`). TTR median TPM:

- **liver 1,150 (IQR 493–2,384; TTR ranks 1st of 45 tissues)**
- cardiac muscle (TNNI3=1,440, no skeletal myosins): **0.1 TPM**
- blood 0.3; skeletal muscle 0.1; lung 0.2.

Liver-to-heart ratio ≈ **1.15 × 10⁴**. Cardiac tissue essentially does not
transcribe TTR; the protein deposited in myocardium is the secreted,
blood-borne liver product — matching the tetramer/fibril being a systemic
quaternary-state problem rather than a cardiomyocyte expression disorder.

## 1.7 A controlled perturbation: pathogenic V30M TTR vs WT TTR on human cells (perturbation with controls, honestly underpowered)

E-GEOD-44856: HUVECs exposed to 4 µM purified WT or V30M TTR for 3 h, n = 3
biological replicates per arm (SDRF-verified). I rebuilt the expression matrix
from the six per-sample RMA tables (Affymetrix Human Gene 1.1 ST, Brainarray
Entrez CDF; probe = Entrez ID) and ran Welch tests with Benjamini–Hochberg
correction (`scripts/de_44856.py`, `scripts/annotate_de.py`).

- 19,738 probe sets (18,934 annotated to genes); **zero probe sets at FDR < 0.05** (n = 3 is underpowered).
- The p-value distribution is nevertheless non-uniform: KS D = 0.083,
  **p = 8.1e-118**; 1,365 probes at p < 0.05 vs 986 expected, 258 at p < 0.01 vs
  197 expected — a real but modest transcriptome-wide response to the variant protein.
- Top nominal hit FOS, log₂FC −1.91, p = 1.2e-5; TNF/IL6 nominally up
  (p = 0.012/0.016); exploratory UPR and inflammatory gene-set tests were not
  significant (Mann–Whitney p = 0.16/0.58); TTR itself is unchanged (p = 0.45),
  as expected for an exogenously added protein.

This is controlled-perturbation evidence that a ClinVar-pathogenic TTR protein
is biologically distinguishable from WT TTR in a human cell system, but with no
single-gene FDR-level claim I treat it as supporting, not load-bearing.

## 1.8 Evidence against alternative mechanisms

- **Against haploinsufficiency/LoF:** four distinct protein-truncating TTR
  variants (p.Arg41*, p.Cys126*, p.Tyr125*, p.Glu147*) are classified
  benign/likely-benign in the raw Ensembl/ClinVar pull; two stop-gained alleles
  carry P/LP labels (conflicting curation, noted rather than ignored). The
  existence of tolerated truncations fits a gain-of-toxic-function aggregation
  disease and argues against "less TTR causes amyloidosis".
- **Against a purely interface-disruption model:** negative enrichment tests
  in 1.4.
- **Against local cardiac synthesis:** 10⁴-fold liver dominance in 1.6.

## 1.9 Link 1 verdict and its gaps

The chain *pathogenic variant / WT protein → destabilised tetramer →
cross-β fibril deposited in heart* is supported at multiple levels:
association/curation with two-source convergence (1.2), population genetics
(1.3), my own structural statistics showing buried fold-destabilisers (1.4),
**direct measurement of a 100%-WT TTR fibril isolated from heart** with
cross-β geometry and interface-derived core (1.5), and tissue-origin data
(1.6). The weakest inferred step is the *dissociation event itself*: I observe
the stable tetramer and the rearranged fibril, but no public archive here gives
me the kinetic/thermodynamic unfolding trajectory. Missing observation:
recombinant-TTR urea/acid-dissociation time courses (or HDX/MS) for WT vs each
variant, with matched stabiliser arms; the raw PRIDE project PXD071902
("MS Footprinting ... Kinetic Stabilizers ... Pathogenic Mutations") appears to
be exactly such an experiment, but its raw-file endpoints were unreachable from
this network, so I did not use its results. The age dependence of WT
("senile") deposition likewise needs an age-stratified autopsy/imaging cohort;
GTEx-derived donor ages were not available in the Atlas matrix, so it is not
re-derived. Mendelian randomization is inappropriate (rare alleles, no suitable
GWAS summary statistics) and was not attempted.

---

# Link 2 — TTR → tafamidis: does the drug bind and stabilise the disease-relevant quaternary state?

## 2.1 Drug identity established from three independent chemical sources (direct data, not a database conclusion)

Tafamidis appears in the PDB as HET residue `3MI`. I pulled the RCSB ligand CIF,
the PDBe compound-summary JSON, and the ChEBI entity page (CHEBI:78538, located
via PDBe cross-reference) and compared them with RDKit
(`scripts/chem_identity.py`, `results/chem_identity.json`):

- all three give formula **C14H7Cl2NO3, MW 308.12**, and the InChIKey computed
  independently from the ChEBI and PDBe SMILES is identical
  (**TXEIIPDJKFWEEC-UHFFFAOYSA-N**), matching the PDBe header key.
- Atom counts measured directly from the deposited 3TCT coordinates: 14 C,
  2 Cl, 1 N, 3 O = 20 heavy atoms, exactly matching the SMILES heavy-atom count.
- RDKit descriptors: Crippen logP 4.50 (lipophilic), TPSA 63.3, HBD 1 (the
  carboxylic acid), 2 rotatable bonds, three rings — a rigid, lipophilic,
  weakly acidic molecule suited to a deep hydrophobic channel.

## 2.2 Direct binding measurement: seven independent co-crystal structures

PDBe search returns 12 tafamidis–TTR entries; I downloaded and rebuilt the
tetrameric biological units for WT (3TCT 2012, 6E6Z 2019), V122I (4HIS),
V30M (6E72), D38A (6E77), S52P neutron (6FFT) and A97S (8YQD), plus apo WT 1TTA
(`scripts/binding_geometry.py`, `scripts/cross_structure.py`).

**Binding geometry (my measurements from raw coordinates):**

- Tafamidis binds in **both** central-channel pockets; every pocket is formed
  by residues from **two different dimers** (contact chains A–C and B–D), i.e.
  each bound drug physically bridges the dimer–dimer interface.
- Conserved pocket (≤4.5 Å, mature numbering): **13, 15 (Lys), 17, 54 (Glu),
  106 (Thr), 108, 109, 110, 117 (Ser), 118, 119 (Thr)** — pocket-set Jaccard
  0.82–1.00 across the six tetrameric co-crystals, WT and mutant alike. The
  seventh entry, 8YQD (A97S), was deposited as a dimer; its partial pockets
  still share the same 10–11 residues (Jaccard 0.64–0.91) but cannot be used
  for cross-dimer claims.
- Shortest protein–ligand distances 2.58–3.42 Å (van der Waals contact range);
  the clearest electrostatic interaction is the ligand carboxylate oxygen to
  **Lys15 NZ at 3.29 Å in 6E6Z** (symmetry-related Lys15 on the opposite dimer
  in the second site). In 3TCT the ligand is modelled in two symmetry-related
  orientations at 0.25 occupancy, where the closest polar contact is 4.2 Å: the
  binding there is overwhelmingly hydrophobic, and I do not claim H-bonds the
  coordinates do not support.
- **Ligand burial: 94.5% (6E6Z) and 95.8% (3TCT)** of the free-ligand SASA is
  removed on binding (Shrake–Rupley, free vs complex; `scripts/rmsd_burial.py`).
- The pocket is the physiological hormone channel: all three UniProt-annotated
  thyroxine-contact residues (mature 15, 54, 117) line the tafamidis pocket
  (`results/t4_overlap.json`).
- Apo control 1TTA contains **zero HET records** — the channel exists empty in
  the drug-free tetramer.
- Pocket preorganisation: Cα RMSD apo 1TTA → bound structures is only
  0.082–0.389 Å at pocket residues (global 0.44–1.03 Å) — rigid-body binding
  with essentially no induced fit.
- Occupancy in the raw records: 0.25 (3TCT, orientation-disordered), 0.43–0.62
  (6E72/6E77/6FFT), 0.5 (6E6Z); 4HIS (V122I) shows single-site occupancy —
  partial, measurable site occupancy rather than modelled-at-1 artefact.

**Mutation check from raw SEQRES:** within the analysed set, each mutant co-crystal differs from the WT
mature sequence at exactly its advertised position (I122 in 4HIS, M30 in 6E72,
A38 in 6E77, P52 in 6FFT, S97 in 8YQD) and the two "WT" structures differ
nowhere — confirming the drug engages wild-type tetramers and all five
pathogenic variants (four tetrameric co-crystals plus the A97S dimer) in the
same pocket.

## 2.3 Independent conformation check (prediction-tier, used only as validation)

AutoDock Vina could not be installed (no wheel; requires Boost C++), so no
docking was performed and none is implied. Instead (`scripts/conformer_check.py`):
30 conformers were embedded from the ChEBI SMILES and MMFF94-optimised; the
lowest-energy conformer aligns to the crystallographic 6E6Z ligand (element-aware
assignment + Kabsch) at **0.27 Å heavy-atom RMSD**. The bound geometry is a
chemically realistic minimum-energy conformation — a prediction supporting, not
substituting for, the crystallography.

## 2.4 Does binding mean stabilisation? What the geometry can and cannot prove

Mechanistic inference available directly from coordinates: each tafamidis
molecule is 95% buried inside the central channel and simultaneously contacts
subunits from both dimers, with a Lys15 carboxylate salt bridge across the
dimer–dimer boundary. A molecule glued across the weak interface raises the
energetic cost of separating those dimers — i.e. the structure contains a
physical mechanism for kinetic stabilisation, and the drug occupies the
disease-relevant tetrameric state (not monomer or fibril). V122I local
analysis (`scripts/v122i_local.py`) shows the pathogenic Ile122 adds one
methylene at that same interface (side-chain contacts ≤4 Å go from 4 to 10,
backbone RMSD 0.18 Å, no clashes), and 4HIS shows tafamidis still binding that
mutant tetramer.

What is **not** directly measured here: a change in dissociation/unfolding
rate or equilibrium upon adding tafamidis. No unfolding curve, kinetic trace
or affinity constant was reproduced from raw data in this environment
(PRIDE raw files unreachable; no wet-lab). Therefore "tafamidis binds TTR in
the tetrameric state" is **direct measurement**; "tafamidis stabilises the
tetramer" is a strong, geometry-grounded **mechanistic inference**, one step
short of the perturbation-level label. Closing it needs the controlled
biophysical assay (e.g. urea-dissociation intrinsic-fluorescence time courses,
WT vs V122I/V30M, ± tafamidis, with vehicle control) or the footprinting
raw data reprocessed end-to-end.

## 2.5 Link 2 verdict

Binding itself is established at the **direct measurement** level with
**independent convergence** (seven co-crystals across WT and five pathogenic
variants, three-source chemical identity, 95% burial, cross-dimer bridging,
empty-channel negative control, sub-ångström independent-conformer agreement).
Stabilisation is mechanistically demonstrated by the bridging geometry but
remains an inference until a matched kinetic/thermodynamic perturbation is
recomputed from raw data. Nothing in the measured geometries contradicts
binding; the only adverse observations are partial site occupancies and the
weak/absent short H-bonds in the orientation-disordered 3TCT model, which are
reported as-is.

---

# Overall conclusion

- **Disease → TTR:** strong. The protein in the heart deposit is TTR with
  wild-type sequence (8E7D) or a single ClinVar-pathogenic substitution
  (7OB4/V30M); pathogenic alleles are numerous, buried fold-destabilisers with
  the expected population-genetic spectrum, and the deposited fibril core is
  built from native-interface segments in a cross-β state the tetramer must
  rearrange to reach. The dissociation *kinetics* and the age dependence are
  the two observations not re-derived here.
- **TTR → tafamidis:** binding is directly measured and independently
  converged; stabilisation follows from the cross-dimer, 95%-buried channel
  geometry but is not itself re-measured kinetically in this rebuild.
- No link was promoted beyond what the executed commands support. Docking was
  attempted, failed on toolchain availability, and is reported rather than
  replaced with a weaker proxy.

## Reproducibility index

- Structural pipeline: `scripts/struct_lib.py` (BIOMT tetramer builder),
  `binding_geometry.py`, `hbond_detail.py`, `interface_analysis.py`,
  `variant_structural_mapping.py`, `rmsd_burial.py`, `fibril_analysis.py`,
  `fibril_axis.py`, `cross_structure.py`, `v122i_local.py`.
- Variants/population: `parse_vep_variants.py`, `vep_post.py`, `vep_freqs.py`,
  `mygene_map.py` (unused; BioMart route used instead).
- Chemistry: `chem_identity.py`, `conformer_check.py`.
- Omics: `de_44856.py`, `annotate_de.py`, `atlas_marker_check.py`,
  `atlas_tissue_empirical.py`, `ttr_tissue.py`.
- All headline numbers are mirrored in
  `/app/analysis/results/master_summary.json` and the per-analysis JSON/TSV
  files cited inline.
