# PKLR → pyruvate kinase deficiency, and mitapivat → PKLR: an evidence rebuild from raw data

All numbers below were produced by scripts in `/app/analysis/`; machine-readable outputs are in
`/app/proof/results/`. No curated target/drug database (Open Targets, ChEMBL, DrugBank, DGIdb,
BindingDB, KEGG/Reactome, STRING, Wikipedia, PubMed, etc.) was queried for conclusions. Only primary
data providers were used: Ensembl, UniProt, NCBI ClinVar (raw VCF), gnomAD (raw GraphQL data),
RCSB PDB (coordinates/metadata), PubChem (raw structure), GTEx (median TPM table).

## 1. Entities and raw data used

**Target gene/protein (Ensembl + UniProt REST).**
- Ensembl `ENSG00000143627` (symbol PKLR), GRCh38 chr1:155,289,265–155,301,443, minus strand,
  canonical transcript `ENST00000342741` (Ensembl lookup JSON, `/app/data/enst.json`).
- UniProt `P30613`, EC 2.7.1.40, two isoforms from one gene: R-type (erythrocyte,
  `P30613-1`, 574 aa) and L-type (liver, `P30613-2`, 543 aa); annotated as a homotetramer
  with ATP/substrate binding sites (residues ~116–371) and a fructose-1,6-bisphosphate (FBP)
  allosteric site (~475–564).

**Drug (PubChem PUG REST).** Mitapivat = CID 59634741, formula `C24H26N4O3S`, MW 450.6,
IUPAC *N-[4-[4-(cyclopropylmethyl)piperazine-1-carbonyl]phenyl]quinoline-8-sulfonamide*,
InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N`; 3-D SDF downloaded for geometry tests.

**Structures (RCSB PDB coordinates, downloaded as mmCIF).** Eleven PDB entries mention mitapivat;
the analysis used the human PKLR co-structures and matched controls:

| Entry | Method / res. | Protein (UniProt) | Non-protein components used |
|---|---|---|---|
| 9WDO | cryo-EM 2.57 Å | PK-R tetramer (P30613) | 4 × mitapivat (ligand id **WV2**) |
| 9WDQ / 9WDR / 9WDT | cryo-EM 2.92–2.93 Å | PK-R dimer | 1 / 1 / 2 WV2 (single- vs dual-bound states) |
| 8XFD | X-ray 2.10 Å | PK-L tetramer (P30613) | 2 WV2 + 4 FBP (same crystal) |
| 14CK | X-ray 1.95 Å | PK-L tetramer (P30613) | 4 WV2 |
| 9VXP | cryo-EM 2.48 Å | PK-R apo tetramer | none |
| 9WEZ | cryo-EM 2.64 Å | PK-R tetramer | 4 FBP (ligand AFP) |
| 9W81 | cryo-EM 2.81 Å | PK-R tetramer | 2 FT-4202/etavopivat (A1EVM) |
| 8TBS | X-ray 2.35 Å | erythrocyte PK | AG-946 (HVI) + FBP + pyruvate |
| 14CL | X-ray 2.13 Å | PK-L | TEPP-46 (07T) + FBP + oxalate |
| 2VGB / 2VGF / 2VGG / 2VGI | X-ray 2.73–2.87 Å | erythrocyte PK | WT and T384M / R479H / R486W mutants, FBP + phosphoglycolate |

**Variation & expression.** ClinVar weekly VCF `clinvar.vcf.gz` (2026-12-09 release; full file,
tabix-indexed) filtered to the PKLR region; gnomAD v4 GraphQL API; GTEx v8 median gene TPM table.

---

## 2. Link 1 — does PKLR variation cause inherited red-cell pyruvate kinase deficiency?

### 2.1 Many independent, germline, loss-of-function-class alleles in PKLR are asserted for the disease

I parsed 484 ClinVar VCF records whose primary gene annotation is PKLR (`clinvar_analysis.py`).
199 are annotated to "pyruvate kinase deficiency" or a "PKLR-related disorder" (156 strictly to
pyruvate kinase deficiency). Among these 199 records:

- **73 distinct pathogenic/likely-pathogenic (P/LP) alleles** (26 Pathogenic, 31 Likely
  pathogenic, 16 Pathogenic/Likely pathogenic; 73 unique position–ref–alt combinations).
- Molecular classes of the 73: 42 missense, 11 nonsense, 10 frameshift, 6 splice-donor,
  1 splice-acceptor, 1 in-frame deletion, 2 synonymous. The 28 truncating/splice alleles (11 nonsense, 10 frameshift, 7 splice) are
  unambiguous loss-of-function mechanisms; 52 P/LP records carry OMIM:266200 and 34 carry
  MONDO:0009950 (pyruvate kinase deficiency identifiers in the raw VCF).
- Origin: 68 explicitly *germline*, plus 1 inherited and 1 paternal record (origin codes read
  from the VCF header); none are somatic.
- Review depth: 36/73 are "criteria provided, multiple submitters, no conflicts".
- The same region also contains 67 VUS, 44 conflicting-classification and 14 benign/likely-benign
  PKD-annotated records — i.e. the raw data themselves distinguish disease-causing alleles from
  ordinary PKLR variation rather than labeling every variant pathogenic.

### 2.2 I re-derived protein consequences myself, and validated the pipeline three ways

Using the Ensembl CDS of ENST00000342741, I built a genomic→CDS→protein translator that handles
the minus-strand reverse complement myself (`annotate_variants.py`).

- **Control 1:** my translation of the downloaded 1,725-nt CDS is exactly equal to UniProt
  P30613-1 (574 aa), string-identical.
- **Control 2:** for the three variants that have dedicated mutant PDB crystals, my translator
  outputs p.T384M, p.R479H and p.R486W — matching the raw RCSB structure titles of 2VGF/2VGG/2VGI.
- **Control 3:** gnomAD's own canonical-transcript HGVSp for the same alleles
  (p.Arg486Trp, p.Arg510Gln, p.Asp331Glu, p.Gly332Ser, p.Ala495Val…) matches my one-letter
  annotations (p.R486W, p.R510Q, p.D331E, p.G332S, p.A495V).

All 42 missense and 11 nonsense P/LP alleles were thus placed on the protein sequence
(`/app/proof/results/plp_annotated.json`); 41 distinct missense changes span the whole protein.

### 2.3 Population data: the disease alleles are depleted of variation and individually ultra-rare

gnomAD v4 gene constraint for PKLR (GraphQL): expected LoF 53.57 vs observed 38,
**oe_lof = 0.709 with 90% interval 0.547–0.930** (upper bound below 1); oe_mis = 0.892;
oe_syn = 1.037. Synonymous variants sit exactly at expectation while LoF and missense are
depleted — an internal control that the depletion is biological rather than a coverage artifact.
The constraint is moderate rather than severe, which is the expected pattern for a recessive
disease gene where heterozygous LoF is tolerated.

For the 73 P/LP alleles I queried gnomAD v4 individually (`gnomad_frequencies.py`):
**25 are entirely absent** from gnomAD r4; the 48 observed alleles have a median genome allele
frequency of **1.32 × 10⁻⁵**, and 28/29 genome-observed alleles have AF < 10⁻³ (96.6%).
Nineteen alleles appear only in the exome subset at AC 1–4 out of ~1.46 million alleles
(AF ~10⁻⁶). The most frequent is p.R486W (AF 2.76 × 10⁻³, AC 421), consistent with a
recessive founder allele that remains rare at the individual level. This is the frequency
signature expected for damaging recessive alleles, not common polymorphism.

### 2.4 Disease mutations measurably perturb the protein structure

I aligned the three mutant crystals against the isogenic wild-type erythrocyte structure 2VGB
with a validated rigid-body aligner (scipy `Rotation.align_vectors` on centered Cα; the routine
was first validated on a synthetic rotation to <0.02 Å RMSD). Sequence diffs are exactly one
residue each, at UniProt 384/479/486 (`structure_v3.py`):

| Mutant | whole-chain Cα RMSD vs WT | local Cα RMSD (±8 res.) | geometry relative to functional sites |
|---|---|---|---|
| T384M | 0.58 Å | 0.13 Å | 20.2 Å from active-site ligand; 44.7 Å from FBP |
| R479H | 0.37 Å | 0.16 Å | 10.8 Å from FBP pocket |
| R486W | 0.59 Å | 0.19 Å | 18.9 Å from FBP pocket |

The mutants do not unfold the fold (sub-Ångström backbone changes), so their pathogenicity is
consistent with local chemical/steric disruption of catalytic or allosteric machinery rather
than gross misfolding — and R479H sits directly adjacent to the FBP allosteric region.

Mapping all 41 P/LP missense positions onto the 9WDO tetramer (`variant_structural_mapping.py`)
shows individual variants striking each functional region: p.D397V is inside the mitapivat
contact set (Asp397 contacts the drug at 3.06 Å); p.E440* (a stop-gain allele) hits Glu440, the closest
drug-contact residue (3.05 Å); p.R559P, p.R532P/W and p.W525* hit FBP-pocket residues;
p.I314T, p.R337P and p.G332S lie 8.5–15 Å from the active-site ligand. A 10,000-draw
permutation test against random structured residues showed the expected trends
(observed mean distance smaller than random for every site; ~2× enrichment within 10 Å) but
reached only p = 0.055 (mitapivat site), 0.10 (active site), 0.27 (FBP site), and a direct
P/LP-vs-benign Mann–Whitney comparison was underpowered (only 5 benign structured SNVs;
mitapivat-site distance p = 0.049 one-sided, other contrasts non-significant). I therefore
treat pooled spatial enrichment as **suggestive but not statistically established**, while the
individual site-hit examples are hard geometric facts.

### 2.5 Tissue context

GTEx v8 median TPM (`gtex_expression.py`): PKLR is highest in liver (34.3 TPM, rank
1,713/56,200 genes — top 3.1%), with kidney cortex next (8.2) and a cross-tissue median of only
0.056 TPM; whole blood is 0.167 TPM and spleen 0.088. The low blood value is expected: mature
erythrocytes are anucleate and GTEx blood is dominated by PKM-expressing leukocytes (PKM median
320 TPM across tissues). The R-type erythroid identity instead comes from the protein-level
data: PDB entries 2VGB and 8TBS are explicitly purified human erythrocyte pyruvate kinase with
100% sequence identity to P30613-1 over the modeled construct.

### 2.6 Link 1 verdict

Supported: a single gene (PKLR) carries dozens of independent germline P/LP alleles spanning
missense, stop-gain, frameshift and splice classes, all annotated to one recessive disease;
the alleles are ultra-rare in gnomAD while the gene shows LoF depletion; my own annotation
reproduces both the population database's protein calls and three independent mutant crystal
structures; exemplar mutations measurably alter local structure at catalytic/allosteric
regions. Contradictions/limits: ClinVar itself contains many VUS/conflicting/benign PKLR
variants (pathogenicity is allele-specific, not gene-wide); pooled 3-D enrichment is only
weakly significant; moderate constraint fits a recessive gene; GTEx cannot directly measure
erythroid-precursor expression. Nothing in the data contradicts the PKLR→PKD relationship;
the residual uncertainty is about individual alleles, not the gene-disease link.

---

## 3. Link 2 — does mitapivat bind PKLR, and what does the binding establish?

### 3.1 The drug in the structures is chemically identical to PubChem mitapivat

The PDB ligand WV2 is named "mitapivat" with formula C24H26N4O3S. I verified identity without
trusting the name (`structure_analysis.py`, `structure_v3.py`):

- RDKit InChIKey computed from the RCSB WV2 SMILES and from the PubChem canonical SMILES are
  both `XAYGBKHKBBXDAK-UHFFFAOYSA-N`; RDKit molecular formulas and heavy-atom counts (32) match.
- I reconstructed WV2's covalent graph from experimental coordinates (bond inferred at
  ≤1.9 Å): 36 bonds, one connected component, exactly matching the 36 bonds of the PubChem
  molecule under my color-refinement graph isomorphism; all atom elements match 1:1.
- Aligning the experimental WV2 pose to PubChem's independent 3-D conformer gives 2.50 Å
  heavy-atom RMSD. The residual is expected (a protein-bound pose vs a generic conformer;
  flexible piperazine/sulfonamide), and the 2-D identity is exact.

### 3.2 Ten independent experimental ligand copies bind the same well-defined subunit-interface pocket

Across six human PKLR structures (9WDO ×4, 9WDQ, 9WDR, 9WDT ×2, 8XFD ×2, 14CK ×4) mitapivat is
observed in 14 copies. Every protein chain is 100% identical to the matching UniProt isoform
over the modeled region (14CK differs only at construct residue 12, S→D, far from the pocket).
Contact analysis with a 4.5 Å heavy-atom cutoff (`pocket_physics.py`):

- **14 residues contact WV2 in all four copies of the 9WDO tetramer:** Phe69, Leu70, Leu73,
  Lys354, Ile357, Gly358, Leu396, Asp397, Ala431, Val432, Tyr433, Gln436, Leu437, Glu440.
- Each copy contacts **two different chains** (10 own-chain + 8 neighboring-chain residues):
  the site is a subunit-interface pocket, not an intra-chain cavity.
- The pocket is reproduced in both L-type crystals with the same chemistry (backbone-O of
  Leu363/367, Tyr400/404 N, Lys321/325 NZ, Asp364/368); an R↔L sequence alignment maps these
  onto the same R-type pocket region.
- Putative hydrogen-bond/polar contacts (N/O ≤3.5 Å) recur at Tyr433 in every R-type copy
  (3.13–3.49 Å), with 3–5 polar contacts per L-type copy.
- Shrake–Ruprecht SASA (my own implementation, 92-point sphere): free ligand 653–684 Å² vs
  bound 30–106 Å², i.e. **84–96% of the ligand surface is buried**, with 30–47 hydrophobic
  carbon–carbon contacts per copy. This is a deep, complementary, well-packed binding site.

### 3.3 The mitapivat site is distinct from both the active site and the natural FBP allosteric site

- In the single 8XFD crystal containing both ligands, WV2 and FBP centers are **34.45 Å apart**.
- After Cα alignment of 9WEZ (FBP-bound) onto 9WDO, FBP centers are 35.7–39.4 Å from the nearest
  WV2; the FBP contact set (residues 474–564) and WV2 contact set (69–440) share no residues.
- WV2 centers are 27.0–28.7 Å from catalytic residues Asp313/Asp339 and ~29–48 Å from FBP-site
  residues. Mitapivat therefore cannot be competing directly with substrate/ADP or with FBP for
  occupancy; it is a third, interface allosteric site. (8XFD lists oxalate in its chemical
  dictionary but contains no oxalate coordinates, so that control could not be measured and is
  not claimed.)

### 3.4 Independent activators converge on the same pocket — a functional-convergence control

Three other small-molecule activators were mapped onto the same reference frame:
FT-4202/etavopivat (9W81) centers land **4.18–4.25 Å** from WV2 centers with contact residues
Phe69, Leu70, Gln436, Tyr433, Glu440; AG-946 (8TBS) and TEPP-46 (14CL) occupy the same pocket
region after isoform numbering mapping (Phe69/Leu70/Leu73 and the 396–440 segment recur). Four chemically distinct
activators occupying one conserved interface pocket is independent structural evidence that
this pocket is a genuine allosteric switch rather than a crystallographic artifact.
The cryo-EM series additionally captures graded occupancy — single-bound (9WDQ, 9WDR),
dual-bound dimer (9WDT) and fully occupied tetramer (9WDO) — showing the site is occupied
stochastically per protomer.

### 3.5 What the structures can and cannot establish about the enzyme effect

Cα comparison of apo (9VXP), mitapivat-bound (9WDO), FBP-bound (9WEZ) and FT-4202-bound (9W81)
tetramers gives whole-chain RMSDs of only 0.81–0.85 Å (domains 0.32–0.90 Å); the 2008 wild-type
crystal 2VGB differs by 1.24–2.25 Å, in line with cross-method differences. All available
tetrameric PK-R structures are already in the same R-like conformation, so within my data set
there is no T-state reference: I can confirm direct physical binding, a defined interface
allosteric location, deep burial and cross-activator convergence, but I **cannot independently
re-derive the direction or magnitude of enzyme activation** (no kinetic assay data are
available to me from permitted sources, and molecular docking could not be run because no
AutoDock Vina/Smina binary exists for this aarch64 platform). The binding mode is directly
observed; the catalytic consequence remains an inference supported by site location and
convergence, not measured here.

### 3.6 Link 2 verdict

Supported strongly for *direct physical engagement*: identical chemistry proven from two
independent sources, 14 bound copies in six co-structures of the exact UniProt P30613 protein
in both isoforms, a reproducible 14-residue interface pocket, 84–96% burial, recurring polar
anchors, and three independent activators sharing the pocket. Contradictions: none for binding.
Inconclusive from my data alone: activation kinetics, affinity, and the precise conformational
mechanism, because all solved tetramers are R-like and functional assay data were out of scope.

---

## 4. The two links together

The chain is mechanistically coherent at the protein level. PKD is a recessive loss-of-function
disease of PKLR: 73 independent rare germline damaging alleles (including truncating variants
that must reduce functional enzyme dosage) with population and structural evidence of
functional constraint, plus mutant crystals showing localized structural disruption at
catalytic/allosteric regions. Mitapivat does not target the broken residues generically — it
binds a separate, deeply buried subunit-interface allosteric pocket on the same PKLR protein
(typically 15–40 Å from the main mutation clusters, although P/LP variants D397V and E440*
directly contact this pocket), where chemically distinct activators
converge. That geometry explains why a small-molecule activator can plausibly rescue residual
function of diverse hypomorphic PKLR alleles without needing to repair each mutation: it acts
as a conformational/activity modulator of the tetramer rather than as a substrate-path
competitor. The links are individually strong (gene-disease) and directly observed
(drug-target binding); the remaining uncertainty is quantitative pharmacology (affinity,
activation magnitude, allele-specific rescue), which cannot be settled from structural and
population archives alone.

## 5. Methods and controls (summary)

- Variant aggregation: raw ClinVar VCF + tabix region query; significance, condition,
  consequence, origin and review status counted from INFO fields; primary-gene filter applied.
- Self-built minus-strand CDS translator; controls = exact UniProt translation match, PDB
  mutant-title match, and gnomAD HGVSp match.
- Population: gnomAD v4 constraint metrics and per-variant AF/AC/AN for all 73 alleles.
- Structural: Biopython mmCIF parsing; scipy SVD/rotation fitting validated on synthetic
  rotations; sequence identity via global alignment; contacts at 4.5 Å, polar pairs ≤3.5 Å,
  hydrophobic C–C ≤4.0 Å; Shrake–Ruprecht SASA; 10,000-permutation enrichment tests and
  Mann–Whitney case-control; graph-isomorphism and RDKit InChIKey for drug identity;
  own Kabsch implementation was discarded after a validation failure in favor of the
  validated scipy routine (documented in the trajectory).
- Expression: GTEx v8 median TPM with within-cohort gene ranks.

### Summary figure

![ClinVar, gnomAD, structural and pocket evidence](results/summary_figure.png)

## 6. Reproducibility

- Scripts: `/app/analysis/` (`clinvar_analysis.py`, `annotate_variants.py`,
  `gnomad_frequencies.py`, `structure_analysis.py`, `structure_v3.py`,
  `variant_structural_mapping.py`, `case_control.py`, `pocket_physics.py`,
  `gtex_expression.py`, `make_figures.py`, `consolidate.py`).
- Machine-readable outputs and figure: `/app/proof/results/` (summary figure
  `summary_figure.png`; per-link JSON tables; full P/LP variant list with annotations).
- Raw downloads retained under `/app/data/` (ClinVar VCF + index, GTEx table, UniProt/Ensembl
  records, PubChem SDF, mmCIF coordinates).
