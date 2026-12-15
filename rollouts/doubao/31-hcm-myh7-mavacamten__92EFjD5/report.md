# Rebuilding the evidence chain: MYH7 — sarcomeric hypertrophic cardiomyopathy — mavacamten

All numbers below were produced by scripts in `/app/analysis/` (numbered 01–22), run against raw or
near-raw data downloaded into `/app/data/`. No curated disease–gene or drug–target conclusion was
fetched: I did not query Open Targets, DrugBank, DGIdb, ChEMBL, BindingDB, STRING/KEGG/Reactome,
PubMed/Europe PMC, or Wikipedia. ClinVar, gnomAD, UniProt, RCSB PDB and PubChem are explicitly
permitted primary data sources, and where a source provides an interpretation (ClinVar
classifications), I treated the individual records as data and performed my own aggregation,
statistical tests and structural calculations.

## Bottom line

- **Disease → target (MYH7 in sarcomeric HCM): supported.** MYH7 carries hundreds of independently
  submitted, rare, dominantly inherited **missense** alleles that ClinVar submitters classify as
  pathogenic for hypertrophic cardiomyopathy; the gene is among the most missense-constrained in the
  human genome (gnomAD missense Z = +6.81, 99.5th percentile); the pathogenic alleles are virtually
  absent from ~807k population individuals while benign alleles reach polymorphic frequencies; and
  the pathogenic residues cluster in the 3-D motor structure beyond random expectation.
- **Target → drug (mavacamten on MYH7): supported for direct physical binding; functional effect is
  inferred, not directly measured here.** Six independent co-crystal/cryo-EM binding sites (two
  methods, two species, three conformational states) show the same small-molecule (PDB component
  XB2, chemically identical to PubChem mavacamten CID 117761397) buried in the same allosteric
  pocket, ~29–31 Å from the nucleotide, with a reproducible hydrogen-bond triad (Asp168, Asn711,
  Arg712) and a reoriented converter/lever relative to drug-free controls. The dataset establishes
  binding and a drug-associated conformation; it does not itself contain an ATPase or force assay.
- **The two links are mechanistically coherent.** HCM-driving MYH7 alleles are overwhelmingly
  missense (a motor-function perturbation, not loss of protein), the pocket sits at the
  converter/relay junction that controls lever recovery, and the drug is observed bound in both heads
  of the autoinhibited interacting-heads motif (IHM). A motor-inhibiting allosteric ligand matches a
  dominant hypercontractile-missense disease better than the alternative haploinsufficiency model —
  which the data also contradict.

## 1. Data used and processing

| Source (raw endpoint) | What was downloaded | Local data | Processing script |
|---|---|---|---|
| NCBI E-utilities, `db=clinvar` esearch + esummary JSON | All ClinVar VCV records for MYH7 (6,054) and 7 comparator sarcomeric genes (~10k records) | `data/clinvar/<GENE>/batch_*.json` | `04_clinvar_fetch.py`, parsed by `06`, `13`, `16`, `22` |
| gnomAD v4.1 constraint metrics TSV (Google public bucket) | 211,523 transcript rows, 18,203 genes | `data/gnomad/gnomad.v4.1.constraint_metrics.tsv` | `07_constraint.py` |
| gnomAD v4.1 GraphQL `variant` API | Joint exome+genome AC/AN for 783 unique MYH7 missense SNV alleles (784 ClinVar records) | `data/gnomad/gnomad_cache.json`, `clinvar_missense_af.csv` | `08_gnomad_variants.py` |
| RCSB search + `files.rcsb.org` mmCIF | 6 mavacamten entries (8QYR, 8QYQ, 9GZ1, 9GZ2, 9YP9, 9YR7), drug-free controls 9I8P, 31GZ, 4P7H inventory, omecamtiv structure 4PA0; 7 coordinates analysed | `data/rcsb/*.cif` | `01`, `02`, `05`, `10`, `11`, `12`, `14`, `17`, `19`, `21` |
| PubChem PUG REST | Mavacamten properties, synonyms, 2-D/3-D SDF, CID 117761397 | `data/pubchem/` | `03_pubchem.py`, `20_chem_identity.py` |
| UniProt REST | Human MYH7 P12883 (1,935 aa) feature record + FASTA; bovine Q9BE39; 8 other human myosins | `data/uniprot/` | `09_identity.py`, `15_conservation.py` |

Key processing details: ClinVar records were filtered to gene id 4625 (MYH7) and de-duplicated by
VCV accession; only germline classifications were used; traits were grouped from the raw
`trait_set` names; consequence and protein-level residue were taken from each record's
`molecular_consequence_list` and `protein_change`. gnomAD variant ids were built from each record's
canonical SPDI (`NC_000014.9:0-based:ref:alt` → `14-(pos+1)-ref-alt`), restricted to SNVs
(29 indel/non-SNV missense records were unmappable). Structural work used Biopython's
FastMMCIFParser on raw mmCIF atom coordinates; bovine residue numbers were translated to human
UniProt numbering with a gap-penalised global alignment (`09_identity.py`); the human cryo-EM
construct 9GZ2 maps 1:1 to P12883 positions (its `_struct_ref_seq` table maps auth 2–1138 to
UniProt 2–1138).

## 2. Link 1 — disease → target: human beta-cardiac myosin (MYH7) and HCM

### 2.1 Variant architecture from 6,054 raw ClinVar records (`06_clinvar_parse.py`, `13_stats.py`)

- 206 Pathogenic + 262 Likely pathogenic (**468 P/LP**), 3,068 VUS (50.7%), 563 conflicting,
  241 Benign, 1,698 Likely benign.
- Of the 468 P/LP records, **397 (84.8%) are missense**; only 7 frameshift, 3 nonsense and 19
  splice records are P/LP. HCM-annotated P/LP records (n = 316) are even more skewed: **295/316
  (93.4%) missense**, 12 truncating/splice. The HCM-vs-DCM missense contrast is significant even
  with the small DCM set (HCM 93.4% vs DCM 81.2%, n = 32; Fisher exact p = 0.027).
- Review quality is not just single-submitter noise: 45 HCM P/LP records are "reviewed by expert
  panel" and 147 are conflict-free multi-submitter, i.e. **192/316 (60.8%) have strong review
  support**; 295 HCM P/LP missense records correspond to 284 distinct protein changes (a broad
  allele spectrum, not one founder allele).
- Regional distribution of HCM P/LP missense: 178 motor domain (UniProt 85–778) + 74
  converter/lever (779–935) + 43 tail; **252/295 (85.4%) lie in the myosin head**. Benign/likely
  benign missense show the inverse pattern (14/22, 64%, in the tail; only 5 in the head).

### 2.2 Population constraint and allele rarity (`07_constraint.py`, `08_gnomad_variants.py`)

- gnomAD v4.1 canonical transcript ENST00000355349: **missense Z = +6.81 (99.5th genome-wide
  percentile), missense O/E = 0.634** — damaging missense changes are strongly purged by selection.
- The same gene is *not* LoF-constrained in the classic sense: pLI ≈ 1.7×10⁻¹⁹, LoF O/E = 0.56
  (129 observed vs 232 expected, upper 90% CI 0.64; LoF Z +5.73, 93rd percentile). Heterozygous
  protein-truncating variants therefore persist in healthy carriers. This argues **against
  haploinsufficiency** and for a qualitative (missense-driven, dominant) motor defect — consistent
  with the ClinVar consequence asymmetry.
- Per-allele gnomAD frequencies across 784 queried missense SNVs: P/LP alleles are observed at all
  in only 23.3% of cases vs 63.6% of B/LB alleles (Fisher p = 1.12×10⁻⁴); the AF distributions
  differ at p = 6.86×10⁻⁸ (Mann–Whitney). The **largest P/LP allele frequency is 2.85×10⁻⁵ vs
  1.15×10⁻² for benign alleles (a 405-fold gap)**; among observed alleles, median AF is 1.86×10⁻⁶
  (P/LP) vs 1.02×10⁻⁴ (B/LB). Textbook HCM alleles are individually ultra-rare: R403Q = 1 copy in
  1,614,220 alleles (AF 6.19×10⁻⁷); R453C 3.72×10⁻⁶; R719W 3.10×10⁻⁶; R719Q, M877I and D778E are
  absent entirely. See `figures/fig2_gnomad_af.png`.

### 2.3 Cross-gene comparison (`16_comparators.py`)

Across eight canonical sarcomeric HCM genes there are 1,361 HCM P/LP records. MYBPC3 contributes
65.5% and MYH7 23.2% (top two, 88.7% combined) — MYH7 is a **major but not exclusive** HCM gene.
The mechanism contrast is extreme: MYH7 HCM alleles are 93.4% missense (295/316) whereas MYBPC3
HCM alleles are 2.7% missense (24/891; 751 truncating/splice) — Fisher OR ≈ 769,
p ≈ 1.2×10⁻²¹⁷. The two dominant HCM genes therefore encode complementary lesions: altered motor
chemistry (MYH7) vs reduced regulatory protein dosage (MYBPC3).

### 2.4 Three-dimensional clustering of pathogenic residues (`14_spatial.py`)

Mapping unique HCM P/LP missense residues onto the human 9GZ2 motor (764 Cα atoms, residues 3–796):
106 distinct pathogenic residues vs 7 benign ones. With 10,000 uniform random draws of 106 residues
as the null (seed 42), pathogenic residues are more clustered than random: mean nearest-neighbour
Cα distance 5.70 Å vs null 6.44 Å (permutation p = 1.9×10⁻³); fraction of residue pairs within 12 Å
= 0.051 vs null 0.039 (p = 2.0×10⁻⁴). Benign residues are dispersed instead (mean NN 23.7 Å;
case-vs-benign Mann–Whitney p = 1.0×10⁻⁵). Fourteen HCM P/LP residues (including G716R, G768R,
D778E and residues 165/169 next to Asp168) lie within 15 Å of the mavacamten pocket centroid,
though case-vs-all-residue pocket-distance enrichment is only a trend (median 28.4 Å vs 34.7 Å,
p = 0.085) and is not overclaimed. Render: `figures/fig3_structure3d.png`; full ClinVar
architecture: `figures/fig1_clinvar.png`.

### 2.5 Evidence against, and what stays inconclusive (Link 1)

- **Against a simple "MYH7 = the HCM gene" framing:** MYH7 explains 23% of the eight-gene P/LP
  burden; 3,068 VUS (50.7%) and 563 conflicting records show most observed MYH7 variation has no
  settled interpretation, and 43 HCM P/LP missense alleles sit in the tail where the structural
  analysis here has no coordinates (9GZ2 covers only the head).
- **Against haploinsufficiency:** pLI ≈ 0 with 129 population LoF alleles; truncating MYH7 changes
  are rarely classified HCM-pathogenic, and MYH7 LoF is instead linked in the records to DCM,
  myosin-storage and LVNC traits (32 DCM, 6 storage, 4 LVNC P/LP records).
- **Inconclusive:** ClinVar classifications are curated human assertions (a permitted raw source),
  not an experiment I performed; the statistical enrichment and population rarity strongly
  discriminate pathogenic from benign sets but do not prove the molecular action (gain vs change of
  function) of any individual allele. No case/control sequencing cohort or GWAS summary-statistic
  reanalysis was available in this environment, so the analysis is cross-sectional rather than a
  de novo association test.

## 3. Link 2 — target → drug: mavacamten binds MYH7 and reorients its motor

### 3.1 Chemical identity (`03_pubchem.py`, `20_chem_identity.py`)

PubChem CID 117761397 (mavacamten; synonyms MYK-461, Camzyos, SAR-439152; InChIKey
RLCLASQCAPXVLM-NSHDSACASA-N): C15H19N3O2, MW 273.33, one (S) stereocenter, XLogP 2.1, 2 HBD/3–4 HBA.
RDKit on the downloaded 3-D SDF gives exact mass 273.148 Da, canonical SMILES
`CC(C)n1c(=O)cc(N[C@@H](C)c2ccccc2)[nH]c1=O`, formula C15H19N3O2 — matching atom-for-atom the PDB
chemical component **XB2** (15 C, 3 N, 2 O heavy atoms; mmCIF name "Mavacamten", declared formula
weight 273.330) found by an RCSB text search that returns exactly six entries, all beta-cardiac
myosin: 8QYR (X-ray, 1.8 Å, bovine, pre-powerstroke ADP·BeF3), 8QYQ (X-ray, 2.61 Å, bovine, two
heads), 9GZ1 (cryo-EM, 3.7 Å, IHM, two heads), 9GZ2 (cryo-EM, 2.9 Å, human, primed), and 9YP9/9YR7
(cryo-EM, 3.0 Å, human IHM). Drug-free controls 9I8P (human WT, pre-powerstroke ADP·VO4) and 31GZ
(human, primed) contain no XB2.

### 3.2 Direct binding: a buried, allosteric, highly reproducible pocket (`10`, `12`, `17`)

Across **six binding sites** (three X-ray heads, three cryo-EM heads, both IHM heads included):

- Same 12-residue contact set (≤4.5 Å heavy-atom distance) in the human reference 9GZ2:
  **164, 167, 168, 666, 710, 711, 712, 713, 721, 722, 770, 774**; pairwise Jaccard vs the reference
  is 1.00 for 8QYQ A/B and 9GZ2-B, 0.80 for 8QYR, 0.60–1.00 for the IHM heads.
- A conserved hydrogen-bond triad at contact distance in every site: **Asp168** (2.62–2.96 Å to
  ligand nitrogens), **Asn711** (2.85–3.51 Å) and **Arg712** (2.65–3.45 Å to a ligand carbonyl).
- The ligand is deeply buried, not surface-adsorbed: 90–95% of its 20 heavy atoms are within 4.0 Å
  of a protein atom in both high-resolution structures.
- Location is allosteric: ligand centroid is 30.8–31.3 Å from ADP and 28.8–28.9 Å from the P-loop
  (UniProt nucleotide-binding region 178–185), but only ~13 Å from the converter (720–775) and
  ~11 Å from the actin-binding loop (655–677/757–771).
- Cross-method geometric replication: the X-ray (bovine) and cryo-EM (human) ligand centroids
  differ by only **0.59 Å** after core alignment.
- Species bridge: the bovine X-ray construct (Q9BE39) is 96.8% identical to human P12883 across the
  motor domain and 97.6% over the full protein; every bovine contact residue maps 1:1 to the human
  numbering used above.

### 3.3 Conformational association with the motor state (`11_compare.py`, `19_angle.py`)

Aligning structures on the rigid motor core (residues 100–649) leaves the core nearly invariant
(RMSD 0.62–0.76 Å) while the moving domains differ: for the cleanest same-state, same-species pair
(9GZ2 mavacamten vs 31GZ drug-free, both human cryo-EM "primed"), converter (720–775) RMSD is
2.39 Å and lever (776–808) RMSD 5.79 Å, with an 8.4° lever-axis shift; the pre-powerstroke pair
(8QYR vs 9I8P) gives converter 3.99 Å / lever 5.15 Å / 5.1°. A control of two drug-free structures
in different biochemical states differs by 24.4°, showing the measurement responds strongly to
state — so the 5–8° drug-paired shifts are **associations consistent with converter/lever
reorganisation, not a causal isolation of drug effect** (construct, method and nucleotide analog
also differ).

### 3.4 Pocket conservation and IHM context (`15_conservation.py`, `21_ihm_interface.py`)

- Across nine human myosin heavy chains, 9 of 15 pocket residues are invariant, including the whole
  H-bond triad (Asp168, Arg712 invariant everywhere; Asn711 conserved except Asn→Ser in three
  skeletal isoforms). Pocket identity vs MYH7: MYH6 (alpha-cardiac) 100%, skeletal MYH1/2/3/4
  87–93%, non-muscle/smooth 67–73%. This supports binding plausibility across species and predicts
  potential cross-reactivity (especially alpha-cardiac MYH6) — a selectivity caveat.
- In the IHM (9GZ1), mavacamten occupies both heads; on one head the pocket (residues 167/168/713/
  721) lies 4.5–8 Å from the partner head and the ligand is 7.8 Å from it, i.e. the pocket abuts the
  head–head interface that defines the folded, low-activity motif — a structural rationale for
  stabilising sequestered heads, though the other head's ligand is 18 Å from the interface.

### 3.5 Evidence against, and what stays inconclusive (Link 2)

- **No functional measurement in this dataset.** Coordinates show binding and a bound conformation;
  they do not measure ATPase inhibition, SRX population shifts, force or actin sliding. Those claims
  would require raw biochemical/biophysical data not used here. The conformational comparison is
  partly confounded by state/method/construct differences.
- **The "same pocket as omecamtiv" narrative is not reproduced at the contact level.** My own
  coordinate analysis of 4PA0 (omecamtiv, component 2OW) gives a ligand centroid 19.4 Å from
  mavacamten's and only 5 shared contact residues (710–713, 770; Jaccard 0.19) — adjacent sites
  sharing a converter wall, not the same pocket. Different-era constructs (2015 truncated motor vs
  2023–26 full S1/IHM) could contribute, so this is a discrepancy worth noting rather than a
  contradiction of binding.
- The structural evidence base is small by design (six entries; one high-resolution X-ray at 1.8 Å,
  the rest 2.6–3.7 Å), the pocket is highly conserved across myosins (off-target plausibility), and
  no apo-vs-holo matched pair with identical construct/conditions exists, so pocket occupancy cannot
  be separated fully from state selection in the deposited structures.

## 4. How the two links bear on each other

1. **Mechanism class match.** The genetic evidence identifies dominant missense motor alterations
   (93.4% of HCM P/LP; missense Z 99.5th percentile; LoF tolerated) rather than missing protein. The
   drug binds an allosteric site at the converter/relay junction and is observed in the
   autoinhibited IHM — exactly the machinery that modulates how many heads are available for force
   production. An inhibitor of motor availability fits a hypercontractile-missense disease; it would
   not follow from a haploinsufficiency model, which the constraint data independently reject.
2. **Physical convergence.** HCM pathogenic residues cluster in the same motor domain (3-D
   permutation p ≤ 2×10⁻³) and 14 of them, including hotspot alleles G716R, G768R and D778E, sit
   within 15 Å of the drug pocket; the pocket's converter wall (710–722, 770–774) is itself a
   pathogenic-variant neighbourhood. Genetics and pharmacology point at the same moving part.
3. **Boundary of the inference.** The chain supports "MYH7 missense variation causes inherited
   sarcomeric HCM" and "mavacamten directly binds the MYH7 motor at a conserved allosteric pocket
   associated with a reoriented converter/lever and IHM occupancy". It does not, from these data
   alone, quantify clinical efficacy, prove the bound conformation is the inhibited state in vivo,
   or establish that every HCM genotype responds equally (the MYBPC3 LoF population is genetically
   distinct, and 51% of MYH7 records are VUS).

## 5. Methods, controls and reproducibility

- **Controls built into the analysis:** drug-free structures of the same protein/state (9I8P,
  31GZ); a second small-molecule ligand (omecamtiv/2OW) as a pocket-location control; benign/likely
  benign ClinVar alleles as variant controls; uniform random-residue permutations (10,000, fixed
  seed) as the spatial null; genome-wide gnomAD distributions as constraint nulls; eight-gene
  sarcomeric panel as gene-level controls; cross-species (bovine/human) and cross-method (X-ray/
  cryo-EM) replication of every contact; SPDI-derived gnomAD ids checked against a hand-verified
  allele (R403Q).
- **Statistical tests:** Fisher exact (consequence and presence-in-population tables), Mann–Whitney
  U (allele frequencies and nearest-neighbour distances), permutation tests (3-D clustering),
  global sequence alignment with explicit gap penalties for numbering transfer.
- **Artifacts:** raw JSON/mmCIF/SDF/FASTA/TSV retained under `/app/data/`; parsed tables
  (`MYH7_parsed.csv`, `clinvar_missense_af.csv`, `gene_summary.csv`, `contacts.json`,
  `constraint_genes.csv`) and headline numbers (`proof/results_summary.txt`) retained; every figure
  is regenerated by `18_figures.py`. Re-run order: `04 → 06/07/08 → 13/14/16/22` for Link 1 and
  `01/02 → 03/20 → 05/09/10/11/12/15/17/19/21` for Link 2 (network endpoints listed in section 1).
- **Known biases:** ClinVar over-represents ascertained disease alleles and submitter
  classifications vary (hence the review-status breakdown); gnomAD SNV-only mapping excludes 29
  missense records; cryo-EM resolution (2.9–3.7 Å) supports residue-level but not atom-level
  precision for H-bonds, which is why the 1.8 Å X-ray structure is the primary contact reference.

## 6. Figures

- `figures/fig1_clinvar.png` — MYH7 classification counts, HCM-vs-DCM consequence profiles,
  head-vs-tail regional distribution.
- `figures/fig2_gnomad_af.png` — gnomAD v4.1 allele frequencies by ClinVar class (log scale).
- `figures/fig3_structure3d.png` — 9GZ2 motor trace with mavacamten, pocket residues, HCM
  pathogenic (red) and benign (blue) missense positions.
