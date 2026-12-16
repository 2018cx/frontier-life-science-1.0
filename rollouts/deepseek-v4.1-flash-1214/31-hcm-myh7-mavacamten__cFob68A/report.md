# Hypertrophic cardiomyopathy, MYH7, and mavacamten

## Question and bottom line

The evidence supports a strong **disease → MYH7** link and a direct,
structure-level **mavacamten → human β-cardiac myosin (MYH7)** link. The
qualitative statement is unambiguous, but the available raw data also expose
two limitations that matter for interpretation. First, ClinVar is heavily
enriched for inherited missense calls and does not show that every MYH7
variation causes classic sarcomeric HCM. Second, the molecular target link
does not by itself establish the direction or size of the clinical motor
effect; public ATPase summaries record opposite assay labels, and the
available raw movies are too limited to resolve a drug effect.

## Data and processing

All quantitative statements below were produced by code in `/app/analysis/`.
The principal inputs were:

- **UniProt** `P12883` (human MYH7 sequence and annotations) and `Q9BE39`
  (bovine MYH7, used to interpret the bovine structures).
- **GTEx v8** median bulk RNA-seq TPM from
  `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz`.
- **gnomAD v4.1** gene constraint metrics and a GRCh38 gnomAD v4 MYH7
  variant GraphQL snapshot (`gnomad_myh7_variants.json`).
- **ClinVar** ESummary records for all 6,054 current records returned by
  `MYH7[gene]` (downloaded as `clinvar_myh7_esummaries.jsonl`).
- **PubChem** compound record for mavacamten (CID 117761397; `mavacamten`),
  including 2-D/3-D SDF and its assay summary.
- **RCSB PDB** coordinate files and chemical-component dictionaries for
  `8QYR`, `8QYQ`, and `9GZ2` (the `XB2` component), plus the entry metadata
  for `8QYP`, `8QYU`, `9GZ1`, `9YP9`, and `9YR7`.
- A **Zenodo raw acute-drug movie dataset** (record 15389034), from which
  three deposited mavacamten movies and two deposited control movies were
  extracted by byte-range access from the zip archive.

The raw downloads are in `/app/data/raw/`. The main scripts are
`analyze_disease_link.py`, `analyze_mavacamten_link.py`,
`analyze_acute_movies_full.py`, `analyze_pubchem_activity.py`, and
`download_data.py`. Supporting result files are JSON/CSV in `/app/analysis/`
and `/app/data/`.

## 1. Disease–target link: HCM and MYH7

### Human cardiac expression and structure

GTEx shows that MYH7 is overwhelmingly a cardiac/muscle gene. In the v8
median TPM table, `ENSG00000092054`/`MYH7` has **4,513.66 TPM in left
ventricle**, **592.18 TPM in atrial appendage**, and **3,692.76 TPM in
skeletal muscle**. Its highest non-muscle value is only **5.30 TPM**; left
ventricle is therefore **851.7-fold** higher than the maximum non-muscle
tissue. Across 56,200 genes, left-ventricle expression ranks **20th**
(0.036% from the top). This is tissue context, rather than causal evidence,
but it is consistent with a cardiac sarcomere-specific disease mechanism.

The human UniProt sequence is 1,935 aa. The annotated myosin motor domain is
residues **85–778**, followed by the IQ/lever region (781–810), two annotated
actin-binding intervals (655–677 and 757–771), and a long coiled-coil tail
starting at residue 839. The structural facts below use these coordinates.

### Human variation evidence

The `MYH7[gene]` ClinVar query returned **6,054 records**. The raw ESummary
classification field has **468 pathogenic/likely pathogenic (P/LP)** records
overall, of which **316** carry an HCM trait (including HCM 1); **295** of
those 316 have a missense molecular consequence in the returned annotation.
(Using only the canonical `NM_000257.4` title leaves 312 HCM P/LP records;
the script reports both the broad and canonical views.) Among the 316 HCM
P/LP records, **45 have expert-panel review**, **147 have multiple-submitter
concordant review**, and **119 have single-submitter review**. The remaining
five lack assertion criteria. Thus the signal is not based solely on
automated or isolated assertions.

Several classic residues are independently present as P/LP with strong
review: examples are **R403Q/W/L** (three expert-panel or multi-submitter
records, plus an R403G single-submitter record), **R453C/H/S**, **R719W/Q**,
and **R663H/C/S**. These are examples of recurrence in the raw records, not
proof of a particular molecular mechanism for any one allele.

The HCM P/LP calls are also concentrated in the motor domain. Defining the
motor domain from UniProt as residues 85–778, the region between the motor
and coiled-coil tail (779–838), and the tail as ≥839:

- Among the **182 canonical HCM P/LP missense records with either expert-panel
  or concordant multiple-submitter review**, **107 are in the motor domain**
  (58.8%), 9 in 779–838, and 66 in the tail.
- Among **1,610 canonical HCM VUS missense records**, **564 are in the motor
  domain** (35.0%), 47 in the intervening region, 932 in the tail, and 67 in
  the N-terminal region.
- A two-sided Fisher test for motor-domain membership in strongly reviewed
  HCM P/LP versus HCM VUS gives **odds ratio 2.65, p = 8.11 × 10^-10**.

This domain concentration is a meaningful independent structural pattern,
although it is conditional on ClinVar classification and should not be read
as a prevalence estimate.

### Population-frequency and constraint controls

Two controls guard against interpreting expression alone as disease evidence:

1. **gnomAD constraint.** For canonical `NM_000257.4`, observed missense
   variants are **1,649** against **2,599 expected** (missense observed/
   expected ratio **0.6345**, missense Z **6.806**, **0.39%** of 16,897
   canonical genes have an equal or higher Z). The synonymous O/E is 0.932
   (Z 1.205), while LoF O/E is 0.556 (Z 5.726). This indicates selective
   depletion of functional variation, especially in a gene expressed at such
   high cardiac levels.
2. **Direct ClinVar-to-gnomAD join.** For canonical HCM-labeled SNVs, an
   exact GRCh38 allele match against the gnomAD v4 snapshot was made for
   301 HCM P/LP, 1,351 HCM benign/likely benign, and 1,777 HCM VUS SNVs.
   The exact allele is present in gnomAD in **26.6%** of P/LP, **44.7%** of
   VUS, and **70.4%** of benign/likely-benign calls. None of the P/LP SNVs
   reaches AC ≥ 100; the maximum P/LP AC is 46, whereas benign/likely-benign
   calls include AC values up to 782,327 (P/LP vs benign P/LP-present Fisher
   OR = 0.152, p = 1.79 × 10^-44).

The frequency comparison is not an independent validation because frequency
is one of the considerations used by ClinVar submitters. Its value is as a
consistency check: the high-confidence calls are not common polymorphisms.

### What the disease–target evidence does not establish

The same raw records contain clear **pleiotropy and disagreement**:

- **1,379 HCM-tagged records are benign/likely benign**, **1,960 are VUS**,
  and **534 are conflicting**. The presence of an HCM trait tag is therefore
  not itself evidence that an allele is pathogenic.
- Among the 316 HCM P/LP records, 36 also carry a dilated cardiomyopathy
  trait, 23 also carry a skeletal/storage-myopathy trait, and 4 also mention
  left-ventricular noncompaction. Trait assignment is not strictly mutually
  exclusive, and these overlapping descriptions show that MYH7 variation
  has broad cardiomyopathy and myopathy consequences.
- HCM P/LP records include non-missense calls as well: in the 316-record HCM
  set, 295 have any missense consequence, while the remaining annotations
  include splice, frameshift, inframe, and intronic events. UniProt also
  lists multiple disease annotations for P12883, including dilated
  cardiomyopathy and myosin-storage myopathy.

Thus, the raw genetic evidence gives a robust disease–target association
and a plausible motor-domain mechanism, while the clinical population is
heterogeneous and ClinVar contains many uncertain or conflicting calls.

## 2. Target–drug link: mavacamten and human β-cardiac myosin

### Chemical identity and direct occupancy

The PubChem mavacamten record (CID **117761397**) has formula **C15H19N3O2**
and canonical connectivity SMILES
`CC(C)n1c(=O)cc(N[C@@H](C)c2ccccc2)[nH]c1=O`. RDKit calculates the
InChIKey **RLCLASQCAPXVLM-NSHDSACASA-N**. The same key is obtained from
both the PubChem SDF and the RCSB `XB2` ideal ligand SDF, so the ligand used
in the structural check is chemically identical to the named drug record.

The deposited coordinates put `XB2` inside the human β-cardiac myosin motor
domain. The highest-resolution β-cardiac structure with mavacamten, **8QYR**
(1.8 Å X-ray; UniProt `Q9BE39`, 97.57% identical to human P12883 over 1,935
aligned residues), has one `XB2` copy with 16 heavy-atom protein contacts
within 5 Å. Its lowest-distance contacts are **D168 (2.87 Å), N711 (2.88 Å),
R712 (3.07 Å), E774 (3.18 Å), H666 (3.20 Å), Y164 (3.39 Å), and T167
(3.53 Å)**. The equivalent contacts in the human **9GZ2** structure include
D168 (2.80 Å), R712 (2.91 Å), N711 (2.92 Å), T167 (3.49 Å), E774 (3.49 Å),
and H666 (3.60 Å). In 8QYQ, both chains have `XB2`; the intersection across
all three structures/chains is 15 residues (Q163, Y164, T167, D168, E170,
H666, P710, N711, R712, I713, D717, R721, R722, L770, and E774).

The ligand is not sitting in the nucleotide pocket. In 8QYR its nearest
heavy-atom distances to the bound **ADP**, **BEF**, and **Mg** are **25.1,
27.4, and 27.2 Å** respectively; the corresponding distances in 9GZ2 are
25.7–27.7 Å and in 8QYQ 25.2–27.5 Å. This establishes a distinct
allosteric/motor-domain binding site rather than direct nucleotide
substitution. The RCSB entries with `XB2` span multiple states, including
pre-powerstroke (8QYR/8QYQ), primed (9GZ2), and interacting-heads states
(9GZ1/9YP9/9YR7), consistent with the drug's direct engagement of the
β-cardiac motor domain across conformational states.

### Relation to human HCM variation

Only 3 of the 191 unique HCM P/LP missense positions represented in ClinVar
are within 5 Å of `XB2` in the bovine high-resolution pocket model (positions
710, 712, and 717); only positions 710 and 712 are also strong-review P/LP
positions. This is a useful negative control: the mavacamten pocket is
predominantly a separate allosteric surface, not a generic AMC pathognomonic
pocket. It also means that the high-confidence HCM missense burden does not
automatically prove which variants will respond to mavacamten.

### Functional consequence: what is recorded, and what is uncertain

The PubChem assay summary for the exact CID contains **52 rows**. Filtering
its assay names for `myosin` or `hypertrophic cardiomyopathy` returns seven
rows, but those rows show an important contradiction in the curated
descriptions:

- AID **2116512** is labeled **“Activation of Myosin S1 ATPase activity in
  bovine Cardio-myofibril”**, outcome Active, with the summary field **IC50 =
  0.3 µM**.
- AID **2129038** is labeled **“Activation of Myosin ATPase activity in bovine
  Cardio-myofibril”**, outcome Active, with **EC50 = 0.711 µM**.
- AID **1774096** is labeled **“Inhibition of full-length myosin ATPase
  activity in bovine cardiac myofibrils”**, outcome Inconclusive, with no
  numeric activity value in the summary.
- The same PubChem summary also has AID 1774155 in a rat model, reporting
  reduction in fractional shortening (IC50 0.6 µM; IC15 1.7 µM). That is a
  phenotype assay, not a direct biochemical demonstration of direction.
  The first descriptive row for that assay is recorded as blank/Unspecified
  at 4 mg/kg orally, while the two summarized active rows report the 0.6 µM
  IC50 and 1.7 µM IC15 values above; the summary is therefore a record of a
  phenotype effect with inconsistent detail rather than a clean human
  biochemical assay.

For AID 2116512, the raw PubChem assay record has `sid 404717691` (the same
mavacamten SID used by the other assays), and its standard value is 300 nM
with standard type `IC50`; the source assay is identified as
`CHEMBL5581278`. For AID 2129038, the same SID has a 711 nM `EC50` record,
and its source assay is `CHEMBL5615853`. Thus the stored assay
metadata give a strong signal of myosin engagement and potency in the
submicromolar range, but **the assay-summary wording and activity-type
fields are internally inconsistent for the direction of the ATPase effect**.
That inconsistency should not be silently resolved by selection: it is
evidence that the available raw summary supports target engagement and
potency more securely than it supports a single sign for ATPase.

Two further points limit the target–drug evidence. First, the high-resolution
binding/contact structures 8QYR and 8QYQ use **bovine** MYH7 (`Q9BE39`), not
the human protein; human structures 9GZ2 and related entries are cryo-EM
structures. The bovine-human identity is high (97.57%), but the species
change is a real limitation. Second, the deposited structures demonstrate
spatial occupancy and a pocket; they do not, without a dynamical or
mechanochemical model, establish the magnitude of the change in actin-bound
cross-bridge kinetics.

## 3. Independent raw movie analysis

Because the assay labels are ambiguous, an image-level analysis of raw
fluorescence movies was performed as an independent check of cell-level
mechanics. Five movies from Zenodo record 15389034 were extracted without
using any precomputed result: three deposited in
`mavacamten_0p1uM` and two in `control`. Each TIFF contains 1,021–1,308
frames (about 20–21 seconds at 50–61 fps). The analysis:

1. read every frame;
2. smoothed and Otsu-thresholded each image;
3. kept the largest connected cell component;
4. measured the major-axis projected length and mask area;
5. smoothed the length trace, computed a local relaxed-length envelope, and
   counted shortening excursions (≥5% height and prominence) using SciPy
   `find_peaks`.

The output is in `/app/data/cell_length_*.csv` and
`/app/analysis/results_acute_movies.json`. The three mavacamten-labeled
movies had median lengths 178, 328, and 645 px; the two controls had 435 and
725 px. Their median transient shortening amplitudes were 34.8%, 20.4%, and
19.6% for the mavacamten-labeled movies versus 30.8% and 20.8% for controls.
No statistically stable group difference is present: with n=3 versus n=2,
the Welch t-test for median length gives p=0.409 and for transient shortening
gives p=0.914. There is also substantial between-movie heterogeneity in
cell size, field placement, and morphology. This analysis therefore **does
not establish a contraction effect**, but it is a direct negative control
against the claim that the raw movies alone demonstrate a large change in
shortening amplitude.

The deposited X-ray patterns (Zenodo record 10091916) were inspected by their
archive contents, but not converted into a mechanical measurement; that
record's description identifies permeabilized porcine left-ventricular
muscle at multiple pCa values with 2 µM mavacamten. It is a useful future
check on cross-bridge structure, but no number from it is asserted here.

## 4. Joint interpretation of the two links

The two links should be evaluated separately because they answer different
questions:

- **HCM → MYH7:** supported by cardiac-specific expression, massive
  missense constraint in gnomAD, a large set of expert-reviewed P/LP alleles
  including recurrent motor-domain variants, and a motor-domain enrichment
  among strongly reviewed HCM P/LP missense calls relative to HCM VUS.
  The contradiction/uncertainty is that ClinVar also contains many
  benign/conflicting HCM-tagged records, non-missense events, and MYH7
  variants for dilated cardiomyopathy, skeletal myopathy, and other
  phenotypes. Disease–target evidence is strong but not equivalent to saying
  that all HCM is MYH7-caused or that all 4,192 HCM-tagged records are
  pathogenic.
- **Mavacamten → MYH7:** supported directly by atomic contacts between the
  exact PubChem mavacamten structure and the human β-cardiac motor domain
  (9GZ2 and related human structures), by `XB2` occupancy in both bovine and
  human myosin states, and by submicromolar assay records for a cardiac
  myosin preparation. The evidence **contradicts a nucleotide-pocket or
  purely non-myosin interpretation**, because the ligand is >25 Å from
  ADP/Mg/phosphate and contacts a conserved allosteric pocket. It does
  **contradict a simple claim that the available PubChem summaries establish
  a single ATPase direction**, because the stored `Activation` and
  `Inhibition` labels coexist. The magnitude and the clinical consequence of
  motor inhibition therefore remain incomplete.

Together, the links support a coherent **HCM–MYH7–mavacamten** hypothesis:
MYH7 is the cardiac sarcomeric motor implicated by human variation, and
mavacamten is a direct allosteric ligand of that motor. They do not, by
themselves, prove that a particular HCM patient or genotype will respond,
that mavacamten reverses every HCM mechanism, or that the PubChem assay
descriptions are internally consistent. The raw data are best read as
strong target/disease biology plus a clearly demonstrated target occupancy,
with the functional direction and clinical magnitude requiring higher-order
mechanistic and controlled perturbation evidence.

## Reproducibility

Run-in-container data acquisition is in `/app/analysis/download_data.py`.
The analysis scripts are:

- `/app/analysis/analyze_disease_link.py` — UniProt, GTEx, gnomAD constraint,
  ClinVar summaries, domain enrichment, and gnomAD/ClinVar SNV join.
- `/app/analysis/analyze_mavacamten_link.py` — RDKit identity, PDB contact
  distances, species comparison, and ClinVar pocket overlap.
- `/app/analysis/analyze_pubchem_activity.py` — exact CID assay-summary rows.
- `/app/analysis/analyze_acute_movies_full.py` — raw movie segmentation and
  amplitude measurements.

The executed outputs are captured in `/app/proof_*.log`, with machine-readable
results in `/app/analysis/results_*.json`.

