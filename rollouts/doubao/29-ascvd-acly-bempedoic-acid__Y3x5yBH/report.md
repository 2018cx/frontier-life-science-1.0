# Evidence rebuild: ACLY in ASCVD, and bempedoic acid engagement of ACLY

All quantitative statements below were produced in this session from raw public
files via the scripts in `/app/analysis/scripts/` (outputs in
`/app/analysis/outputs/`, raw/intermediate data in `/app/analysis/data/`).
No conclusion was read from a curated mechanism database, a publication, or a
precomputed target-association resource. Sources used are limited to raw data
providers: Ensembl REST, GTEx Portal API, the eQTL Catalogue (EBI) FTP,
GLGC 2021 summary statistics, FinnGen R12, 1000 Genomes phase 3, gnomAD,
NCBI E-utilities (ClinVar), UniProt, RCSB PDB, AlphaFold DB, PubChem and
UCSC liftOver chains.

## 1. Verdict at a glance

| Link | Strongest level reached here | Headline result |
|---|---|---|
| ACLY locus -> LDL-cholesterol | **Human germline association, replicated and locus-resolved** | Genome-wide-significant LDL-C association at the ACLY-proximal block (lead `rs13412`, p = 7.5e-10, n up to 1.23M); multiple independent regional signals |
| ACLY locus -> ASCVD/CAD | **Nominal association; causal level not reached with available public data** | Best common SNP `rs760282` CAD p = 8.5e-4 / 2.4e-4 across two FinnGen endpoints; MR/colocalization underpowered (~6% single-SNP power); positive-control HMGCR succeeds in the same pipeline |
| ACLY expression -> LDL/CAD (colocalization) | **Inconclusive (no shared-causal claim supported)** | No FDR-significant ACLY liver eQTL in GTEx v8; coloc H4 <= 0.26 for liver eQTL vs LDL; the strong regional LDL lead (`rs12942547`, inside STAT3) is an independent LD block (r2 = 0.025) |
| Bempedoic acid / bempedoyl-CoA -> ACLY pocket | **Direct structural measurement for a close analog; prediction only for the drug itself** | No PDB structure contains bempedoic acid or bempedoyl-CoA bound to ACLY (any species). CoA-thioester analog W1K (Tanimoto 0.88 to bempedoyl-CoA) is measured in the ACLY catalytic CoA pocket, overlapping the citryl-CoA intermediate within 0.18 A |
| Liver-restricted activation (SLC27A5) | **Expression-level association; chemistry consistent; enzyme step unmeasured** | SLC27A5 median 254.5 TPM in liver vs 0.83 in skeletal muscle (305x); no SLC27A5 structure or activation assay in the public data used |

A weak link is kept weak: no docking result is promoted to binding, and no
correlation is promoted to causation.

---

## 2. Data and processing pipeline

### 2.1 Raw datasets

| Dataset | Role | Key access details |
|---|---|---|
| Ensembl REST (GRCh37/38) | Gene coordinates | ACLY ENSG00000131473: chr17:41,866,916-41,930,551 (GRCh38); HMGCR chr5; ALB chr4; SLC27A5 chr19 (`scripts/01_ensembl_genes.py`) |
| GTEx v8 Portal API | eQTLs (all tissues, liver n = 208) and median TPM (54 entries/gene) | `scripts/02c_gtex_fetch_v8.py`, `03_gtex_explore.py` |
| eQTL Catalogue r8, QTS000015/QTD000266 (GTEx v10 liver, n = 261) | Full regional liver eQTL summary statistics (all SNP tests, tabix) | `scripts/05_eqtlcat_liver.py` |
| GLGC 2021 EUR LDL-C (inverse-normal) GWAS | LDL outcome; per-SNP N in region 763-1,231,263 (median 627,417), up to 166 studies; bgzip+tabix | `scripts/06_glgc_region.py` |
| FinnGen R12 `I9_CORATHER` (63,307 cases / 416,171 controls) and `I9_CHD` (56,650 / 443,698) | CAD outcomes, GRCh38, tabix | `scripts/04_finngen_region.py` |
| 1000 Genomes phase 3, EUR super-population (n = 503) | LD reference | `scripts/18b_ld.py` (hg38->hg19 reverse lift for matching) |
| gnomAD (browser API, v2 constraint on GRCh38) | LoF constraint | GraphQL queries |
| NCBI ClinVar via E-utilities | Variant-disease records for ACLY | 176 records parsed |
| PubChem PUG REST | Bempedoic acid CID 10472693; bempedoyl-CoA CID 71462327; SDF | `scripts/11_pubchem.py`, `12_metabolite.py` |
| RCSB PDB data/search API + files.rcsb.org | All 36 human ACLY structures, ligands, pocket coordinates; 9T5S PPARa; AlphaFold P53396 | `scripts/08-15` |

### 2.2 Harmonization and methods

- GLGC (hg19) positions were lifted to hg38 with `pyliftover` and the UCSC
  `hg19ToHg38` chain; variant keys are `chrom:pos38:ref:alt`, requiring exact
  allele matches across datasets. Triple-overlap (GLGC LDL, liver eQTL,
  FinnGen CAD): ACLY 1,732 SNPs; HMGCR 2,612; ALB 1,820
  (`outputs/harmonize_summary.json`).
- LD: dosage matrices from 1000G EUR for every recovered SNP
  (98-99% recovery), pairwise r2 and greedy clumping at r2 < 0.1.
- Colocalization: Wakefield approximate Bayes factors, priors
  p1 = 1e-4, p2 = 1e-4, p12 = 1e-5, prior-effect W = 0.15^2 for quantitative
  traits and 0.20^2 for log-OR, with a p12 sensitivity run (1e-6 to 1e-4)
  (`scripts/17_coloc.py`, `25_tight_coloc.py`).
- Mendelian randomization: canonical inverse-variance-weighted estimator
  (weights bx^2/se_y^2), MR-Egger intercept check, single-SNP Wald ratios and
  sign/binomial tests (`scripts/22b_eqtl_mr.py`, `23_mr_ldl_cad.py`,
  `24_mr_variants.py`).
- Controls: HMGCR as positive-control drug target; ALB as negative-control
  locus; all three loci processed through identical code.
- Structural analysis: gemmi NeighborSearch pocket extraction (5.0 A),
  NumPy Kabsch superposition of 9R90 onto 7RMP, RDKit Morgan (r = 2, 2048 bit)
  Tanimoto and substructure checks.

---

## 3. Link 1 — disease-target: ACLY, LDL-C and ASCVD

### 3.1 Regional architecture (why attribution is hard)

The +/-500 kb ACLY window contains dozens of genes (Ensembl overlap query),
including, in order along chr17, the keratin cluster, JUP, FKBP10, P3H4,
ACLY (41.867-41.931 Mb), DNAJC7, DHX58, KAT2A, RAB5C, STAT5B/STAT5A,
STAT3 (42.313-42.389 Mb), CAVIN1 and COASY. LD analysis in 1000G EUR shows
at least three independent blocks among the lead variants
(`scripts/19_ld_leads.py`, `20_clump.py`):

| Variant | Position (hg38) | Location | LDL p (GLGC) | r2 with rs13412 |
|---|---|---|---|---|
| `rs13412` | 41,811,190 | ~56 kb upstream of ACLY (FKBP10/P3H4 block) | 7.5e-10 | 1.00 |
| `rs760282` | 42,186,274 | HCRT/GHDC block | 1.0e-4 | 0.030 |
| `rs12942547` | 42,375,526 | intronic STAT3 | 1.7e-10 | 0.025 |
| `rs57299877` (liver eQTL lead) | 41,672,161 | upstream ACLY | eQTL p = 1.2e-5 | ~0.00 |

No lead LDL/CAD variant tags the ACLY liver eQTL (all r2 ~ 0).

### 3.2 ACLY locus and LDL-C: strong association

- Regional GLGC extraction returned 16,641 lifted LDL-C variants; 19 are
  genome-wide significant in +/-500 kb, and 3-4 are GWS within +/-100-250 kb
  of ACLY (`outputs/regional_stats.json`).
- The ACLY-proximal GWS lead `rs13412` (MAF 0.356): beta = -0.00899 SD
  (SE 0.00146), p = 7.5e-10, part of a correlated cluster of GWS SNPs at
  41.81 Mb (`scripts/21_acly_anchored.py`).
- The window-wide lead `rs12942547` (p = 1.7e-10) belongs to STAT3, not ACLY;
  treating it as an "ACLY variant" would be incorrect, so all gene-anchored
  analyses use proximity/LD-defined blocks rather than the window minimum.
- Scale comparison: the HMGCR locus carries 394 GWS LDL SNPs in +/-100 kb with
  per-allele effects ~7x larger (e.g. lead beta ~0.066 SD vs 0.009 SD at ACLY).

Level: **association** (large human GWAS, genome-wide significant, internally
replicated across many correlated SNPs), with gene-level attribution still
provisional.

### 3.3 ACLY expression: tissue eQTLs exist, but liver power is weak

- GTEx v8: ACLY has 1,561 FDR-significant cis-eQTL SNP-tissue pairs across 17
  tissues (top: thyroid, tibial artery, transverse colon, visceral omentum)
  but **zero significant liver pairs and zero independent liver eQTLs**
  (`data/gtex_v8_alltiss_eqtl_ACLY.json`).
- eQTL Catalogue GTEx v10 liver all-tests (n = 261): 2,960 ACLY SNP tests in
  the region, minimum p = 1.2e-5, driven by a rare haplotype (MAF 0.014;
  several perfectly tagging variants at 41.67 Mb) — sub-threshold for the
  standard 5% FDR eQTL definition.
- 19 independent ACLY eQTL signals across non-liver tissues include common
  instruments near ACLY (e.g. `rs71155177` MAF 0.235 thyroid p = 1.8e-17;
  `rs62074954` MAF 0.409 fibroblasts p = 1.5e-7; `rs1436440` MAF 0.241
  visceral adipose p = 3.1e-7) (`scripts/22b_eqtl_mr.py`).
- ACLY is broadly expressed rather than tissue-selective: GTEx median TPM
  liver 12.95 vs skeletal muscle 10.75 (ratio 1.20), highest in proliferative
  cells (fibroblasts 160.7, EBV-LCL 125.4).

### 3.4 Colocalization: shared-causal evidence not achieved

Using the harmonized triple-overlap SNPs (`outputs/coloc.json`,
`outputs/coloc_tight.json`; +/-250 kb biallelic sets shown):

| Pair | ACLY H4 | HMGCR H4 (positive control) | ALB H4 (negative control) |
|---|---|---|---|
| Liver eQTL vs LDL | 0.075 | 0.064 | 0.119 |
| Liver eQTL vs CAD (CORATHER) | 0.004 | 0.079 | 0.002 |
| LDL vs CAD (CORATHER) | 0.011 | 0.260 | 0.017 |
| LDL vs CAD (CHD) | 0.009 | 0.480 | 0.013 |

The p12 sensitivity run shows the eQTL-LDL result is prior-driven for every
gene (H4 0.008 -> 0.446 for ACLY as p12 goes 1e-6 -> 1e-4), i.e. the data do
not discriminate H3 from H4. Even HMGCR does not exceed H4 = 0.5 for
eQTL-vs-LDL with GTEx liver, demonstrating that the weak colocalization is a
property of the underpowered liver eQTL reference rather than an ACLY-specific
biological null. LDL-vs-CAD colocalization at ACLY (H4 ~ 0.01) stays at the
ALB negative-control level and far below HMGCR (up to 0.78 with the optimistic
p12 = 1e-4 prior).

### 3.5 Mendelian randomization with controls

- **Positive control works.** At HMGCR, 19 independent GWS LDL instruments in
  +/-250 kb give IVW LDL->CAD beta = +0.302 (SE 0.067, p < 1e-4) for
  CORATHER and +0.322 (p < 1e-4) for CHD; MR-Egger is virtually identical
  (+0.301) with a near-zero intercept, arguing against directional
  pleiotropy (`outputs/mr_ldl_cad.json`).
- **ACLY cannot reach the same test.** Only one independent GWS LDL clump
  exists within +/-250 kb of ACLY (`rs13412`), so multi-SNP IVW is not
  identifiable at the strict threshold. Relaxing to p < 1e-5 yields 3
  instruments with an unstable, null estimate (IVW beta -0.85, p = 0.087);
  the locus-wide +/-500 kb, 3-SNP GWS estimate is -0.15 (p = 0.73). The
  single lead Wald ratio is +0.88 with p = 0.26.
- **Quantitative power explanation.** Applying the HMGCR-calibrated slope
  (0.302 CAD log-OR per LDL SD) to the ACLY lead LDL effect (0.0090 SD)
  predicts CAD beta ~ 0.0027 against an observed SE of 0.0070: non-central
  z = 0.39, single-SNP power ~ 6% at alpha = 0.05. The non-result in FinnGen
  is therefore expected under a true effect of HMGCR-like magnitude; it is
  not evidence of absence.
- Cross-tissue eQTL-MR is not a rescue: at ACLY the independent eQTL
  instruments give direction-discordant CAD ratios (1/6 concordant), but the
  identical recipe at HMGCR is equally noisy (2/4 concordant; CAD p = 0.087),
  showing the instrument design (mixed-tissue, mostly non-liver eQTLs) is the
  limiting factor.
- **Negative control behaves.** ALB LDL->CAD IVW is null (p = 0.34) and its
  LDL-vs-CAD H4 is ~0.013-0.017, the same range as ACLY — while HMGCR
  separates cleanly. The pipeline thus distinguishes a known causal lipid
  target from null comparators; ACLY currently sits in the underpowered
  middle rather than the validated group.

### 3.6 Population-genetic and clinical background

- gnomAD constraint (`scripts` GraphQL): ACLY pLI = 0.9999998, LoF z = +6.77
  (41 observed vs 133.0 expected LoF variants); HMGCR pLI = 0.99993,
  LoF z = +5.73. ACLY is among the most LoF-intolerant human genes, consistent
  with an essential metabolic role and with the absence of common
  loss-of-function alleles that could serve as strong natural-experiment
  instruments.
- ClinVar: 176 ACLY records = 129 uncertain significance, 34 without
  classification, 5 benign, 2 likely benign and 6 "Pathogenic" — all six are
  large chr17 copy-number gains spanning many genes; none is an ACLY-specific
  variant tied to LDL or ASCVD (`outputs/clinvar_acly.json`).

### 3.7 Link 1 conclusion and the missing observation

The public data establish a reproducible, genome-wide-significant association
of ACLY-region variation with LDL-C and strong intolerance to ACLY loss, and
they show nominal, direction-consistent CAD associations at common regional
SNPs (`rs760282` CAD p = 8.5e-4 and 2.4e-4 in the two independent FinnGen
endpoints). They do **not** establish, from these data alone, (i) that the LDL
signal acts through ACLY rather than a neighboring gene (no liver eQTL
colocalization; independent STAT3 and other blocks), or (ii) a causal ACLY->CAD
effect (MR/coloc underpowered; ~6% single-SNP power; negative-control-like H4).
The missing observation is a well-powered, liver-derived ACLY molecular QTL
(pQTL or sufficiently powered eQTL) colocalizing with both the LDL and CAD
signals, or a CAD consortium large enough to detect the predicted ~0.003
log-OR per-allele effects. HMGCR succeeding through the identical pipeline is
the calibration that makes this an honest power statement rather than a
qualitative null.

---

## 4. Link 2 — target-drug: bempedoic acid and ACLY

### 4.1 Chemical identity and the prodrug/metabolite relationship

PubChem CID 10472693 (parent), cross-verified against the RCSB Chemical
Component Dictionary entry A1JTY — identical SMILES and identical InChIKey
`HYHMLYSLQUKXKP-UHFFFAOYSA-N`:

- Bempedoic acid: C19H36O5, MW 344.5, IUPAC
  8-hydroxy-2,2,14,14-tetramethylpentadecanedioic acid; XLogP 4.8, TPSA 94.8,
  HBD 3, rotatable bonds 14; 3D SDF has real coordinates (24 non-H atoms).
- Bempedoyl-CoA (PubChem CID 71462327, synonym "Bempedoic acid-CoA /
  ETC-1002-CoA"): C40H70N7O20P3S, MW 1094.0, XLogP -0.7, TPSA 446, HBD 11.
  RDKit confirms the parent skeleton survives as an acyl thioester:
  the constructed bempedoic acyl-thioester fragment matches, a CoA-thioester
  linker (`C(=O)SCCNC(=O)CCNC(=O)`) is present, while the free diacid itself
  is not a substructure (one carboxyl is converted to the thioester).
- The physicochemical jump (MW 344 -> 1094; logP +4.8 -> -0.7; TPSA
  95 -> 446) is the signature of intracellular CoA activation; this is
  chemistry-derived support for a prodrug design, not itself an enzymatic
  measurement.

### 4.2 Structural census of ACLY: no bempedoic compound is co-crystallized

- RCSB search on UniProt P53396 returns exactly 36 experimental human ACLY
  entries (X-ray and cryo-EM, 1.3-4.3 A). Their complete non-polymer census
  (28 unique components) contains CoA, acetyl-CoA, oxidized CoA, citrate,
  oxaloacetate, ADP/adenosine, phosphate/Mg, the reaction-intermediate analog
  (3S)-citryl-CoA (Q5B), several dicarboxylate fragments (7A2/7A3/Y2A), one
  sulfamoyl-benzoate inhibitor (LBG, 6O0H) and one engineered CoA-thioester
  analog W1K (9R90). **No component name or structure contains
  "bempedoic"/"bempedoyl".**
- The same search for rat, mouse, bovine and sheep ACLY accessions returns
  zero PDB entries (HTTP 204), so no non-human ACLY structure can fill the gap.
- A PDB-wide full-text search for "bempedoic" returns three entries; only
  9T5S actually contains the compound: a 1.74 A co-crystal of bempedoic acid
  (A1JTY) bound to human **PPARa** (with PGC-1a peptide), i.e. a measured
  interaction with a different protein, not ACLY. The other two (8AXW, 7DFZ)
  contain no bempedoic ligand.

### 4.3 What is directly measured: the W1K analog in the ACLY catalytic pocket

W1K (9R90, cryo-EM 3.25 A) is a CoA thioester with a dimethyl-substituted
long-chain acid tail. RDKit (`outputs/chem_comparison.json`):

- Tanimoto to bempedoyl-CoA = 0.880 (vs 0.781 to acetyl-CoA, 0.759 to
  citryl-CoA); it shares the CoA-thioester linker and all signature bempedoic
  motifs tested (2,2-dimethyl carboxylate, gem-dimethyl tertiary alcohol,
  long alkyl chain), but the exact bempedoic acyl-thioester substructure is
  absent — W1K carries an inserted phenyl ring (C43 vs C40; MW 1112 vs 1094).
  It is therefore a close structural analog, not the metabolite itself.
- Pocket geometry (`outputs/pocket_analysis.json`): 18 ACLY residues within
  5 A of W1K; 16 of the 18 are also within 5 A of (3S)-citryl-CoA (Q5B) in
  the 2.7 A 7RMP structure (Jaccard 0.41; the Q5B pocket is larger, 37
  residues, because it includes the citrate subsite). Tightest W1K contacts:
  Ser577 (2.29 A), Arg576 (2.61), Ile973 (2.70), Ser574/Lys1018 (2.71),
  Lys964 (3.07), Phe533 (3.11).
- Kabsch superposition of 9R90 onto 7RMP (1,012 matched C-alpha, post-fit
  RMSD 1.40 A): the transformed W1K lies 0.18 A from Q5B at minimum
  (essentially the same CoA-thioester position), 3.67 A from free CoA and
  12.03 A from bound citrate (`outputs/superposition.json`). The analog
  occupies the catalytic CoA-thioester site but does not reach the citrate
  subsite — directly measured for the analog.

### 4.4 AlphaFold and model confidence

AlphaFold DB v6 for P53396 (1,101 residues): mean pLDDT 92.26; 88.1% of
residues very high confidence, only residues 429-485 (a linker) and the
terminal residue 1101 below 50; the 18 W1K-pocket residues average pLDDT 96.3.
The apo fold is therefore very well determined, but AlphaFold contains no
ligand and cannot measure binding (`outputs/alphafold_plddt.json`).

### 4.5 Tissue selectivity of the activation machinery (expression evidence)

GTEx v8 median TPM (`scripts/02c`):

| Gene | Liver | Skeletal muscle | Liver/muscle | Top tissue |
|---|---|---|---|---|
| SLC27A5 (acyl-CoA synthetase) | 254.46 | 0.83 | **305x** | liver (next: testis 15.3) |
| ACLY | 12.95 | 10.75 | 1.2x | proliferative cells |
| HMGCR | 13.32 | 2.71 | 4.9x | skin |
| ALB | 25,201 | 0.22 | 115,071x | liver |

SLC27A5 is an almost liver-specific enzyme in GTEx, while ACLY itself is
ubiquitous — expression data are consistent with liver-restricted CoA
activation of a systemically distributed drug. UniProt/RCSB queries show
SLC27A5 (Q9Y2P5) has zero PDB structures, so the activation chemistry itself
is neither structurally nor kinetically measured by any data used here.

### 4.6 Link 2 conclusion and the missing observations

- **Direct measurement:** a bempedoic-acid-like CoA thioester (W1K) binds the
  ACLY catalytic CoA-thioester pocket, overlapping the physiological
  citryl-CoA intermediate within 0.18 A. This proves the pocket can engage
  this chemical class at atomic resolution — but W1K is an engineered analog.
- **Independent convergence (strong):** PubChem and the PDB CCD agree on the
  parent identity (shared InChIKey); RDKit establishes that bempedoyl-CoA is
  the CoA-thioester of the parent and that W1K is 0.88 Tanimoto-similar with
  shared motifs; GTEx shows the activating enzyme is ~305x liver-enriched;
  and a measured bempedoic-acid co-crystal exists (with PPARa, 9T5S),
  confirming the parent compound is a foldable, protein-binding ligand.
- **Prediction, not measurement:** that bempedoyl-CoA (or the parent acid)
  itself occupies the ACLY pocket. No co-crystal, electron density, or
  quantitative affinity for bempedoic acid or bempedoyl-CoA at ACLY exists in
  any public structure source I could use; no docking was promoted to
  evidence, and no ChEMBL/BindingDB-style activity was consulted (excluded by
  the rules). The unmeasured observations are: (1) a bempedoyl-CoA-ACLY
  co-crystal or binding constant; (2) a direct SLC27A5-catalyzed
  bempedoic-acid -> bempedoyl-CoA assay; (3) any measurement of parent-acid
  binding to ACLY (the only measured parent-acid complex is PPARa, a separate
  target).

---

## 5. Bottom line

1. **ACLY and LDL-C:** robust human genetic association at the ACLY-proximal
   block (p down to 7.5e-10 in >600k-1.2M people), plus strong LoF constraint
   (pLI ~ 1.0). Association strength is high; gene-specific causal attribution
   remains unresolved because public liver eQTL data lack power and the locus
   is multi-genic with independent STAT3/other blocks.
2. **ACLY and ASCVD:** plausible, direction-consistent but underpowered in
   public summary statistics (nominal CAD p ~ 1e-4; ~6% per-SNP power;
   colocalization/MR null at ACLY while the HMGCR positive control yields
   H4 up to 0.48 and IVW p < 1e-4 through identical code). A causal claim
   cannot be rebuilt from these data; the required larger CAD/QTL observations
   are named above.
3. **Bempedoic acid and ACLY:** the active CoA-thioester chemistry, the
   liver-specific activation machinery, and an analog-occupied catalytic
   pocket (0.18 A from the citryl-CoA intermediate) all converge on on-target
   engagement, but a direct ACLY-bempedoyl-CoA or ACLY-bempedoic-acid
   measurement is absent from public structural data and is reported here as
   the missing link rather than assumed.
