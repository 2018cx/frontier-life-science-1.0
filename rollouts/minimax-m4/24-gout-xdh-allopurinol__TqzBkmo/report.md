# Xanthine oxidoreductase (XDH) in gout, and allopurinol engagement

Rebuilt from primary data only. Every number below was produced by a command in this workspace; the
script and the log that produced it are named with each result. Raw downloads are in `/app/data/raw`,
scripts in `/app/analysis`, derived tables in `/app/analysis/tables`, logs in `/app/analysis/logs`.

---

## 0. Verdict

| Link | Claim under test | What my data show | Evidence class | Strength |
|---|---|---|---|---|
| 1a | Variants at the *XDH* locus change serum urate | Yes, replicated in two independent GWAS (lead p = 5.1e-13) | Association, replicated | **Strong** |
| 1b | That signal acts through XDH (gene assignment) | The lead variant is intronic in XDH and is annotated `nearest_genes = XDH`; **no eQTL support** (XDH is not an eGene in liver; lead variant is not a significant eQTL in any GTEx tissue) | Association by position only | **Weak / unresolved** |
| 1c | XDH is the enzyme that makes urate | Substrate (hypoxanthine) and product (urate) are both bound in the Mo active site in X-ray structures; urate O is 1.97 Å from Mo | Direct structural measurement | **Strong** |
| 1d | Serum urate causes gout | MR with 145 instruments: OR 3.41 per 1 mg/dL (95% CI 3.04–3.82); Egger intercept p = 0.96; weighted median 3.44; Steiger 145/145 | Causal (Mendelian randomization) | **Strong** |
| 1e | The *XDH* locus variant itself changes gout risk | Directionally concordant in two gout GWAS, but p = 0.28 (FinnGen) and p = 0.155 (Tin); power in FinnGen 8.4% | Association, underpowered | **Inconclusive** |
| 1f | Human XDH loss of function produces a urate phenotype | ClinVar: 81 pathogenic/likely-pathogenic XDH records, 80/103 of all records being loss-of-function type, recorded for hereditary xanthinuria type 1 / type II; gnomAD shows XDH is *not* LoF-constrained | Perturbation (natural experiment) | **Moderate** |
| 2a | Allopurinol is a purine (substrate) analogue | Allopurinol and hypoxanthine are isomers: both C5H4N4O, MW 136.11; oxipurinol and xanthine are isomers: both C5H4N4O2, MW 152.11 | Direct measurement (formula/MW) + prediction (similarity) | **Strong for identity, predictive for binding** |
| 2b | The metabolite oxipurinol binds XDH | Two X-ray structures with oxipurinol in the Mo active site; same 4 Å pocket as substrate/product; 2.28 Å from Mo in one structure; pocket conserved in human XDH | Direct structural measurement | **Strong** |
| 2c | Allopurinol is converted to oxipurinol in humans | After one 300 mg oral dose, oxipurinol AUC(0–24 h) = 95.9 µg·h/mL (SD 25.1, n = 9) and renal clearance 1.9 L/h | Direct measurement (human PK) | **Strong** |
| 2d | Allopurinol lowers serum urate | Randomised triple-blind placebo-controlled trial: sUA < 6 mg/dL at week 28 in 41% vs 1% (RD +40 pp, 95% CI 33–47); mean % change −34.4% vs −3.6% | Perturbation with controls (RCT) | **Strong** |
| 2e | Urate and flare outcomes move on different clocks | In the same RCT the flare difference over weeks 8–28 is −6 pp (95% CI −17 to +5), i.e. null, while urate has already separated by 30.8 pp; tophus size changes by −31.5% (median) at 28 weeks and −49.7% at 52 weeks | Direct measurement (RCT endpoints) | **Strong for the dissociation; mechanism inferred** |

Two links do not reach the level I would want: **1b (gene assignment of the urate signal to XDH)**
and **1e (the XDH locus and gout itself)**. Details and the exact missing observations are in §4.

---

## 1. Data and methods

### 1.1 Primary data used

| Data | Source / accession | Size / N | Used for |
|---|---|---|---|
| Serum urate GWAS, trans-ancestral meta-analysis | GWAS Catalog GCST008972 (`urate_chr1_22_LQ_IQ06_mac10_all_741_rsid.txt.gz`), GRCh37 | 884 MB, 40,534,359 variants, N ≈ 457,690 for common variants | Exposure, XDH-locus analysis |
| Serum urate GWAS, Pan-UKBB | `biomarkers-30880-both_sexes-irnt.tsv.bgz` (AWS S3), GRCh37, IRNT units | 2.0 GB, N = 420,090 (400,469 EUR) | Independent replication of the locus |
| Gout GWAS, trans-ancestral | GWAS Catalog GCST008970 (`gout_chr1_22_LQ_IQ06_mac10_all_201_rsid.txt.gz`), GRCh37 | 826 MB, 37,570,738 variants | Outcome (MR), locus analysis |
| Gout GWAS, FinnGen R9 | `finngen_R9_M13_GOUT.gz` (GCS), GRCh38 | 760 MB; 8,489 cases / 240,862 controls | Outcome (MR), locus analysis |
| eQTL, GTEx v8 | GTEx Portal API v2 (significant eQTLs + DAP-G fine-mapping) | 1,471 significant XDH eQTL associations, 12 tissues; 22 fine-mapped variants | Gene assignment test |
| eQTL, GTEx v10 liver | eQTL Catalogue QTD000266 credible sets | 67,571 credible-set rows, n = 261 liver samples | Gene assignment test |
| Protein structures | RCSB PDB 8J79, 3BDJ, 3NRZ, 3AMZ, 3EUB, 3B9J, 1N5X, 3ETR, 3UNC, 2E1Q + CCD ideal SDFs | 10 coordinate files | Ligand binding, conservation |
| Chemical structures | PDB Chemical Component Dictionary (A1BD4 allopurinol, 141 oxipurinol, HPA, XAN, URC, TEI) + PubChem CID 2094/135401907, 790, 1188, 1175 | — | Formula, MW, similarity |
| Clinical trial results | ClinicalTrials.gov API v2: NCT00174915, NCT00102440, NCT01451645, NCT02956278 | 1,072; 760; 82; 27 participants | Urate lowering, flares, tophi, human PK |
| Population genetics | gnomAD constraint API, GRCh38 (ENSG00000158125); ClinVar E-utilities | 103 XDH records | Human LoF evidence |

No curated target–drug or target–disease database was consulted. The GWAS Catalog was used only to
locate the two summary-statistics files (GCST008970/GCST008972) and to read their `readme.txt`;
no curated association record was used.

### 1.2 Infrastructure I had to build

The container's default DNS resolver returned SERVFAIL, so every script imports
`/app/analysis/net.py`, which resolves names through public resolvers and patches
`socket.getaddrinfo`. There is no htslib/tabix/pysam in the image, so
`/app/analysis/tabix_http.py` implements a BGZF + `.tbi` reader that issues HTTP range requests
(index parse → bin selection → linear-index filter → block inflate → line filter). Large files were
pulled with `/app/analysis/pget.py` (parallel range requests with per-chunk retry/resume).
All code is in `/app/analysis`; every derived table is in `/app/analysis/tables`.

### 1.3 Statistics

* Two-sample MR: IVW (fixed and random effects), MR-Egger, weighted median (2,000 bootstrap
  draws), Steiger directionality — `/app/analysis/09_mr_urate_gout.py`.
* Colocalisation: Wakefield approximate Bayes factors with the standard single-causal-variant
  priors (p1 = p2 = 1e-4, p12 = 1e-5, W = 0.15²) — `/app/analysis/10_xdh_locus.py`,
  `/app/analysis/11_bridge_coloc.py`.
* Trial effects: Wald risk differences and mean differences with 95% CIs —
  `/app/analysis/08_trial_stats.py`.
* Structures: Kabsch superposition on Cα atoms of matched residue numbers, then ligand RMSD over
  maximum-common-substructure atom maps — `/app/analysis/04_structure.py`,
  `/app/analysis/06_chem_pose.py`.

---

## 2. Link 1 — Disease–target: does XDH urate production determine serum urate and gout?

### 2.1 The XDH locus is associated with serum urate (association, replicated)

**Pan-UKBB urate (N = 420,090).** In the 1 Mb window around XDH (hg19 chr2:31.0–32.0 Mb) there are
10,281 variants, of which **150 reach p < 5e-8**; the lead is
**chr2:31,570,917 T>C (rs45461698), β(alt) = −0.0799 SD (SE 0.0111), p = 5.13e-13, AF = 0.0113**
(`logs/02_region_leads.log`, `/app/analysis/02_region_leads.py`).

XDH in GRCh37 is chr2:31,557,186–31,637,608 (UCSC refGene; verified by fetching the track). The lead
variant therefore lies **inside the XDH gene body**, and so do all four genome-wide-significant
variants in that gene body, all with the same sign:

| hg19 position | ref>alt | AF | β (SD) | p | inside XDH |
|---|---|---|---|---|---|
| 31,570,917 | T>C | 0.0113 | −0.0799 | 5.1e-13 | yes |
| 31,617,018 | T>G | 0.0113 | −0.0743 | 8.5e-12 | yes |
| 31,573,390 | G>T | 0.0123 | −0.0641 | 1.2e-09 | yes |
| 31,564,244 | A>G | 0.0042 | −0.1024 | 2.0e-09 | yes |

**Tin 2019 urate (N ≈ 457k; effect in mg/dL).** The same variant is present and directionally
concordant: coded allele T (freq 0.9857) **β = +0.0836 mg/dL (SE 0.0317), p = 0.0085, N = 149,747**
(`logs/10_xdh_locus.log`). The Tin meta-analysis had only ~150k informative samples at this variant,
which is why its p-value is far weaker than Pan-UKBB's.

**Independent annotation.** FinnGen R9 annotates the GRCh38 position of this variant
(chr2:31,348,051 T>C) with `nearest_genes = XDH` (`logs/10_xdh_locus.log`).

*Limit:* these are associations. A urate association at a locus is not by itself proof that the
effector gene is XDH.

### 2.2 Gene assignment: the weak link (association by position, no eQTL support)

I tested the obvious functional route — "the urate variant is an eQTL for XDH" — and it **fails**:

* GTEx v8 has **1,471 significant eQTL associations for XDH in 12 tissues** (Thyroid 655,
  Brain_Cerebellum 409, Esophagus_Mucosa 181, Prostate 94, …) but **none in liver**, the organ that
  produces most urate (`logs/03_eqtl_urate_join.log`, `tables/gtex_v8_XDH_significant_eqtl.tsv`).
* GTEx v8 DAP-G fine-mapping gives 22 credible-set variants for XDH (fibroblasts PIP 0.99 at
  chr2:31,452,426; Thyroid 12-variant set) — none of them is the urate lead variant.
* The urate lead variant (GRCh38 chr2:31,348,051 T>C) returns **zero** significant eQTLs for any gene
  in GTEx v8 (the same API call returns XDH p = 3.3e-10 for a control variant, chr2_31365798_C_T_b38).
* GTEx v10 liver (eQTL Catalogue QTD000266, n = 261) has **no fine-mapped eQTL for XDH** — 0 rows for
  ENSG00000158125 among 67,571 credible-set rows.

So the assignment of the urate signal to XDH rests on **position** (intronic variant, nearest gene =
XDH) plus the enzyme's known chemistry (§2.3), not on a demonstrated regulatory effect on XDH
expression. This is the single weakest link in the chain and I do not promote it.

### 2.3 XDH is the enzyme that makes urate (direct structural measurement)

Crystal structures of the same enzyme (bovine XOR, P80457) with substrate and product bound:

| PDB | Ligand | Resolution | Closest ligand atom to Mo | Distance | 4 Å pocket |
|---|---|---|---|---|---|
| 3NRZ | hypoxanthine (substrate) | 1.8 Å | C8 | 4.72 Å | GLU802 ARG880 PHE914 SER1008 PHE1009 THR1010 ALA1078 ALA1079 |
| 3AMZ | uric acid (product) | 2.1 Å | O24 | **1.97 Å** | same 8 + GLU1261 |
| 3EUB | xanthine (intermediate, *desulfo* enzyme) | 2.6 Å | C8 | 4.32 Å | 7 of the same 8 (ALA1078 absent) + LEU1014, GLU1261 |

The product's oxygen sits 1.97 Å from the molybdenum atom — a coordination distance, not a
non-bonded contact — while the substrate sits 4.7 Å away, i.e. the product is the species that is
directly bound to the metal centre (`logs/04_structure.log`). This is a direct structural
demonstration that the Mo site of XDH is where urate is produced and released.

### 2.4 Serum urate causes gout (causal, Mendelian randomization)

Instruments: Tin 2019 urate variants with p < 5e-8, MAF ≥ 1%, N ≥ 300,000, greedy 1 Mb distance
pruning → **151 instruments, median F = 43.7, min F = 29.2** (`tables/mr_instruments_urate.tsv`).
Alleles were harmonised to the outcome by rsID (`/app/analysis/09_mr_urate_gout.py`).

**Outcome: FinnGen R9 M13_GOUT (8,489 cases / 240,862 controls), 145 harmonised instruments**

| Method | Estimate | Interpretation |
|---|---|---|
| IVW (random effects) | β = +1.227 (SE 0.058) | **OR 3.41 per 1 mg/dL urate (95% CI 3.04–3.82)** |
| IVW (fixed) | β = +1.227 (SE 0.041) | Q = 288.4 on 144 df, p = 1.0e-11 (heterogeneity present) |
| MR-Egger | slope +1.227 (SE 0.041); **intercept −0.0001 (SE 0.0016, p = 0.96)** | no directional pleiotropy |
| Weighted median | β = +1.237 (SE 0.086) | OR 3.44 (95% CI 2.91–4.07) |
| Steiger | 145/145 instruments have r²(exposure) > r²(outcome) | direction urate → gout |

**Outcome: Tin 2019 gout (overlapping cohorts), 151 instruments** — IVW OR 5.47 per mg/dL
(95% CI 4.85–6.16), MR-Egger intercept −0.0041 (p = 0.001), weighted median OR 4.18. This estimate is
larger; the two GWASs share cohorts, and overlap in two-sample MR inflates the effect, so I treat the
FinnGen estimate as the primary one.

The implied trait SD of the urate GWAS, estimated from the instruments themselves as
σ ≈ SE·√(2·N·p·(1−p)), is **1.530 mg/dL (IQR 1.494–1.581)** — so 1 SD of urate ≈ 1.5 mg/dL and the
OR per SD is ≈ 3.41^1.53 ≈ 6.5.

### 2.5 The XDH locus and gout itself (association, underpowered)

The XDH lead variant's effect on gout is directionally consistent in both gout GWASs but not
significant:

| Dataset | Effect for the urate-**lowering** allele (C) | p |
|---|---|---|
| FinnGen R9 (8,489 cases) | β = −0.189 (SE 0.177), AF 0.0020 | 0.28 |
| Tin 2019 gout (N = 203,551 at this variant) | β = −0.217 (SE 0.153) | 0.155 |

Power: using the MR-implied effect (1.227 log-odds per mg/dL × 0.0836 mg/dL = 0.103 log-odds) and the
observed FinnGen SE of 0.177, the two-sided power at α = 0.05 is **8.4%**. The null result therefore
carries almost no information. (My first power estimate, 41–67%, used the Pan-UKBB allele frequency
of 1.1%; in Finns the allele is 5-fold rarer, AF 0.0020, which is what makes the test so weak.)

Region-wide: in the ~300 kb window I extracted around XDH (hg19 chr2:31.40–31.70 Mb) no variant
reaches genome-wide significance for gout in either dataset (Tin minimum p = 9.7e-7; FinnGen
minimum p = 2.4e-4 in a 1 Mb window). Colocalisation
(Pan-UKBB urate vs FinnGen gout, 1,137 common variants bridged by rsID) gives
**PP.H1 = 0.813, PP.H3 = 0.108, PP.H4 = 0.079** — i.e. the data prefer "urate signal only"; there is
not enough gout signal at this locus to support or refute a shared causal variant
(`logs/11_bridge_coloc.log`).

Regional effect concordance, which does not require a shared lead variant, is nevertheless
significant and positive in both pairings: Tin urate vs Tin gout r = +0.099 (p = 9.1e-7, n = 2,432),
Pan-UKBB urate vs FinnGen gout r = +0.170 (p = 8.4e-9, n = 1,137).

### 2.6 Human loss-of-function (perturbation, natural experiment)

* **ClinVar** (E-utilities, `tables/clinvar_XDH_pathogenic.tsv`): 103 XDH records matched by
  "pathogenic"; 81 are Pathogenic/Likely pathogenic (40 + 36 + 5). The recorded traits are
  "Hereditary xanthinuria type 1" (34 records), "Xanthinuria type II" (23), plus "See cases"/"not
  provided". By consequence class, **80/103 are loss-of-function type** (frameshift 20, splice 20,
  copy-number 19, nonsense 16, indel 5; the remaining 23 are missense/other). The phenotype label
  is ClinVar's curated submission, not my measurement; the mechanistic reading (no XDH → xanthine cannot be oxidised to urate → urate falls)
  follows from the chemistry in §2.3.
* **gnomAD constraint (GRCh38)**: XDH pLI = 3.1e-41, oe_lof = 0.884 (95% CI 0.770–1.018), 138 observed vs
  156.1 expected LoF variants, LOF Z = 1.23. XDH is **not** constrained against loss of function,
  consistent with a gene whose loss is tolerated in heterozygotes and causes a recessive metabolic
  disorder.

### 2.7 Crystal deposition

I have **no direct measurement of monosodium urate crystals** in any dataset I used (no DECT,
ultrasound or synovial-fluid data). What I do have is indirect and comes from the trials in §3.5:
the tophus (a macroscopic crystal deposit) shrinks slowly and incompletely over 28–52 weeks of
urate-lowering therapy, which is the behaviour expected of a solid phase that must dissolve before
the clinical endpoint can move. This is an inference, not a measurement, and I label it as such.

### 2.8 Link 1 conclusion

*XDH urate production determines serum urate*: supported — the XDH locus is a replicated urate locus
(association), and the enzyme is structurally demonstrated to bind and release urate at its Mo
centre (direct measurement). *Urate determines gout*: supported causally by MR (OR 3.41 per mg/dL,
no pleiotropy, direction confirmed). *XDH is the effector gene at the locus*: **not established** —
positional evidence only, with eQTL evidence absent. *XDH → gout*: directionally consistent but
statistically inconclusive (power 8.4%).

---

## 3. Link 2 — Target–drug: does allopurinol (or its metabolite) directly inhibit XDH?

### 3.1 Allopurinol is a purine isomer (direct measurement of composition; prediction of binding)

From the PDB Chemical Component Dictionary ideal SDFs (`logs/06_chem_pose.log`):

| Molecule | Formula | MW | Heavy atoms | SMILES |
|---|---|---|---|---|
| allopurinol (A1BD4) | C5H4N4O | 136.11 | 10 | `O=c1[nH]cnc2n[nH]cc12` |
| hypoxanthine (HPA) | C5H4N4O | 136.11 | 10 | `O=c1[nH]cnc2nc[nH]c12` |
| oxipurinol (141) | C5H4N4O2 | 152.11 | 11 | `O=c1nc2[nH][nH]cc-2c(=O)[nH]1` |
| xanthine (XAN) | C5H4N4O2 | 152.11 | 11 | `O=c1[nH]c(=O)c2nc[nH]c2[nH]1` |
| uric acid (URC) | C5H4N4O3 | 168.11 | 12 | `O=c1[nH]c(=O)c2[nH]c(=O)[nH]c2[nH]1` |

Allopurinol and hypoxanthine are **constitutional isomers** (identical formula and mass); oxipurinol
and xanthine likewise; uric acid is xanthine plus one oxygen. Similarity (Morgan r = 2, 2048 bits):
allopurinol–hypoxanthine Tanimoto 0.500; oxipurinol–xanthine 0.270; febuxostat against any of
the five purines 0.03–0.09.
Maximum common substructure: allopurinol vs hypoxanthine 7 of 10 atoms; oxipurinol vs xanthine 8 of
11 atoms. The series allopurinol → oxipurinol → (xanthine → uric acid) is a one-oxygen-at-a-time
oxidation ladder, exactly the ladder the enzyme performs on hypoxanthine.

This is a **prediction** that allopurinol/oxipurinol occupy the purine site. It is not binding
evidence, and I do not use it as such.

### 3.2 Oxipurinol is bound in the XDH active site (direct structural measurement)

Two X-ray structures contain oxipurinol (CCD ligand 141) in bovine XOR:

| PDB | Title | Resolution | Closest ligand atom to Mo | Distance | Polar contacts < 3.5 Å | 4 Å pocket |
|---|---|---|---|---|---|---|
| 8J79 | Bovine XOR crystallized with oxypurinol | 1.99 Å | O2 | 3.44 Å | 8 | GLU802 ARG880 ALA910 PHE914 SER1008 PHE1009 THR1010 LEU1014 ALA1078 ALA1079 |
| 3BDJ | Bovine milk XDH with a **covalently bound** oxypurinol inhibitor | 2.0 Å | N8 | **2.28 Å** | 10 | GLU802 ARG880 PHE914 SER1008 PHE1009 THR1010 ALA1078 ALA1079 GLU1261 |

Findings (`logs/04_structure.log`, `tables/structure_contacts.tsv`):

1. **Same pocket as substrate and product.** The 4 Å contact set of oxipurinol contains the same
   eight residues that contact hypoxanthine (3NRZ) and urate (3AMZ): GLU802, ARG880, PHE914,
   SER1008, PHE1009, THR1010, ALA1078, ALA1079.
2. **Same position in the protein frame.** After Kabsch superposition of the catalytic subunits
   (backbone RMSD 0.86–0.97 Å), the ligand centroids are: oxipurinol (8J79) 37.54/19.32/18.02,
   oxipurinol (3BDJ) 37.30/18.39/17.37, hypoxanthine 37.51/20.05/17.72, urate 37.18/18.42/17.65 —
   all within 1.7 Å of one another (largest pairwise centroid separation), whereas febuxostat (1N5X)
   sits 4.7 Å away at 39.87/22.18/21.23.
3. **Metal engagement.** In 3BDJ the ligand N8 is 2.28 Å from Mo — a coordination distance, in the
   same range as the product urate (1.97 Å) — while the substrate hypoxanthine is 4.72 Å away. The
   Mo centre in both oxipurinol structures retains its terminal sulfido and oxo ligands (by CCD atom
   naming: 8J79 Mo–S 2.25 Å, Mo–O 1.87/1.94 Å; 3BDJ Mo–S 2.39 Å, Mo–O 1.67 Å).
4. **Orientation differs between the two oxipurinol structures** (11-atom RMSD 3.51 Å in the protein
   frame), i.e. the two structures capture different states of the same site.
5. **The pocket is conserved in human XDH.** A global alignment of bovine 8J79 with human 2E1Q
   (88.8% identity over 1,307 columns) maps all eight pocket residues identically:
   GLU802→E803, ARG880→R881, PHE914→F915, SER1008→S1009, PHE1009→F1010, THR1010→T1011,
   ALA1078→A1079, ALA1079→A1080. (Human 2E1Q is the E803V mutant, so the wild-type human residue at
   that position is Glu, matching bovine GLU802.) `logs/12_pocket_conservation.log`.

**What is missing:** there is **no XDH–allopurinol co-crystal in the PDB**. A PDB-wide search for
entries containing the allopurinol ligand (CCD A1BD4) returns exactly one entry, 9E1F, which is
ryanodine receptor 1, not XDH. The direct structural evidence is therefore for the **metabolite**.

### 3.3 Allopurinol becomes oxipurinol in humans (direct measurement, human PK)

NCT02956278 (single 300 mg oral allopurinol dose, healthy volunteers, blood/urine collected to 72 h):

| Outcome | CC (n = 9) | CA (n = 7) | AA (n = 3) |
|---|---|---|---|
| Oxypurinol AUC(0–24 h), µg·h/mL | 95.9 (SD 25.1) | 99.1 (SD 30.1) | 108.5 (SD 36.1) |
| Oxypurinol renal clearance, L/h | 1.9 (SD 1.2) | 1.4 (SD 0.5) | 1.6 (SD 0.9) |
| Max % change in uric acid at 24 h (as recorded) | 26.8 (SD 5.9) | 23.8 (SD 7.0) | 21.4 (SD 2.5) |

The registry records the uric-acid change as a positive number without stating the sign convention;
I therefore do not use it as evidence of direction. The oxipurinol exposure is unambiguous: after a
single allopurinol dose, oxipurinol is the circulating species at ~100 µg·h/mL over 24 h, i.e. the
prodrug→metabolite conversion happens in humans.

### 3.4 Allopurinol lowers serum urate (perturbation with controls)

**NCT00174915** — randomised, triple-blind, placebo-controlled phase 3 (n = 1,072; arms febuxostat
80/120/240 mg, allopurinol, placebo). Allopurinol vs placebo (`logs/08_trial_stats.log`):

| Endpoint | Allopurinol | Placebo | Effect (95% CI) |
|---|---|---|---|
| sUA < 6.0 mg/dL at week 28 | 41% (n = 208) | 1% (n = 99) | **RD +40.0 pp (33.0 to 47.0)**, z = 11.3 |
| Last three sUA < 6.0 (primary) | 22% (n = 268) | 0% (n = 134) | RD +22.0 pp (17.0 to 27.0) |
| Mean % change in sUA at week 28 | −34.4% (SD 14.21) | −3.6% (SD 13.85) | **−30.8 pp (−34.1 to −27.5)**, z = −18.1 |
| % needing treatment for a gout flare, weeks 8–28 | 46% (n = 237) | 52% (n = 119) | **RD −6.0 pp (−17.0 to +5.0)**, z = −1.07 |
| Tophus size, median % change at week 28 | −31.5% (n = 46) | −52.0% (n = 21) | medians, IQRs overlap, small n |

**NCT00102440** (FACT, randomised triple-blind, allopurinol 300 mg vs febuxostat 80/120 mg, n = 760):
allopurinol mean % change in sUA −34.8% at week 28 and −34.8% at week 52; last-three sUA < 6.0 in 21%
(allopurinol) vs 53%/62% (febuxostat 80/120 mg); tophus median change −28.6% (week 28) and −49.7%
(week 52); flares weeks 8–52: 64% (allopurinol), 64% (febuxostat 80 mg), 70% (febuxostat 120 mg).

### 3.5 Why urate lowering and flare outcomes have different timescales

The same randomised trial separates the two outcomes:

* **Urate responds fast and completely.** A single 300 mg dose already produces a ~25% change in
  uric acid within 24 h (NCT02956278; magnitude as recorded, sign convention not stated); by week 28
  the allopurinol arm is 30.8 percentage points below placebo in % change and 40 percentage points
  above in reaching sUA < 6 mg/dL.
* **Flares do not follow on the same clock.** Over weeks 8–28 the flare rate is 46% on allopurinol vs
  52% on placebo — a difference of −6 pp whose confidence interval (−17 to +5) includes zero, even
  though the urate effect in the same patients is enormous. Over weeks 8–52 (FACT) the flare rate is
  64%, i.e. flares continue to accumulate long after urate is controlled.
* **Flares are front-loaded during initiation.** In NCT01451645 (colchicine vs placebo during
  allopurinol initiation, n = 82), patients on allopurinol + placebo had a mean of **1.1 flares
  (SD 1.90)** and **43.9% had ≥1 flare (95% CI 28.5–60.3)** in the first 16 weeks; the colchicine arm
  had 0.3 flares and 24.4% ≥1 flare (difference in mean flares +0.80, 95% CI +0.19 to +1.41).
* **The crystal endpoint moves slowest.** Tophus size changes by a median −31.5% at 28 weeks and
  −49.7% at 52 weeks on allopurinol — a slow, incomplete change while urate is already at target.

The empirical dissociation is a direct measurement from randomised trials. The explanation —
that serum urate is a fast-turnover pool, whereas flares depend on a slowly dissolving crystal
burden — is an **inference** consistent with the tophus data, not something I measured.

---

## 4. What the public data cannot reach, and what would be needed

1. **Gene assignment at the XDH urate locus (link 1b).** The lead variant is not a significant eQTL
   for XDH in any GTEx tissue, and XDH is not an eGene in liver. Needed: a liver (or hepatocyte)
   eQTL/pQTL dataset large enough to detect a small effect — or a functional assay (CRISPRi at the
   variant, reporter assay of the surrounding enhancer in hepatocytes) showing that the variant
   changes XDH expression or activity. Without this, the XDH-locus urate signal is *positionally*
   assigned, not *functionally* assigned.
2. **XDH → gout (link 1e).** Power in the largest available gout GWAS is 8.4% for the expected effect
   of the XDH lead variant, and the allele is 5-fold rarer in Finns (AF 0.0020 vs 0.0113). Needed: a
   gout GWAS roughly an order of magnitude larger, or a family-based/recall-by-genotype design.
3. **Allopurinol binding to XDH (link 2b).** There is no XDH–allopurinol co-crystal; the structural
   evidence is for oxipurinol. Needed: a co-crystal or a direct binding/kinetics measurement for
   allopurinol itself (e.g. isothermal titration calorimetry or a stopped-flow assay).
4. **MSU crystal deposition (link 1.7).** No imaging or crystal data were used. Needed: serial
   dual-energy CT or ultrasound measurements of crystal burden paired with serum urate in a
   randomised urate-lowering trial (NCT02393560 and NCT06669000 are registered but have no posted
   results).
5. **Direction of the 24-h urate change in NCT02956278.** The registry records a positive value
   without a sign convention; I did not use it as directional evidence.

Other caveats I want on the record: the two-sample MR used distance-based (1 Mb) pruning rather than
LD-based pruning because no LD reference was available in the container; the Tin urate and Tin gout
GWASs share cohorts, so only the FinnGen outcome is treated as primary; and the colocalisation
analysis assumes a single causal variant per trait and does not model LD, so its posterior
probabilities should be read as indicative only.

---

## 5. Reproducibility

| Step | Script | Output |
|---|---|---|
| Region extraction (tabix over HTTP) | `/app/analysis/01_fetch_regions.py` | `tables/region_*.tsv` |
| Locus leads | `/app/analysis/02_region_leads.py` | `logs/02_region_leads.log` |
| GTEx eQTL + fine-mapping | `/app/analysis/03_eqtl_urate_join.py` | `tables/gtex_v8_XDH_*.tsv` |
| Structures | `/app/analysis/04_structure.py`, `pdbtools.py` | `tables/structure_contacts.tsv`, `logs/04_structure.log` |
| Genome-wide extraction | `05_tin_urate_extract.sh`, `05b_tin_gout_extract.sh` | `tables/tin2019_*.tsv` |
| Chemistry + poses | `/app/analysis/06_chem_pose.py` | `logs/06_chem_pose.log` |
| Trials | `/app/analysis/07_ctgov_parse.py`, `08_trial_stats.py` | `tables/ctgov_*_outcomes.tsv`, `logs/08_trial_stats.log` |
| MR | `09a_build_instruments.py`, `09b_extract_outcomes.sh`, `09_mr_urate_gout.py` | `tables/mr_*.tsv`, `logs/09_mr.log` |
| Locus + colocalisation | `10_xdh_locus.py`, `11_bridge_coloc.py` | `logs/10_xdh_locus.log`, `logs/11_bridge_coloc.log` |
| Pocket conservation | `12_pocket_conservation.py` | `logs/12_pocket_conservation.log` |
| Infrastructure | `net.py`, `tabix_http.py`, `pget.py` | — |
