# ATP citrate lyase (ACLY) in ASCVD, and bempedoic acid engagement of ACLY

Rebuilt from primary public data. Every number below was produced by a command in this
workspace; scripts are in `/app/analysis/scripts/` and outputs in `/app/analysis/out/`.
No curated association, target, or mechanism resource (Open Targets, DrugBank, ChEMBL,
BindingDB, STRING, KEGG/Reactome, Wikipedia, PubMed abstracts) was used to obtain any
conclusion. The GWAS Catalog was used only to locate summary-statistics files and to read
file metadata.

---

## 0. Bottom line

| Link | Verdict | Strength reached |
|---|---|---|
| **LDL-C → ASCVD** | Supported | **Causal** (two-sample MR, 2 CAD outcomes, convergent) |
| **ACLY → LDL-C** | Partially supported, with a real gap | **Association + cis-eQTL-mediated prediction**; no liver eQTL support, no genome-wide-significant ACLY signal |
| **ACLY → ASCVD** | **Not supported by public data** | Null direct association; no colocalisation with CAD |
| **Bempedoic acid → ACLY (pocket engagement)** | **Not measured anywhere public** | Chemical identity + structural **analogy** only; no ACLY–bempedoic acid / bempedoyl-CoA structure exists |
| **Tissue selectivity of bempedoic acid activation** | Supported | **Expression** (GTEx per-sample TPM + plaque scRNA-seq), consistent with a liver/kidney-restricted activation model |
| **ACLY inhibition perturbs human cholesterol metabolism** | Supported, modest | **Perturbation with controls** (human HSC line, n=3/group) + convergent mouse genetic loss-of-function |

The chain "ACLY → LDL-C → ASCVD" is only as strong as its weakest link: the human genetic
evidence that ACLY itself (rather than a neighbour) drives LDL-C is suggestive, not
definitive, and there is no human genetic evidence that ACLY affects ASCVD risk.

---

## 1. Data used and how it was processed

**Genetics**

* GLGC 2021 European LDL-C summary statistics (inverse-normal transformed, build 37),
  both the full EUR file (N ≈ 1.2 M; 2.29 GB) and the file excluding UK Biobank
  (1.79 GB), downloaded from `csg.sph.umich.edu/willer/public/glgc-lipids2021`, filtered
  locally to (a) the ACLY window chr17:39.0–41.2 Mb (b37) and (b) all variants with
  p < 5×10⁻⁸. 47,006,483 rows scanned; 35,137 variants in the window; 103,170
  genome-wide significant variants (`out/filter_glgc.log`, `out/filter_glgc_noukb.log`).
* CAD outcomes (GWAS Catalog harmonised files, GRCh38): UK Biobank, Mbatchou 2021
  Firth-corrected CAD (GCST90013864, N = 352,063, 11.0 M variants) and Nelson 2017
  (GCST004787, N = 63,731, 9.0 M variants). UK Biobank LDL-C (GCST90013871, N ≈ 361 k)
  used as a replication set.
* GTEx v8 EUR cis-eQTL archive (2.14 GB tar): per-tissue `egenes` and
  `signif_pairs` files extracted for liver, artery (aorta, coronary), skeletal muscle,
  whole blood, adipose, kidney cortex.
* 1000 Genomes LD via the Ensembl GRCh37 LD endpoint.

**Expression**

* GTEx v8 per-sample TPM matrices (liver, artery aorta, artery coronary, skeletal muscle,
  kidney cortex, whole blood, subcutaneous adipose; 226/432/240/803/85/755/663 donors).
* GSE159677 human carotid plaque scRNA-seq (10x, 3 patients, calcified plaque core and
  patient-matched proximal adjacent artery): 33,538 genes × 51,981 barcodes;
  50,966 cells with ≥500 UMIs.

**Perturbation**

* GSE307420: human LX-2 hepatic stellate cells, 30 µM EVT0185 vs DMSO (24 h) on a
  TGF-β1 background, in vector-control (PRP-empty) and SLC27A2-overexpressing lines,
  n = 3 biological replicates per condition (18 samples; featureCounts matrix).
* GSE247358: mouse liver, hepatocyte-specific *Acly/Acss2* double knockout (DKO, n = 6)
  vs wild type (n = 6), normalised log2 CPM matrix.

**Chemistry / structure**

* PubChem: bempedoic acid (CID 10472693) and its CoA thioester "ETC-1002-CoA"
  (CID 71462327), 2D/3D SDF records; RDKit descriptors and 3D conformers computed here.
* RCSB PDB: all 36 experimental entries mapping to UniProt P53396 (human ACLY),
  downloaded as mmCIF and parsed; chemical-component definitions for COA, ACO (acetyl-CoA),
  W1K (EVT0185-CoA); the PDB chemical-component search for "bempedoic" and for the
  bempedoyl-CoA formula C40H70N7O20P3S.

---

## 2. Disease–target: ACLY, LDL-C and ASCVD

### 2.1 LDL-C causally raises ASCVD risk (this part is solid)

Instruments: GLGC EUR LDL-C **excluding UK Biobank**, p < 5×10⁻⁸, MAF ≥ 1 %, N ≥ 100 k,
greedy distance clumping at 1 Mb → **323 instruments** on 22 chromosomes
(`out/44_mr_instruments.txt`; mean F = 165, min F = 29.7). Distance clumping was used
because no individual-level reference panel was available; this can leave correlated
instruments in the set, which inflates precision but not the point estimate.

| Outcome | n SNPs | IVW β (log-OR per SD LDL-C) | 95 % CI | p | Weighted median | MR-Egger slope | Egger intercept p |
|---|---|---|---|---|---|---|---|
| CAD, UKB (N = 352,063) | 316 | **0.496** | OR 1.64 (1.48–1.82) | 8.4×10⁻²² | 0.538 (p = 0.0026) | 0.500 (p = 2.7×10⁻²²) | 0.040 |
| CAD, Nelson 2017 (N = 63,731) | 306 | **0.498** | OR 1.65 (1.51–1.80) | 4.8×10⁻²⁹ | 0.535 (p = 0.0035) | 0.500 (p = 1.2×10⁻²⁹) | 0.023 |

(`out/45_mr_results.txt`, `out/mr_ldl_to_cad.json`.) Random-effects IVW is reported
because heterogeneity is large (Q = 1,502 on 315 df and Q = 1,199 on 305 df). The two
CAD datasets (which may share some cohorts) give essentially identical effect sizes
(0.496 vs 0.498), and
the estimate survives weighted-median and MR-Egger. The Egger intercept is small
(0.0028 / 0.0026 log-OR) but nominally significant, so some directional pleiotropy
cannot be excluded. **Strength: causal, with convergent replication.**

### 2.2 The ACLY locus and LDL-C: the signal is nearby but not at ACLY

Window chr17:39.0–41.2 Mb (b37) around ACLY (40,023,161–40,086,795): 35,137 variants,
46 with p < 5×10⁻⁸.

* **The genome-wide-significant peak in this window is ~470 kb away from ACLY**, at
  rs2354155 (40,546,652 b37 / 42,394,634 b38): β = **+0.0102 SD** per G allele,
  SE 0.0015, **p = 6.6×10⁻¹²**, EAF 0.473. The genes at that position are *STAT5B*
  (40,351,186–40,428,725), *STAT5A* (40,439,565–40,463,961), *STAT3*
  (40,465,342–40,540,586) and *PTRF* (40,554,470–40,575,535) — **not ACLY**
  (`out/36_genes_and_egene.txt`).
* **Inside the ACLY gene body** (842 variants) the strongest association is
  rs12952040 (40,074,947): β = **−0.0110 SD**, SE 0.0021, **p = 2.0×10⁻⁷**, EAF 0.126.
  That is suggestive, not genome-wide significant.
* **Conditional analysis** (approximate, using 1000G CEU LD from Ensembl):
  r²(rs2354155, rs12952040) = 0.128, D′ = 0.875. Conditioning on the window lead leaves
  β_cond = −0.0085 (p = 1.5×10⁻⁵) if the correlation is negative, or β_cond = −0.0134
  (p = 1.0×10⁻¹¹) if positive (`out/49_conditional.txt`). Ensembl returns r² and D′ but
  not the sign of r, so the exact conditional p-value is ambiguous; **the robust
  conclusion is that the ACLY-region signal is not explained by the STAT3/PTRF lead.**
* **Consistency in a separate analysis of UK Biobank LDL-C** (GCST90013871; note that
  UK Biobank is part of the GLGC EUR sample, so this is not an independent cohort):
  rs12952040 β = −0.0085, p = 0.0070; rs35896706 β = −0.0082, p = 0.0037; window lead
  rs2354155 G allele β = +0.0079, p = 2.3×10⁻⁴ — same directions, smaller effects
  (`out/68_ukb_ldl_replication.txt`).

### 2.3 ACLY expression and LDL-C: a blood cis-eQTL, no liver eQTL

GTEx v8 (EUR) eGene status for ACLY (`out/36_genes_and_egene.txt`):

| Tissue | q-value | eGene? |
|---|---|---|
| Liver | 0.188 | **No** |
| Artery – aorta / coronary | 0.351 / 0.406 | No |
| Adipose – subcutaneous | 0.252 | No |
| Kidney – cortex | 0.248 | No |
| Skeletal muscle | 0.016 | Yes |
| Whole blood | 0.013 | Yes |

ACLY is **not** a liver eGene, which matters because the liver is where plasma LDL-C is
set. It is an eGene in blood and muscle.

cis-eQTL → LDL-C Mendelian randomisation (instruments = GTEx significant cis-eQTLs for
ACLY, mapped to GRCh37 through rsIDs taken from the harmonised CAD files, then looked up
in GLGC; `out/53_eqtl_ld_and_wald.txt`):

| Tissue | Instrument | eQTL β (per allele) | LDL-C β (SD) | Wald β (SD LDL per unit expression) | p |
|---|---|---|---|---|---|
| Whole blood | rs35896706 (40 significant pairs, 37 matched to GLGC) | −0.105 (SE 0.024) | −0.0096 (SE 0.0019, p = 5.3×10⁻⁷) | **+0.092 (SE 0.028)** | **0.0010** |
| Liver | rs4073011 | +0.848 (SE 0.221) | +0.0033 (SE 0.0054, p = 0.54) | +0.004 (SE 0.006) | 0.54 |
| Skeletal muscle | rs78071022 (23 pairs) | −0.284 (SE 0.066) | −0.0016 (SE 0.0038, p = 0.66) | +0.006 (SE 0.013) | 0.66 |

All 37 blood eQTL variants that carry a significant ACLY eQTL and could be matched
to the GLGC file show the **same sign** for LDL-C (37/37), and the blood eQTL lead is in strong LD with the LDL-C lead inside
ACLY: r² = 0.789, D′ = 1.0 (1000G CEU). So the LDL-C signal in the ACLY region and the
blood ACLY cis-eQTL are **the same LD block**, with the alleles that lower ACLY
expression also lowering LDL-C. **Strength: association plus a coherent cis-eQTL
mechanism in blood; prediction-level for causality, because the instruments are a
single LD block and the eQTL comes from blood, not liver.**

### 2.4 ACLY and ASCVD: no direct genetic signal

* ACLY-block variants in CAD: rs12952040 (aligned to the LDL-lowering allele)
  β = −0.0106 (SE 0.0135), p = 0.43 in UKB and β = +0.0096 (SE 0.0127), p = 0.45 in
  Nelson — null, and the two datasets do not even agree in sign
  (`out/54_locus_summary.txt`).
* Colocalisation (Wakefield ABF, priors p1 = p2 = 1×10⁻⁴, p12 = 1×10⁻⁵;
  `out/48_coloc.txt`):

| Comparison | Region | Shared variants | PP.H1 (LDL only) | PP.H3 (distinct) | PP.H4 (shared) |
|---|---|---|---|---|---|
| LDL-C vs CAD (UKB) | 2.2 Mb window | 7,921 | 0.71 | 0.27 | 0.021 |
| LDL-C vs CAD (Nelson) | 2.2 Mb window | 5,733 | 0.10 | 0.74 | 0.16 |
| LDL-C vs CAD (UKB) | ACLY ± 50 kb | 544 | 0.88 | 0.019 | **0.0039** |
| LDL-C vs CAD (Nelson) | ACLY ± 50 kb | 401 | 0.90 | 0.0047 | **0.0037** |

  There is no shared causal variant between LDL-C and CAD at ACLY in either dataset.
* For contrast, the window lead rs2354155 (STAT3/PTRF) does show a CAD effect in the
  expected direction in **both** datasets: β = +0.0211 (p = 0.022) in UKB and
  β = +0.0256 (p = 0.0038) in Nelson for the LDL-raising allele. So the locus
  contains a genuine LDL/CAD signal — it just does not sit in ACLY.

### 2.5 Tissue expression of ACLY

GTEx v8 per-sample TPM (`out/gtex_expression_summary.tsv`): ACLY is expressed everywhere —
median 12.9 TPM in liver, 53.2 in coronary artery, 58.5 in aorta, 61.3 in adipose,
24.4 in kidney cortex, 10.8 in skeletal muscle, 17.4 in whole blood; >93 % of donors
exceed 5 TPM in every tissue examined.

Human carotid plaque scRNA-seq (GSE159677, 50,966 cells; marker-based cell-type
assignment, `out/66_plaque_scrna.txt`): ACLY mRNA is detected in 10.7 % of macrophages,
11.6 % of endothelial cells, 10.8 % of fibroblasts and 5.8 % of smooth-muscle cells —
present but sparse, as expected for a metabolic enzyme in 3′ droplet data. LDLR is
detected in 13.6 % of endothelial cells and 6.8 % of macrophages.

### 2.6 Perturbation evidence for ACLY in cholesterol metabolism

* **Human cells (GSE307420, LX-2 hepatic stellate cells, 30 µM EVT0185 — an ACLY/ACSS2
  inhibitor according to the GEO series record — vs DMSO, 24 h, n = 3/group).**
  No individual gene reaches FDR < 0.05 in
  the drug contrast, but a 25-gene cholesterol-biosynthesis panel moves coherently
  **upwards**: mean log2FC = **+0.155** in vector cells (Mann-Whitney vs all expressed
  genes p = 1.5×10⁻⁹) and **+0.209** in SLC27A2-overexpressing cells (p = 1.4×10⁻⁹).
  Leading genes: HMGCS1 +0.27 (p = 7×10⁻⁵), INSIG1 +0.25, ACLY +0.14, LDLR +0.12,
  DHCR24 +0.14, FDPS +0.18, DHCR7 +0.23, PCSK9 +0.27, MVD +0.38, HMGCR +0.10
  (`out/64_geo_de.txt`). This is the classic SREBP2 feedback response to reduced
  cholesterol synthesis, i.e. **on-target pathway engagement**, and it is the direction
  expected for a drug that lowers cholesterol synthesis.
* **Mouse genetic loss of function (GSE247358, hepatocyte *Acly/Acss2* DKO vs WT,
  n = 6/group).** *Acly* −2.51 log2FC (p = 9.9×10⁻⁴) and *Acss2* −2.18 (p = 4.8×10⁻⁴)
  confirm the knockout; the cholesterol panel is again **up** (mean log2FC +0.40,
  Mann-Whitney p = 3.0×10⁻⁵) while the lipogenesis panel trends down (−0.45, p = 0.35)
  (`out/64_geo_de.txt`). **Convergent with the human perturbation data.**

### 2.7 Verdict on the disease–target link

* LDL-C → ASCVD: **causal**, replicated.
* ACLY → LDL-C: **association + prediction**. There is a consistent, directionally
  coherent LDL-C signal in the ACLY gene body (p ≈ 2×10⁻⁷ in 1.2 M individuals, p ≈ 0.007
  in UKB alone) that is in strong LD with a blood ACLY cis-eQTL and gives a nominally
  significant cis-eQTL MR (p = 0.001). **But** ACLY is not a liver eGene, the ACLY signal
  is not genome-wide significant, and the dominant LDL-C signal in the region belongs to
  STAT3/STAT5/PTRF.
* ACLY → ASCVD: **not supported** — no association and no colocalisation.

**Missing observations that would settle it:** a liver (hepatocyte) cis-eQTL or
hepatocyte-specific chromatin/perturbation dataset at the ACLY locus; exome-wide
rare-variant association results for ACLY coding variants with LDL-C and CAD (the public
UKB exome CAD file contains only 39 ACLY variants, all with AF < 0.002, none significant —
`out/42_exome_cad_acly.txt`); and a larger CAD meta-analysis with full summary statistics
in this region.

---

## 3. Target–drug: does bempedoic acid engage ACLY?

### 3.1 Chemical identity (measured record, my own descriptors)

| Compound | Source | Formula | MW | logP (RDKit) | TPSA (RDKit) | Rotatable bonds |
|---|---|---|---|---|---|---|
| Bempedoic acid | PubChem CID 10472693 | C19H36O5 | 344.49 | 4.47 | 94.8 | 14 |
| Bempedoyl-CoA ("ETC-1002-CoA") | PubChem CID 71462327 | C40H70N7O20P3S | 1094.02 | 3.06 | 421.2 | 33 |
| Acetyl-CoA | PubChem CID 444493 | C23H38N7O17P3S | 809.58 | −1.32 | 363.6 | 19 |
| Citric acid | PubChem CID 311 | C6H8O7 | 192.12 | −1.25 | 132.1 | 5 |

(`out/27_pubchem.txt`, `out/28_pubchem_metabolite.txt`, `out/52_chemistry.txt`.)
Bempedoic acid is 8-hydroxy-2,2,14,14-tetramethylpentadecanedioic acid: a C15 chain with
two carboxyls, a secondary alcohol and two gem-dimethyl groups. PubChem's record for
CID 71462327 shows the **thioester formed at one carboxyl with coenzyme A**, i.e. the
activated metabolite is a CoA thioester of the parent acid. This is a chemical record,
not a measurement of protein binding.

### 3.2 Pocket engagement: no public structure of ACLY with bempedoic acid or bempedoyl-CoA

**What exists in the PDB (searched exhaustively):**

* 36 experimental structures map to human ACLY (UniProt P53396). Their ligands are:
  citrate, tartrate, 4R/4S-hydroxycitrate, ADP/ATP, CoA, acetyl-CoA,
  (3S)-citryl-CoA, oxaloacetate, the inhibitor NDI-091143, and the CoA-thioester
  inhibitor EVT0185-CoA. **None contains bempedoic acid or bempedoyl-CoA**
  (`out/69_acly_all_ligands.txt`).
* The PDB chemical-component dictionary contains exactly one bempedoic-acid entry,
  **A1JTY**, and it is present in exactly one structure: **9T5S**, a 1.74 Å crystal
  structure of **human PPARα** with a PGC-1α peptide and bempedoic acid
  (`out/02b_rcsb_9T5S.txt`). Its contacts are the PPARα ligand-binding-pocket residues
  Cys276, Ile272, Gln277, Thr279, Tyr314, His440, Tyr464, Cys275, Ser280, Val332, Ile241,
  Phe273, Leu321, Met330 (`out/32_structure_ligands.txt`). **The only direct structural
  measurement of bempedoic acid bound to any protein is to PPARα, not ACLY.**
* A formula search for bempedoyl-CoA (C40H70N7O20P3S) in the PDB chemical-component
  dictionary returns nothing (`out/03_acly_entries.txt`).

**What the ACLY CoA site does look like (measured):**

* The CoA pocket is formed at a subunit interface. Residues within 4 Å of bound CoA in
  6HXH / 6QFB / 6POE and of acetyl-CoA in 6UI9: Arg576, Ser574, Ser577, Phe533, Phe572,
  Ile597, Glu599, Thr625, Gly261 (one subunit) plus Lys964, Leu969, Ile970, Ile973,
  Thr1014, Lys1017, Lys1018, Leu1021 from the partner subunit's C-terminal domain.
* **6Z2H (1.8 Å) contains (3S)-citryl-CoA (Q5B, 60 atoms, 32 contact residues,
  including His975, His900, Val904, Arg1085, Arg986, Arg1065, Asp1026).** This is a
  direct measurement that ACLY binds a **CoA thioester carrying a dicarboxylate acyl
  group** — the same chemical class as bempedoyl-CoA.
* **9R90 (3.25 Å cryo-EM) contains EVT0185-CoA (W1K, C43H68N7O19P3S, MW 1112).** Its 13
  contact residues are the canonical CoA-pocket residues above, but only 31 of its atoms
  are modelled — the bulky acyl group is not resolved. So this structure proves that a
  CoA-thioester inhibitor occupies the CoA site, but does not show how a large acyl
  group is accommodated.

**My own modelling attempt (negative result, reported as such):** I generated 3D
conformers of bempedoyl-CoA (RDKit ETKDGv3 + MMFF) and rigidly superposed the CoA core
onto the experimental CoA (6HXH, 6POE) and acetyl-CoA (6UI9) coordinates. The best
superpositions had RMSD 5.6–8.4 Å over the CoA core with 22–38 ligand atoms within 2 Å
of protein atoms (`out/59_pose_transfer.txt`) — i.e. a single generated conformer does
not reproduce the bound CoA pose, so **this analysis produced no validated
bempedoyl-CoA pose and is not evidence of binding**. A proper flexible docking or
co-crystallisation experiment would be required.

**Strength of the pocket-engagement claim: chemical identity + structural analogy
(citryl-CoA and EVT0185-CoA are CoA thioesters bound in the same pocket), not
measurement.** The size comparison is at least consistent: the bempedoic acyl fragment
(C19H35O4, ≈327 Da) is smaller than the EVT0185 acyl fragment (C22H33O3, ≈345 Da) and
larger than citryl (C6H5O6, ≈161 Da), both of which have been observed bound in ACLY
CoA-site structures.

### 3.3 Tissue selectivity: the activating enzyme is liver/kidney-restricted

GTEx v8 per-sample TPM for **SLC27A2 (ACSVL1/FATP2)**, the enzyme that converts
 bempedoic acid to its CoA thioester (`out/gtex_expression_summary.tsv`):

| Tissue | n donors | Median TPM | % donors > 1 TPM |
|---|---|---|---|
| Liver | 226 | **87.2** | 100 % |
| Kidney cortex | 85 | **18.4** | 100 % |
| Adipose – subcutaneous | 663 | 0.55 | 28 % |
| Whole blood | 755 | 0.51 | 33 % |
| Artery – aorta | 432 | 0.13 | 2 % |
| Artery – coronary | 240 | 0.12 | 0.4 % |
| Skeletal muscle | 803 | **0.015** | 0.1 % |

Liver-to-muscle median ratio: **5,851×**. By contrast the target itself (ACLY) is
ubiquitous (muscle 10.8 TPM, liver 12.9 TPM). The human plaque scRNA-seq data agree:
SLC27A2 is detected in **0.0–0.5 % of macrophages, smooth-muscle, endothelial,
fibroblast and B cells** (1.2–1.3 % of T/NK cells, 6.7 % of mast cells)
(`out/66_plaque_scrna.txt`), while ACLY is detected in ~10 % of plaque
macrophages. In the human LX-2 stellate-cell line, baseline SLC27A2 is low
(log2CPM 1.1) and rises to 8.7 with overexpression (`out/65_interaction.txt`).

**Interpretation:** the data support a model in which bempedoic acid is converted to an
active CoA thioester essentially only in liver and kidney, so ACLY would be inhibited
in those tissues even though ACLY is expressed everywhere. **Strength: expression-level
support for selectivity; the actual prodrug→drug conversion in human tissue is not
measured in any public dataset I could access.**

### 3.4 Perturbation with controls

* **Human (GSE307420):** EVT0185 (an ACLY/ACSS2 inhibitor, chemically a CoA thioester)
  produces a coordinated cholesterol-biosynthesis response in human hepatic stellate
  cells. Overexpressing **SLC27A2** increases that response: drug effect on the
  25-gene cholesterol panel +0.155 (vector) vs +0.209 (SLC27A2), interaction
  +0.054 log2FC (Mann-Whitney vs all genes p = 0.013). This is consistent with
  SLC27A2-dependent activation, **but SLC27A2 overexpression alone also perturbs
  cholesterol genes** (1,584 genes at FDR < 0.05; HMGCR +0.38, LDLR +0.25, PCSK9 +0.36),
  so the interaction is confounded and only suggestive. Caveats: n = 3 per group, no
  single gene passes FDR < 0.05 in the drug contrasts.
* **Mouse (GSE247358):** hepatic *Acly/Acss2* double knockout reproduces the same
  cholesterol-pathway up-regulation seen with the inhibitor in human cells
  (panel mean +0.40 log2FC, p = 3.0×10⁻⁵). **This dataset's RNA-seq arm contains no
  bempedoic-acid-treated samples** (12 samples, WT vs DKO only), so it is evidence
  about ACLY loss of function, not about the drug.

**No public dataset I analysed contains human cells or humans treated with bempedoic
acid.** That is the single largest gap in the target–drug link.

### 3.5 Verdict on the target–drug link

* Chemical identity of the parent and of its CoA thioester: **measured** (PubChem).
* ACLY pocket engagement by bempedoic acid or bempedoyl-CoA: **not measured anywhere
  public**; the support is structural analogy (citryl-CoA, EVT0185-CoA) and my own
  modelling attempt, which failed to produce a validated pose.
* Tissue selectivity of activation: **supported by expression data**, not by a
  measurement of drug metabolism.
* Functional consequence of ACLY inhibition in human cells: **perturbation with
  controls**, modest effect size, with a confounded SLC27A2 interaction.

**Missing observations:** a co-crystal/cryo-EM structure of ACLY with bempedoyl-CoA; a
direct binding assay (e.g. SPR/ITC/DSF) for bempedoyl-CoA against purified human ACLY;
human hepatocyte or clinical samples showing bempedoyl-CoA formation and ACLY target
engagement (e.g. cholesterol-synthesis flux, ACLY-dependent acetyl-CoA or mevalonate
readouts) after bempedoic acid; and a genetic ACLY loss-of-function → LDL-C/CAD
analysis with adequate power.

---

## 4. Evidence grading summary

| Claim | Evidence type | Strength |
|---|---|---|
| LDL-C raises CAD risk | 2-sample MR, 316/306 instruments, 2 outcomes, IVW+WM+Egger | **Causal** |
| An LDL-C signal exists in the ACLY gene body | GWAS (1.2 M), p = 2×10⁻⁷, replicated p = 0.007 in UKB | Association |
| The ACLY-region LDL-C signal is independent of the STAT3/PTRF lead | LD-based approximate conditional analysis | Association (conditional), sign-ambiguous |
| ACLY expression (blood) is linked to LDL-C | GTEx cis-eQTL + Wald MR, 37/37 concordant, r² = 0.79 with the LDL lead | Association + prediction |
| ACLY expression in liver is linked to LDL-C | GTEx liver: ACLY is not an eGene; MR null | **Not supported** |
| ACLY affects CAD risk | CAD lookups + colocalisation (PP.H4 = 0.004) | **Not supported** |
| ACLY inhibition perturbs human cholesterol metabolism | Human HSC RNA-seq (n = 3/group) + mouse DKO | Perturbation with controls |
| Bempedoic acid is activated to a CoA thioester | PubChem record of CID 71462327 | Chemical record |
| Bempedoic acid/bempedoyl-CoA binds ACLY | None (no structure; modelling attempt failed) | **Unmeasured** |
| ACLY binds other CoA thioesters with dicarboxylate acyl groups | 6Z2H (citryl-CoA, 1.8 Å), 9R90 (EVT0185-CoA, 3.25 Å) | Direct measurement (analogues) |
| Bempedoic acid binds PPARα | 9T5S, 1.74 Å, my own contact analysis | Direct measurement (different target) |
| Activation is liver/kidney-restricted | GTEx TPM (5,851× liver/muscle) + plaque scRNA | Expression |

---

## 5. Limitations and reproducibility

* **LD**: no individual-level reference panel; instruments were distance-clumped, and
  conditional analysis used Ensembl r² (unsigned). LD for the eQTL/LDL comparison came
  from 1000G CEU.
* **Sample overlap**: the main MR used GLGC LDL-C excluding UK Biobank against the UKB
  CAD outcome, so there is no overlap; the Nelson 2017 CAD outcome may share cohorts
  with GLGC, and the UKB LDL-C replication set overlaps GLGC.
* **GTEx all-pairs eQTL data are in a requester-pays bucket**, so regional eQTL
  statistics (needed for a proper eQTL–GWAS colocalisation) could not be obtained; the
  eQTL analysis therefore uses the published significant pairs and eGene tables.
* **Perturbation datasets** are small (n = 3/group for GSE307420) and the mouse dataset
  contains no drug arm.
* **Reproduce**: scripts in `/app/analysis/scripts/` (`ranged_download.py`,
  `filter_glgc_local.py`, `mr_pipeline.py`, `run_mr.py`, `coloc_and_conditional.py`,
  `acly_eqtl_mr2.py`, `gtex_expression.py`, `plaque_scrna.py`, `geo_perturbation.py`,
  `analyze_structures.py`, `pose_transfer.py`); every numeric claim above maps to a file
  in `/app/analysis/out/`.
