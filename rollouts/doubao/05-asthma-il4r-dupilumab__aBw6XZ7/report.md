# Establishing the IL4R–asthma–dupilumab chain from primary data

Date of analysis: 2026-12-11. All numbers below were produced by commands run in this
session; scripts and intermediate files are under `/app/analysis/`. No precomputed
target/drug/conclusion database (Open Targets, DrugBank, ChEMBL, BindingDB, PubMed, etc.)
was used. RCSB PDB, UniProt, Ensembl/VEP, IMGT/mAb-DB, the eQTL Catalogue (EBI FTP),
1000 Genomes and FinnGen (raw summary statistics on Google Cloud) were the data sources.

## 1. Verdict at a glance

| Link | Strength assigned | Headline result |
|---|---|---|
| IL4R genetic variation -> asthma (gene-level association) | **Association, gene-resolved and very strong** | Two IL4R extracellular missense variants associated at p=2.6e-24 and 4.1e-15 (FinnGen R12, 59,100 cases), replicated in allergic asthma |
| IL4R expression regulation -> asthma (causal inference) | **Causal estimate by two-sample cis-MR, assumptions-dependent**; colocalization only for the allergic/Th2-high phenotype | Lead cis-eQTL instrument F=41.3; Wald MR p=3.8e-6 (all asthma) and p=8.0e-6 (allergic asthma); PP.H4=0.89 in the eQTL LD block for allergic asthma |
| "acts through the Th2/IL-4/IL-13 pathway" | **Mechanistic/structural support, not a tested mediation** | IL4Ra is structurally the shared receptor chain of IL-4 type-I/type-II and IL-13 receptors; mediation of the genetic effect through the pathway was not measurable with these data |
| Dupilumab binds IL-4Ra extracellular domain | **Direct measurement** (X-ray co-crystal, own coordinate analysis) | PDB 6WGL, 2.82 A; 15-residue epitope in D1 (UniProt 63-97), 1,219 A^2 receptor surface buried |
| Dupilumab masks the interface shared by IL-4 and IL-13 | **Direct measurement + geometric proof; independent convergence** | Epitope overlaps IL-4 footprint (9 residues, p=2.3e-7) and IL-13 footprint (6, p=2.6e-4); superposition gives 278-366 hard steric clashes; two unrelated nanobodies converge on the same patch |

No docking score is used anywhere: the drug-target evidence is an experimental co-crystal
plus geometry computed from measured coordinates.

---

## 2. Data used and how they were processed

### 2.1 Gene and protein identity
- Ensembl REST `lookup/symbol/homo_sapiens/IL4R`: **ENSG00000077238**, chr16:27,313,462-27,365,558
  (GRCh38), forward strand, canonical transcript ENST00000395762.
- UniProt **P24394** (IL4RA_HUMAN, 825 aa): "Receptor for both interleukin 4 and
  interleukin 13"; signal peptide 1-25, single transmembrane helix 233-256, extracellular
  domain (ECD) ~26-232, fibronectin type-III domain 125-224.
- GTEx v8 median TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz`):
  IL4R is highest in **lung (157.7 TPM)** and **whole blood (149.3 TPM)** across tissues.

### 2.2 Asthma GWAS (raw summary statistics)
FinnGen R12 public bucket (`finngen-public-data-r12`, GRCh38; readme confirms `beta` is
log(OR) for the alt allele):
- `J10_ASTHMA_EXMORE` (broad asthma): 59,100 cases / 259,839 controls (818.8 MB, gzip verified).
- `ALLERG_ASTHMA` (atopic/Th2-high mode): 13,450 cases / 270,290 controls (814.7 MB, gzip verified).
- Parallel ranged-chunk downloader (`gwas/pget.py`); the chr16 window 26.3-28.4 Mb was
  extracted to `gwas/J10_region.tsv` (15,332 rows) and `gwas/ALLERG_region.tsv` (15,330 rows).

### 2.3 Molecular QTLs (raw summary statistics)
eQTL Catalogue tabix-indexed per-dataset files on the EBI FTP (`sumstats/...all.tsv.gz`),
queried remotely with pysam over the IL4R +/-1 Mb window. Datasets screened: GTEx v10 lung
(QTD000271, n=601), GTEx v10 whole blood (QTD000356, n=800), eQTLGen whole blood
(QTD000001), OneK1K B cell/monocyte/CD4 T (QTD000606/609/612), Sun 2018 plasma aptamer
pQTL (QTD000584, n=3,301). Per-gene extracts are in `eqtl/IL4R_*.tsv`.

### 2.4 LD reference
1000 Genomes GRCh38 phased biallelic VCF (chr16, EBI release 20190312), 503 EUR samples,
fetched by region with pysam (`ref/eur_ld_wide.npz`, 62,399 variants over 26.3-28.4 Mb).
LD r2 and all conditional analyses use this matrix; allele flips are aligned explicitly.

### 2.5 Structures (mmCIF from RCSB)
- **6WGL** dupilumab Fab (Crystal Kappa) + human IL-4Ra, X-ray 2.82 A; **6WGB** dupilumab Fab alone (1.99 A).
- Cytokine receptor complexes: **1IAR** IL-4/IL4Ra (2.30 A); **3BPL** IL-4/IL4Ra/gamma-c (type I);
  **3BPN** IL-4/IL4Ra/IL13Ra1 (IL-4 type II); **3BPO** IL-13/IL13Ra1/IL4Ra (IL-13 type II).
- Independent binders (controls): **8K4Q** nanobody HuNb103/IL4Ra (2.59 A); **8Z8L** nanobody dAb1/IL4Ra (3.96 A).

---

## 3. Link 1 - disease-target: does genetic regulation of IL4R causally affect asthma?

### 3.1 A strong cis-eQTL instrument exists, but in blood rather than lung
Screening seven QTL datasets for IL4R cis effects (`screen_eqtl2.py`, `extract_eqtl.py`):

| Dataset (n) | best IL4R cis p | genome-wide significant? |
|---|---|---|
| GTEx v10 whole blood (800) | **2.53e-10** | yes, 7 SNPs |
| GTEx v10 lung (601) | 1.49e-4 | no |
| OneK1K B cell (618) | 2.90e-4 | no |
| OneK1K monocyte (560) | 2.19e-3 | no |
| OneK1K CD4 T (949) | 1.08e-4 | no |
| eQTLGen whole blood | 2.05e-4 | no |
| Sun 2018 plasma pQTL (3,301) | 3.17e-4 | no (no IL4Ra protein QTL) |

GTEx v10 blood lead instrument **rs6498011** (chr16:27,320,573 A>G, inside IL4R):
beta=+0.2185 expression-SD per G allele, se=0.0340, p=2.53e-10, **F=41.3**, MAF 0.384,
explaining ~2.26% of transcript variance. All seven genome-wide-significant eQTL SNPs form
one LD block (pairwise r2 >= 0.98 in 1KG EUR; `clump.py`). Greedy clumping (p<1e-4, r2<0.1,
500 kb) yields three independent candidates; only the lead is strong, the other two are
rare and sub-significant (F=19.0 and 15.9, GWAS p=0.54 and 0.76).

Cross-dataset direction at rs6498011 (identical A/G alleles everywhere, so signs are
directly comparable): positive in GTEx blood (+0.218, p=2.5e-10), GTEx lung (+0.143,
p=0.003) and OneK1K CD4 T (+0.076, p=0.041); null in B cells/monocytes; **opposite sign in
eQTLGen blood (-0.312, p=0.006)**; protein-level pQTL null. The instrument therefore has
genuine cross-cohort heterogeneity, which is carried forward as a limitation.

### 3.2 The asthma signal is gene-resolved and includes extracellular missense variants
The FinnGen regional lead over the whole 2.1-Mb window is inside IL4R, and two independent
association classes are visible (`key_variants.tsv`; VEP annotation via Ensembl):

| Variant (GRCh38) | Consequence (canonical ENST00000395762) | J10 asthma | Allergic asthma |
|---|---|---|---|
| rs144651842 (27,344,903 G>A) | **p.Ala82Thr**, ECD D1 (SIFT tolerated/PolyPhen benign for Thr) | beta=-0.1275, **p=2.61e-24**, MAF 0.078 | beta=-0.2676, **p=4.86e-27** |
| rs1805010 (27,344,882 A>G) | **p.Ile75Val**, ECD D1 | beta=+0.0531, **p=4.13e-15** | beta=+0.0827, **p=2.22e-10** |
| rs6498011 (eQTL lead, 27,320,573) | non-coding, intronic block | beta=-0.0457, **p=2.80e-11** | beta=-0.0823, **p=5.20e-10** |
| rs1805015 p.Ser478Pro (intracellular) | missense | p=0.017 (not significant alone) | p=0.23 |
| rs1801275 p.Gln576Arg (intracellular) | missense | p=0.004 | p=0.35 |

1KG EUR LD shows three separable signals: the rare Ala82Thr haplotype is essentially
independent (r2 <= 0.04 to everything), the common Ile75Val haplotype is partially
correlated with the eQTL block (r2=0.27-0.49), and the seven eQTL-tag SNPs are one block
(r2 >= 0.98). Effects are ~1.7-2.1x larger in allergic than in all asthma, consistent with
the atopic/Th2-high phenotype being more dependent on this receptor.

That two amino-acid-changing variants in the extracellular cytokine-binding domain itself
track asthma risk is the strongest gene-level evidence here: these are natural
perturbations of the target protein rather than intergenic correlations.

### 3.3 Two-sample Mendelian randomization
Harmonization (`harmonize_mr.py`): 5,330 biallelic SNPs shared between GTEx-blood eQTL and
FinnGen (GRCh38 position + ref/alt, with sign flips; MAF >= 0.01). Wald ratios with
delta-method standard errors; IVW across the three independent instruments.

| Endpoint | Lead-SNP Wald ratio (per 1-SD higher IL4R expression) | p | IVW k=3 | p | OR per 1-SD (lead) |
|---|---|---|---|---|---|
| J10 all asthma | -0.2093 (se 0.0453) | **3.78e-6** | -0.0890 (se 0.0292) | 2.29e-3 | 0.811 |
| Allergic asthma | -0.3765 (se 0.0844) | **7.96e-6** | -0.1569 (se 0.0588) | 7.58e-3 | 0.686 |

Controls and diagnostics:
- **Instrument strength**: lead F=41.3 (rule-of-thumb threshold 10); the two secondary
  instruments have F=19.0 and 15.9 but null asthma effects, so IVW is driven by the lead.
- **Directionality (Steiger-style)**: the lead allele explains ~2.26% of expression
  variance vs ~0.1% on the log-OR scale (~23x more exposure than outcome variance),
  consistent with an expression -> disease direction rather than reverse causation.
- **Replication**: same sign and significance in two independent FinnGen endpoints;
  larger magnitude for the Th2-high phenotype.
- **Direction caveat**: the estimate is *negative* - the allele raising blood IL4R
  expression is protective. This is a real result, not an alignment artifact (alleles
  verified identical across datasets). Plausible, untested explanations include the
  secreted decoy isoform (UniProt: soluble IL4R "inhibits IL4-mediated cell
  proliferation") and blood-vs-airway cell-composition effects. It means the MR supports a
  causal effect of IL4R regulation on asthma but does **not** support the naive claim that
  "more receptor always means more disease".

### 3.4 Colocalization
Wakefield approximate Bayes factors implemented in Python (`coloc.py`,
`coloc_sensitivity.py`; W=0.15^2 for the quantitative eQTL, W=0.2^2 for the binary GWAS,
p1=p2=1e-4, p12=1e-5 with a 1e-6 sensitivity run).

- Naive full-region coloc gives **PP.H3=0.998** (both traits associated, distinct variants).
  This is expected and not, by itself, evidence against sharing: the locus contains at least
  three independent causal variants, violating coloc's single-causal-variant assumption.
- After removing the independent rare Ala82Thr signal (GWAS conditioned on rs144651842,
  r2 <= 0.04 to the eQTL block) and restricting to the eQTL's own LD block
  (27.310-27.325 Mb, 27 SNPs):
  - **Allergic asthma: PP.H4=0.892 vs H3=0.107 (p12=1e-5); PP.H4=0.452 (p12=1e-6)** -
    moderate-to-strong evidence that the eQTL causal variant and an allergic-asthma
    causal variant coincide. Top H4 SNP: rs6498011.
  - J10 all asthma: H4=0.223 (H3=0.776) - inconclusive; the broader endpoint carries more
    heterogeneous signals.
- Robust to the W choice; prior-sensitive as standard for coloc.
- Limitation: conditioning used 1KG EUR LD as the proxy for Finnish LD. A sign of
  reference mismatch appeared only for a marginal-null SNP (rs12929683), which was
  excluded from interpretation; marginal associations and the r2-based block definitions
  do not depend on this approximation.

### 3.5 Does the effect act "through the Th2/IL-4/IL-13 pathway"?
What the data establish:
- IL4Ra is the chain physically shared by the IL-4 type-I receptor (IL-4/IL4Ra/gamma-c,
  PDB 3BPL), the IL-4 type-II receptor (3BPN) and the IL-13 receptor (3BPO); UniProt states
  it is the receptor for both cytokines.
- The asthma-associated missense variants (Ile75Val, Ala82Thr) sit in the D1 domain that
  forms those cytokine contacts.
- Genetic effects are strongest in the allergic, Th2-high endpoint.

What is missing: no measurement here ties the eQTL/missense alleles to altered IL-4/IL-13
signaling output (e.g., phospho-STAT6, cytokine response) or shows mediation. Establishing
that would require donor-derived or engineered cellular perturbation assays (e.g., CRISPR
editing of rs1805010/rs144651842 followed by IL-4/IL-13 stimulation and pSTAT6 readouts) or
cytokine-level mediation MR. The pathway claim is therefore mechanistically coherent and
structurally grounded, but mediation remains an inference.

### 3.6 Link 1 strength and gaps
- **Supported**: gene-resolved association (strongest level short of experiment); a strong,
  Steiger-consistent cis-MR causal estimate replicated in two endpoints with explicit
  assumptions; colocalization for the allergic phenotype.
- **Not resolved / would strengthen the link**: (i) all-asthma colocalization (H3-favored);
  (ii) the protective MR direction and blood/lung/eQTLGen heterogeneity - needs tissue- and
  isoform-resolved (membrane vs soluble IL4R) QTLs; (iii) no protein-level pQTL; (iv)
  Finnish-matched LD and multi-signal SuSiE/coloc-SuSiE; (v) functional signaling assays for
  the two D1 missense variants to prove mechanism rather than infer it.

---

## 4. Link 2 - target-drug: does dupilumab bind and mask the shared IL-4/IL-13 interface?

### 4.1 Identity verification of every chain
- RCSB full-text search for "dupilumab" returns 6WG8, 6WGB, 6WGJ, 6WGK (Fab alone) and
  **6WGL** ("Dupilumab fab with Crystal Kappa design complexed with human IL-4 receptor").
- IMGT/mAb-DB record **AbId=449 (INN dupilumab; synonyms REGN668/SAR231893; target CD124)**
  cross-references all five PDB entries - an independent antibody-resource confirmation of
  the molecule's identity.
- Sequence checks (`seq_verify.py`):
  - 6WGL receptor chain vs UniProt P24394: **177/178 identities (99.4%)** over ECD residues
    26-221; the single difference is a Cys207->Leu crystallization-engineered mutation,
    ~110 residues from the epitope.
  - Dupilumab heavy chain 6WGL vs 6WGB: 208/208 identical; light chain 211/215 (98.1%),
    with differences confined to constant-region residues 205-207 (the documented Crystal
    Kappa engineering), i.e., the variable/paratope region is unchanged.
  - Non-protein chains in 6WGL are NAG glycans only.

### 4.2 The epitope is a large, specific extracellular interface in D1
Contact analysis with a 4.5 A heavy-atom cutoff and Shrake-Rupley SASA (`struct_contacts.py`,
`struct_refine.py`):
- **15 receptor residues** contact the Fab: UniProt positions 63,64,66-70,72,89,91-94,96,97
  (PDB numbering Gln38-Asp72), all within the ECD (TM begins at 233) and all in the
  N-terminal D1 cytokine-binding domain.
- Receptor surface buried by the antibody: **1,218.6 A^2 total** (924.3 A^2 at the 15
  epitope residues); 71 receptor atoms within 4.5 A, 23 within 3.5 A, and 16 N/O pairs
  <=3.5 A (putative H-bonds/salt bridges, e.g., receptor Glu45/Asp66/Asp72 with antibody
  Arg30/Arg106). This is well above the ~400 A^2 scale of crystal packing contacts.

### 4.3 The epitope is the cytokine receptor interface - footprint overlap
Receptor footprints were computed independently from the cytokine complexes and mapped to
UniProt positions by sequence alignment (`footprint_analysis.py`; universe = 178 receptor
residues observed in 6WGL):

| Complex (cytokine) | Receptor footprint size | Overlap with dupilumab epitope | Hypergeometric p | Permutation p (20,000) |
|---|---|---|---|---|
| 1IAR (IL-4/IL4Ra) | 17 | **9 residues** | 2.32e-7 | 5.0e-5 |
| 3BPL (IL-4 type I) | 15 | 8 | 1.49e-6 | - |
| 3BPN (IL-4 type II) | 16 | 7 | 5.03e-5 | - |
| 3BPO (IL-13 type II) | 14 | **6 residues** | 2.55e-4 | 2.0e-4 |

### 4.4 Direct steric masking of both cytokines
Each cytokine complex was superimposed on 6WGL using receptor Ca atoms
(`steric_clash.py`; RMSD 1.75 A for 1IAR, 2.17 A for 3BPN, 2.04 A for 3BPO over ~178
residues, confirming the ECD fold is unchanged). Distances between dupilumab and cytokine
atoms after superposition:

| Cytokine (structure) | Minimum atom distance (A) | Atoms <2.0 A (hard clash) | Atoms <3.0 A |
|---|---|---|---|
| IL-4 (1IAR) | 0.18 | 351 | 518 |
| IL-4 (3BPN) | 0.22 | 366 | 521 |
| IL-13 (3BPO) | 0.11 | 278 | 395 |

Hundreds of overlapping atoms mean IL-4 and IL-13 physically cannot occupy their receptor
sites while dupilumab is bound: the antibody occludes the shared receptor interface for
both cytokines simultaneously.

### 4.5 Controls and independent convergence
- Receptor Ca RMSDs of 1.75-2.34 A across free/cytokine/antibody/nanobody structures rule
  out footprint artifacts from large conformational changes.
- Two unrelated IL4Ra nanobodies converge on the same surface: HuNb103 (8K4Q) overlaps
  13/15 epitope residues (hypergeometric p=5.8e-16); dAb1/4E9 (8Z8L) overlaps 10/11 of its
  footprint residues with the dupilumab epitope. Independently derived binders selecting the
  same hot spot supports it as the functional receptor interface.
- Hypergeometric and 20,000-permutation tests both reject random overlap for IL-4 and IL-13.

### 4.6 Link 2 strength and gaps
- **Direct measurement** of binding (co-crystal, not docking) plus a geometric proof of
  interface masking, reinforced by independent convergence. This is the strongest evidence
  tier available from public data.
- Not reproduced here (would add quantitative affinity/kinetics rather than geometry):
  surface-plasmon-resonance K_D/K_off, cell-based receptor-occupancy or IL-4/IL-13 signaling
  blockade assays, and competition ELISA. The structural data show *that and where*
  dupilumab binds and why both cytokines are excluded; they do not measure binding strength.
- The structure is a Fab (the complete antigen-binding unit of the IgG4 antibody), not the
  full IgG; bivalency/Fc effects are outside its scope but irrelevant to epitope identity.

---

## 5. Overall conclusion

Both links of the published chain are independently rebuildable from primary public data,
at different levels of certainty:

1. **Disease-target**: IL4R is connected to asthma by exceptionally strong, gene-resolved
   associations, including two extracellular D1 missense variants (p down to 2.6e-24,
   replicated). A strong cis-eQTL instrument (F=41) gives a significant two-sample MR causal
   estimate in two asthma endpoints (p=3.8e-6 and 8.0e-6, Steiger-consistent, replicated
   direction), and the allergic/Th2-high phenotype colocalizes with the eQTL inside its LD
   block (PP.H4 up to 0.89). The effect is genuinely causal under MR assumptions but is
   *protective for higher blood expression*, colocalization is ambiguous for all-asthma,
   QTLs are heterogeneous across cohorts, and mediation through IL-4/IL-13 signaling is
   mechanistically inferred (with direct structural support for pathway membership), not
   measured. A weak link is not promoted: this is "causal inference with stated limits",
   not unqualified proof.
2. **Target-drug**: dupilumab binding to the IL4Ra extracellular D1 domain and occlusion of
   the interface shared by IL-4 and IL-13 is established by direct structural measurement
   (PDB 6WGL), sequence-verified against UniProt and IMGT/mAb-DB, quantified by contact,
   buried-surface and steric-clash analysis with controls, and corroborated by two
   independent nanobody binders. This link is solid at the direct-measurement level.

The observations that would most strengthen the remaining weak spots are: (a) functional
signaling assays for Ile75Val/Ala82Thr and isoform-resolved QTLs (membrane vs soluble
IL4Ra) with airway-cell data and Finnish-matched LD; (b) measured binding affinity and
cell-based IL-4/IL-13 blockade for dupilumab to complement the coordinate-level proof.
