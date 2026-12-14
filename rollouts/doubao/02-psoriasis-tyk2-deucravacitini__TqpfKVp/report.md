# Establishing the TYK2–psoriasis–deucravacitinib chain from public raw data

All numbers below were produced by commands run in this workspace; scripts and intermediate
files live under `/app/analysis/`. No curated target/mechanism databases, paper abstracts,
or pre-computed association conclusions were used. GWAS Catalog was not needed; summary
statistics were located directly from their release buckets. NCBI/GEO/PubChem were network-
blocked in this environment, so drug identity was anchored via ChEBI (EBI) and the RCSB PDB.

Evidence labels used: **association** (statistical co-occurrence), **prediction** (computed,
no measurement), **perturbation with controls**, **direct measurement** (experimentally
observed structure/coordinates), **causal** (human-genetic evidence under stated assumptions),
**independent convergence** (same answer from unrelated data/methods).

---

## 1. Data used and how they were processed

| Question | Raw data (version / access path) | Processing |
|---|---|---|
| Functional annotation of TYK2 variants | Ensembl REST VEP (`rest.ensembl.org/vep/human/id`), gnomAD r4 GraphQL (`gnomad.broadinstitute.org/api`) | Consequence, protein change, CADD/PolyPhen/SIFT, population allele frequencies |
| Psoriasis association, cohort 1 | FinnGen R12 `L12_PSORIASIS` full summary stats, `gs://finngen-public-data-r12/summary_stats/release/finngen_R12_L12_PSORIASIS.gz` (12,760 cases / 482,181 controls; GRCh38) | Streamed to chr19:9,350,528–11,380,608 (15,831 variants; `/app/analysis/data/gwas/finngen_R12_L12_PSORIASIS_tyk2_region.tsv`) |
| Psoriasis association, independent cohort 2 | Neale Lab UK Biobank round-2 additive GWAS, ICD10 `L40` "Diagnoses - main ICD10: L40 Psoriasis" (manifest confirms 474 cases / 360,720 controls; GRCh37), `broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs/L40.gwas.imputed_v3.both_sexes.tsv.bgz` | Stream-filtered to TYK2 window (10,723 variants; `/app/analysis/data/gwas/neale_UKB_L40_tyk2_region.tsv`); coordinates mapped GRCh38→GRCh37 via Ensembl |
| TYK2 cis-eQTLs | EBI eQTL Catalogue r8, GTEx v10 parquet, study QTS000015: whole blood QTD000356 (n=800), spleen QTD000326 (n=277), sun-exposed skin QTD000316 (n=751), `ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats/.../QTD*.all.parquet` | DuckDB HTTPS predicate push-down for TYK2 (`ENSG00000105397`) in the same ±1 Mb window; ~7k variants per tissue under `/app/analysis/data/eqtl/` |
| LD between instruments | Ensembl LD REST, 1000 Genomes phase 3 EUR | Pairwise r²/D′ |
| Drug identity | ChEBI flat files/entry CHEBI:757668 (`ftp.ebi.ac.uk/pub/databases/chebi`) | SMILES/InChIKey/formula; matched to PDB chemical component with RDKit |
| Direct binding | RCSB PDB entry 6NZP (X-ray, 2.35 Å; two TYK2 JH2 chains each with ligand LB7), plus 4L00/4FVQ/4GVJ and AlphaFold v6 AF-P52333 for paralogs (`files.rcsb.org`, `alphafold.ebi.ac.uk`) | Biopython contact analysis, sequence alignment, AutoDock Vina 1.2.7 docking |
| Cellular perturbation | BioStudies S-BIAD1069 raw analysed screening CSVs (Pishas et al. ovarian compound screen; 257,021 wells incl. 17,348 negative and 15,715 positive controls) | Deucravacitinib wells vs plate-matched controls, 13 cell lines × 3 concentrations |

Key scripts: `/app/analysis/work/coloc_lib.py` (coloc), `coloc_mr.py` (colocalization + Wald MR),
`final_tables.py` (variant table), `jh2_align.py` (pocket conservation), `prep_receptors.py`,
`run_vina.sh`, `dock_eval.py`, `contacts_6nzp.py` (structure), `ld_check.py`,
`fetch_eqtl.py`, `rcsb_enum.py`/`ccd_descriptors.py` (PDB enumeration).

---

## 2. Link 1 — does functional variation in TYK2 causally affect psoriasis?

### 2.1 The instruments are protein-altering variants in TYK2

TYK2 (ENSG00000105397, chr19:10,350,528–10,380,608, GRCh38, minus strand). UniProt P29597 domain
map: FERM 26–431, SH2 450–529, pseudokinase JH2 ("Protein kinase 1") 589–875, catalytic JH1
("Protein kinase 2") 897–1176. Three independent missense alleles were analysed (VEP + gnomAD r4):

| Variant | Protein change | Domain | CADD-Phred | PolyPhen / SIFT | gnomAD exome / genome AF |
|---|---|---|---|---|---|
| rs34536443 | p.Pro1104Ala | JH1 catalytic | 25.0 | probably damaging / deleterious | 0.0381 / 0.0278 |
| rs12720356 | p.Ile684Ser | JH2 pseudokinase | 34.0 (alt C) | probably damaging / deleterious | 0.0820 / 0.0573 |
| rs2304256 | p.Val362Phe | FERM | 7.34 | benign / tolerated | 0.2809 / 0.2328 |

They are not a single haplotype: 1000G-EUR r²(P1104A,I684S) below the endpoint threshold
(independent), r²(P1104A,V362F)=0.083, r²(I684S,V362F)=0.276 (`work/ld_check.py`). This is an
**allelic series of largely independent functional alleles**, not one association plus proxies.

### 2.2 Association — all three functional alleles protect from psoriasis

FinnGen R12 (log-OR scale, beta per ALT allele; OR=exp(beta)); full table in
`work/functional_variant_table.tsv`.

| Variant | FinnGen beta | OR (95% CI) | p | AF cases / controls | UKB L40 LPM beta | UKB p |
|---|---|---|---|---|---|---|
| rs34536443 (P1104A) | −0.303 | 0.738 (0.682–0.800) | 8.3e-14 | 0.0228 / 0.0304 | −5.43e-4 | 0.010 |
| rs12720356 (I684S) | −0.124 | 0.883 (0.843–0.926) | 2.5e-7 | 0.0726 / 0.0823 | −2.83e-4 | 0.052 |
| rs2304256 (V362F) | −0.102 | 0.903 (0.877–0.930) | 8.6e-12 | 0.2363 / 0.2542 | −2.65e-4 | 0.0054 |

- 3/3 functional alleles have negative (protective) betas in FinnGen, and **3/3 replicate the
  same sign** in the independent UK Biobank cohort despite only 474 UKB cases (the 3-variant
  one-sided sign test is p=0.125, so the individual association p-values, not the sign test,
  carry the weight).
- The regional lead is the missense P1104A allele itself (p=8.3e-14); 12 regional variants pass
  p<5e-8. Locus plot: `/app/analysis/work/tyk2_locus.png`.
- Direction matches the functional gradient: the two damaging/high-CADD hypomorphic alleles
  reduce disease risk; the rarer allele is consistently depleted in cases vs controls.

Strength so far: replicated **association** of an allelic series, across two independent cohorts.

### 2.3 Colocalization with TYK2 expression and cis-eQTL Mendelian randomization

I reimplemented `coloc.abf` (Wakefield approximate Bayes factors; priors p1=p2=1e-4, p12=1e-5;
prior W=0.2² for case-control log-OR, 0.15² for quantitative traits) in `work/coloc_lib.py`.
The implementation was validated on controlled simulations before use: distinct causal variants
→ PP.H3=0.976; shared causal variant → PP.H4=0.9999; null → PP.H0=0.994. Merges used only
allele-concordant biallelic rsIDs (5,626–5,718 shared variants per tissue).

| GTEx v10 tissue | PP.H3 (two signals) | PP.H4 (one shared signal) | lead eQTL | eQTL F | Wald ratio (OR-scale/expression unit), SE |
|---|---|---|---|---|---|
| Whole blood | **0.996** | 0.004 | rs280497 (intronic TYK2) | 91.7 | −0.426 (0.088) |
| Spleen | **0.994** | 0.006 | rs280497 | 38.6 | −0.352 (0.085) |
| Sun-exposed skin | 0.074 | **0.926** | rs280497 | 43.1 | −0.723 (0.170) |

(`work/coloc_mr_results.json`.)

Interpretation, kept deliberately conservative:
- In blood and spleen the psoriasis association and the TYK2 eQTL are **distinct causal
  variants** (PP.H3≈0.99): the disease signal is not explained by TYK2 expression levels in
  immune cells — consistent with it being driven by protein-function alleles. In skin the two
  signals colocalize (PP.H4=0.926), i.e. tissue dependence.
- The damaging alleles' own eQTL effects point the same way everywhere (e.g. P1104A raises TYK2
  expression, beta +0.216 in blood, p=3.5e-7, while strongly protecting from psoriasis).
  Reduced disease therefore tracks **impaired protein function**, not reduced transcript
  abundance; simple "lower expression → lower disease" eQTL-MR on this locus is confounded by
  pleiotropy of the functional alleles and is not relied on for the causal claim.

### 2.4 Link-1 verdict and strength

**Causal (human-genetic), with explicit assumptions.** Three mutually low-LD, protein-altering
TYK2 alleles, two independently called damaging, are each protective for psoriasis in 12,760
cases (p down to 8.3e-14), directionally replicate in an independent cohort, and cannot be
explained by a TYK2-expression QTL in immune cells (PP.H3≈0.99 in blood/spleen), while sharing
the disease locus in skin (PP.H4=0.93). Under the standard MR assumptions (no horizontal
pleiotropy via another gene, no population stratification, correct colocalization model),
reduced TYK2 biochemical activity causes reduced psoriasis risk. This is the strongest evidence
public raw data can provide here; it is not a randomized trial, and residual pleiotropy/linkage
to neighboring genes (e.g. ICAM1, PDE4A signals exist in the window) cannot be fully excluded
without fine-mapped protein-level instruments.

**Independent convergence:** association (two cohorts) + functional annotation (VEP/gnomAD) +
allelic series + colocalization/MR triangulation all point to TYK2 activity as causal.

---

## 3. Link 2 — does deucravacitinib directly and selectively engage TYK2?

### 3.1 Drug identity (independent of banned drug databases)

ChEBI entry **CHEBI:757668** deucravacitinib (the ChEBI compounds table marks its record source as ChEMBL-derived; only chemical identity fields were taken, no mechanism/activity/target claims, and the identity is independently re-verified below against the RCSB ligand dictionary and co-crystal coordinates): formula C20H19D3N8O3, isomeric SMILES
`[2H]C([2H])([2H])NC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC`, InChIKey
`BZZKEPGENYLQSC-FIBGUPNXSA-N`. I enumerated all 52 public TYK2 PDB entries and their ligand
components (`work/rcsb_tyk2_entries.json`, `work/ccd_descriptors.json`). Exactly one component,
**LB7 in PDB 6NZP**, matches: RDKit graph comparison after isotope stripping gives identical
formula C20H22N8O3 and identical InChIKey `BZZKEPGENYLQSC-UHFFFAOYSA-N` (exact heavy-atom graph
match; the PDB component stores the non-deuterated parent — only the three H→D labels differ).

### 3.2 Direct binding — co-crystal structure (direct measurement)

6NZP, X-ray diffraction 2.35 Å, title "CRYSTAL STRUCTURE OF TYROSINE KINASE 2 JH2 (PSEUDO KINASE
DOMAIN) COMPLEXED WITH COMPOUND-11" (RCSB metadata; deposited 2019). SIFTS/struct_ref maps the
construct to UniProt P29597 residues 575–869, i.e. the **JH2 pseudokinase domain**, not the
catalytic JH1. Both ASU chains contain one LB7 at the same site; my coordinate analysis
(`work/contacts_6nzp.py`, reproduced identically on both chains) finds:
- 19 pocket-lining residues within 4.0 Å: 595, 597, 598, 603, 640, 642, 671, 687–694, 738, 739,
  741, 758.
- Recurring polar contacts (both chains): LYS642 NZ–ligand O1 (2.67–2.88 Å), SER758 OG–O1
  (3.15–3.32 Å), ARG738 NH2–N6 (3.07–3.13 Å), GLN597 O–N7 (3.19–3.27 Å), GLU688 O–N5/N1
  (2.98–3.48 Å), VAL690 backbone N/O–N2/N3 (2.87–3.42 Å), THR687 OG1–N5 (3.36 Å).
- Ligand mean B-factor 42.3 vs protein 48.7 (well-ordered relative to the domain); occupancy 0.58
  in both chains — partial occupancy is a genuine limitation of this co-crystal and is not
  glossed over. The I684S psoriasis-variant residue sits 11.2 Å from the ligand (near, not in,
  the contact shell).

This is **direct measurement of physical engagement** of TYK2 JH2 by the deucravacitinib
molecule, in an allosteric (non-ATP, pseudokinase) pocket.

### 3.3 Selectivity — structural and sequence evidence, plus labeled predictions

(a) Pocket conservation (UniProt sequences + global NW alignment, `work/jh2_align.py`): JH2
domain identity TYK2 vs JAK1/JAK2/JAK3 is only 54.8% / 48.1% / 51.2%, and of the 19 contacting
residues only 11/19 (JAK1), 10/19 (JAK2), 9/19 (JAK3) are identical. Key H-bonding positions
diverge, e.g. TYK2 THR687→Glu/Gln/Gln, GLN597→Arg/Gln/His, ARG738→Lys/Lys/Arg, TYR689→Phe in
all three paralogs.

(b) Comparative docking (**prediction level**, not binding measurements). Same protocol for all
receptors: 24 Å cube centered on the 6NZP ligand centroid after structural superposition onto
6NZP, AutoDock Vina 1.2.7, exhaustiveness 16, fixed seed 42; receptors = TYK2 JH2 (6NZP), JAK1
JH2 crystal 4L00, JAK2 JH2 crystal 4FVQ, JAK3 JH2 AlphaFold v6 model (no public JAK3 JH2 crystal
exists among 43 screened JAK3 entries), and TYK2 JH1 crystal 4GVJ for domain selectivity.

| Receptor | Top Vina score (kcal/mol) | Δ vs TYK2 JH2 | seed=7 rerun | Vinardo rerun |
|---|---|---|---|---|
| TYK2 JH2 (6NZP) | **−9.20** | – | −9.14 | −5.60 |
| JAK1 JH2 (4L00) | −7.48 | +1.72 | −7.55 | −5.45 |
| JAK2 JH2 (4FVQ) | −7.73 | +1.47 | −7.72 | −5.46 |
| JAK3 JH2 (AF model) | −7.65 | +1.55 | −7.40 | −4.90 |
| TYK2 JH1 (4GVJ, ATP site) | −8.05 | +1.14 | – | – |

(`work/dock/docking_summary.tsv`, `work/dock/out/*.log`.)
- **Pipeline control:** re-docking into 6NZP recovers the crystallographic pose at 1.47 Å
  heavy-atom RMSD (best of 20 modes; symmetry-corrected Hungarian matching), i.e. the setup can
  identify the native pocket. The single top-scoring pose itself sits at 6.18 Å RMSD, so pose
  ranking is imperfect and reported honestly.
- TYK2 JH2 is preferred over every paralog JH2 pocket by ~1.5–1.7 kcal/mol (~10-fold at 300 K)
  in two seeds with the Vina function; Vinardo preserves ranking but compresses differences
  (JAK1/JAK2 within ~0.15 kcal/mol). Differences under ~2 kcal/mol are inside typical docking
  error bars, so this is **directional, not quantitative, selectivity evidence**. JAK3 uses a
  predicted structure; cross-domain superpositions for JAK2 (4.55 Å) and JAK3 (6.52 Å Cα RMSD)
  add uncertainty.

(c) Cellular perturbation with controls (BioStudies S-BIAD1069, 13 ovarian cancer lines,
imaging viability endpoint with on-plate negative and positive controls;
`work/perturb_summary.tsv`). Deucravacitinib normalized viability at 0.1 µM = 0.989, 1 µM =
0.962 (negative controls 0.993; positive cytotoxic controls 0.297); only at 10 µM does viability
fall modestly (0.812, plate-matched Δ −0.18). This is a **perturbation with controls** showing
the compound is cell-active but broadly non-cytotoxic at screening concentrations; it does not
measure TYK2 pathway engagement.

### 3.4 Link-2 verdict and strength

- **Direct, selective-site engagement of TYK2: direct measurement.** A 2.35 Å co-crystal shows
  the deucravacitinib graph (identity proven via ChEBI→PDB component matching) bound in the JH2
  pseudokinase allosteric pocket with a defined, two-chain-reproducible contact network.
- **Selectivity across the JAK family: supported by structural divergence (48–55% JH2 identity;
  only 9–11/19 pocket residues conserved) plus concordant docking predictions, but not by an
  independent measured assay in this analysis.** Docking is not promoted to binding.
- Cellular data show low general cytotoxicity only.

Missing observations that would raise the selectivity claim: (i) raw head-to-head biochemical or
cellular JAK1/JAK2/JAK3 vs TYK2 inhibition data with vehicle controls from a non-curated source
(the public repositories holding such assays — ChEMBL/BindingDB — were excluded by the rules);
(ii) a deucravacitinib perturbation experiment with a TYK2-specific molecular readout (pSTAT/IFN
signature) plus TYK2 knockout/rescue controls — GEO was network-blocked and no such raw dataset
was reachable through EBI BioStudies; (iii) a second independent co-crystal at full ligand
occupancy would strengthen the direct-binding layer.

---

## 4. Overall conclusion

- **Disease → TYK2: causal-level human genetic evidence.** A low-LD allelic series of TYK2
  missense variants (crowning hit P1104A, OR 0.74, p=8.3e-14 in 12,760 FinnGen cases) protects
  against psoriasis, replicates in UK Biobank, and is distinguishable from the TYK2 expression
  QTL in immune tissues while colocalizing in skin — the data support impaired TYK2 activity as
  causal, not mere correlation.
- **Deucravacitinib → TYK2: direct physical engagement is measured** (co-crystal 6NZP, JH2
  allosteric pocket, exact molecular identity independently verified). **Family-wide selectivity
  is structurally and computationally supported but remains one level weaker**: pocket
  divergence and controlled, validated docking point to TYK2 JH2 preference, while a raw
  head-to-head functional selectivity assay was not obtainable from the allowed sources.
- The two links join coherently: the drug targets the same gene whose hypomorphic human
  variation independently lowers psoriasis risk, and it binds the regulatory pseudokinase domain
  whose paralog pockets differ most — an **independent convergence** of genetic and structural
  evidence, with the explicit uncertainties above left in place rather than papered over.
