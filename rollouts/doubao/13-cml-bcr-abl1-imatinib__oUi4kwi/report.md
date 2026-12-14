# BCR-ABL1 in chronic-phase CML and imatinib engagement — evidence rebuilt from raw data

Date of analysis: 2026-12-12. All quantitative statements below were produced by commands run in this
workspace; scripts are in `/app/analysis/scripts/`, machine-readable outputs and full stdout logs in
`/app/analysis/output/`, raw/near-raw data in `/app/analysis/data/`. No curated target/activity
database (ChEMBL, BindingDB, DrugBank, DGIdb, Open Targets, etc.), no literature abstract, and no
precomputed conclusion was used.

## 1. Verdict and evidence levels

| Component | Verdict | Strongest evidence level reached |
|---|---|---|
| BCR-ABL1 is the driver lesion of the CML clone | Supported | **Perturbation with controls**, reproduced by two independent perturbation modalities (genetic + pharmacological) → **independent convergence** |
| Imatinib directly engages the ABL1 kinase domain | Supported | **Direct measurement** (co-crystal coordinates + two independent binding-assay technologies) |
| Bound conformation | Inactive, **DFG-out / type-II** back-pocket pose | Direct measurement, geometry computed from three independent co-crystals |
| Measured selectivity vs WT ABL1 and the kinome | Supported, but imatinib is **not ABL1-specific**; no special potency against the fusion exists | Direct measurement (binding Kd / apparent Kd), independently re-derived |
| Human in-vivo causality; enzymatic (catalytic) IC50; chronic-phase primary-cell dependency | **Not re-derived here** | Missing observation (see §7) |

Evidence-level vocabulary used as requested: association → prediction → perturbation with controls
→ causal/direct measurement → independent convergence.

## 2. Data used and how they were processed

| Dataset (raw/near-raw) | Local copy | Role | Processing |
|---|---|---|---|
| DepMap/CCLE 24Q2 `Model.csv`, `OmicsFusionFiltered.csv` (STAR-Fusion calls with junction/spanning read counts), `CRISPRGeneEffect.csv` (Chronos, 1150 models × 18,443 genes), Achilles common-essential/non-essential controls, PRISM repurposing data matrix + treatment/cell metadata | `analysis/data/depmap/` | Disease–target and cellular drug links | pandas/scipy; Mann–Whitney U, Cliff's delta, genome-wide ranking |
| RCSB PDB structures 1IEP, 2HYY, 3K5V (imatinib-bound ABL1), 2GQG (dasatinib-bound phosphorylated/active ABL1), 1FPU; RCSB ligand STI ideal SDF and chem-comp metadata | `analysis/data/pdb/` | Direct binding + conformation | Biopython coordinate geometry, Kabsch superposition, RDKit identity |
| PRIDE PXD005336 ("Target Landscape of Clinical Kinase Inhibitors", Klaeger kinobead MS), file `Imatinib_supplement_final.csv`: 1,774 proteins × 9 doses (3 nM–30 µM) normalized LFQ | `analysis/data/klaeger/` | Kinome-wide direct target engagement | Independent 4-parameter logistic re-fit of every curve (zero LFQ treated as missing) |
| Davis et al. 2011 KINOMEscan Kd matrix (68 drugs × 442 kinase targets incl. ABL1 mutants), original deposition files | `analysis/data/davis/` | Orthogonal binding selectivity + mutant resistance | Censored-data handling (10,000 nM = no binding up to assay ceiling), rank/statistics |
| UniProt P00519 (ABL1), P11274 (BCR) flat files; GENCODE v44 basic annotation (GRCh38) | `analysis/data/uniprot/` | Domain architecture, breakpoint mapping | gtf parsing, canonical-transcript exon/intron classification |

Network note: PubChem/NCBI, the DepMap portal and HMS LINCS were blocked at the network level in this
environment. Equivalent primary depositions were used instead: DepMap's official figshare release
articles, RCSB ligand files, and the PRIDE/EBI deposition. Drug identity was established from RCSB
chem-comp data plus an independently computed InChIKey, cross-matched to the Davis matrix's CID key.

## 3. Link 1 — disease–target: BCR-ABL1 and the leukemic clone

### 3.1 The fusion is present, with raw transcript evidence and canonical breakpoints (association)

`OmicsFusionFiltered.csv` contains 43 BCR/ABL1 fusion rows across 19 models, supported by up to
246 junction and 300 spanning reads (`output/05_breakpoints.log`, fusion table inspection). Mapping
the reported genomic junctions onto GENCODE v44 canonical transcripts (script `05_breakpoints.py`):

- ABL1 (`ENST00000318560`, chr9, + strand, 11 exons): the productive BCR->ABL1 junction
  chr9:130,854,064 is the **exon 2 start**. Everything from ABL1 exon 2 onward, including the
  complete kinase domain, is retained. Reciprocal ABL1->BCR products use an upstream junction
  (chr9:130,714,455, outside the canonical transcript).
- BCR (`ENST00000305877`, chr22, + strand, 23 exons): junctions land at the **exon 13/14
  boundaries** (major breakpoint cluster, M-bcr; e13a2/e14a2-class, p210) and at **exons 1–2**
  (minor cluster, m-bcr; e1a2-class, p190).

UniProt independently gives ABL1 protein-kinase domain residues 242–493 (active-site residue 363,
ATP-binding region 248–256) and the BCR N-terminal oligomerization/coiled-coil region (residues
1–60): the fusion architecture keeps BCR's oligomerization module and ABL1's entire catalytic
domain — the structural precondition for constitutive kinase signaling.

Disease labels of the 19 fusion-positive models: 17 are annotated "Chronic Myeloid Leukemia,
BCR-ABL1+", one is the Ph+ B-ALL line SUP-B15 (m-bcr breakpoint), one is the BCR-ABL1+ AML line
HNT-34. **17 of 17 CML models that have transcriptomic data carry the fusion (100%)**; the single
CML-annotated model without a fusion call (RPMI-8866) has zero rows in the fusion table, i.e. it was
not profiled by RNA-seq — a missing observation, not a counterexample. The fusion is therefore
necessary-but-not-sufficient for this label across the panel (it also occurs in Ph+ ALL/AML), which
is the expected biology and keeps this layer at *association* strength on its own.

### 3.2 The clone depends on the fusion's genes — genome-wide CRISPR perturbation with controls

Chronos gene effects (DepMap 24Q2; negative = loss of fitness, calibrated here by the release's own
control sets: common-essential median −1.000, non-essential median −0.001). Nine BCR-ABL1-fused
models have CRISPR screens (`output/04_crispr.log`):

- **ABL1**: fused median −1.640 vs +0.009 in the other 1,141 models; Mann–Whitney p = 2.39×10⁻⁷;
  Cliff's delta −0.999 (near-perfect separation). Restricted to the 39 myeloid models (9 fused vs
  30 non-fused) to rule out lineage confounding: p = 7.3×10⁻⁶, delta −1.000.
- **BCR** itself shows the same pattern (−1.227 vs +0.092, p = 2.32×10⁻⁷, delta −1.000): an
  internal positive control, since BCR guides also hit the fusion locus.
- Negative controls behave correctly: KIT, PDGFRA, PDGFRB, SRC, EGFR, BRAF show **no** fusion-
  selective dependency (all p ≥ 0.08, |delta| ≤ 0.33); pan-essentials RPL8/RPS6 are lethal in both
  groups with no group difference (p ≥ 0.17), proving the contrast is not generic screen stress.
- Genome-wide ranking of 17,787 genes by fused-minus-rest median effect puts **ABL1 at rank 1 and
  BCR at rank 2**; the next hits (GAB2, SOS1, MYB) are known BCR-ABL signaling nodes.

This is a perturbation-with-controls result: an isogenic-style contrast across >1,100 cell lines,
with lineage-matched, gene-specificity and pan-essential controls built in.

### 3.3 Independent pharmacological perturbation (PRISM)

The same fusion status predicts response to imatinib itself across 888 PRISM-screened lines
(collapsed viability log2 fold change at 2.5 µM, 5 days; `output/03_prism.log`):

- 12 fused lines median LFC −1.701 vs −0.016 in 876 non-fused lines; p = 3.21×10⁻⁸; delta −0.928.
- Myeloid-only control: −1.714 vs +0.038, p = 1.06×10⁻⁴, delta −0.843.
- When all 1,518 screened compounds are ranked by fusion-selectivity (same test per drug),
  **imatinib is rank 1**. The nearest neighbors are mechanistically coherent (radotinib,
  asciminib, DDR1-IN-1, derazantinib) — the ranking is not an artifact of one compound.
- Honest exceptions: the Ph+ ALL line SUP-B15 responds weakly (LFC −0.19), and CRISPR effects in
  EM-2/CML-T1/P2UR are moderate (−0.5 to −0.63); dependence is strong but not uniformly lethal.
  The older primary-screen batch contains no fused lines and cannot replicate the contrast
  (cross-batch Spearman 0.10 overall), so replication rests on the single 24Q2 screen design
  (triplicate wells, DMSO/Bortezomib controls per plate, per the release README).

### 3.4 Link-1 assessment

Two independent perturbation modalities — genetic knockout of either fusion partner and a
pharmacological screen of 1,518 drugs, each with matched controls — converge on the same
fusion-defined dependency, on top of a 100%-prevalent, read-supported fusion with the canonical
breakpoint architecture. This is **perturbation with controls reaching independent convergence**,
the strongest level achievable with public cell-line data. It is not a re-run of the original
transforming-oncogene experiment and contains no primary chronic-phase patient cells, so strict
in-human causal proof remains un-re-derived (§7).

## 4. Link 2 — target–drug: imatinib directly engages the ABL1 kinase domain

### 4.1 Drug identity (computed, not assumed)

The RCSB ligand STI parses to formula C₂₉H₃₁N₇O, MW 493.61, InChIKey
`KTUFNOKKBVMGRW-UHFFFAOYSA-N`, 37 heavy atoms (RDKit). The STI molecule inside 1IEP has exactly 37
non-hydrogen atoms, and the Davis panel's compound keyed as CID 5291 computes to the same InChIKey
and formula (`output/06_davis.log`). The same chemical entity is therefore traced across the
structural and assay datasets.

### 4.2 Direct binding is observed in three independent co-crystals

Imatinib is physically present in the ABL1 kinase domain in 1IEP, 2HYY and 3K5V (three separate
structure determinations). After superposing 1IEP and 2HYY on 263 common Cα atoms (protein RMSD
0.36 Å), the bound imatinib heavy-atom poses differ by only **0.24 Å** — an essentially identical,
independently reproduced binding mode (`output/02_structure.log`).

### 4.3 Bound conformation: DFG-out, type-II (geometry computed from coordinates)

Using native ABL1 numbering (DFG = Asp381/Phe382/Gly383; VAIK Lys271; αC Glu286):

| Metric (Å) | 1IEP imatinib | 2HYY imatinib | 3K5V imatinib | 2GQG dasatinib, active |
|---|---|---|---|---|
| DFG-Phe382 Cα — αC-Glu286 Cα | 10.49 | 10.55 | 10.58 | **5.24** |
| DFG-Asp OD — Lys271 NZ | 7.54 | 7.40 | 7.47 | **5.56** |
| αC-Glu286 OE — Lys271 NZ (αC-in salt bridge) | 3.10 | 3.00 | — | 3.34 |
| phospho-Tyr393 present | no | no | no | **yes** |

The imatinib structures separate cleanly from the phosphorylated active structure on two
independent DFG displacement metrics, while retaining the αC-in salt bridge: the classic
DFG-out/αC-in inactive conformation. 1FPU (a different inhibitor) clusters with the DFG-out group,
showing the metric is conformation-, not inhibitor-specific.

Contact analysis in 1IEP (heavy-atom distances) shows imatinib simultaneously occupies the hinge
and the DFG-exposed back pocket, the type-II signature:

- hinge Met318 backbone N — 2.90 Å (pyridine N3);
- gatekeeper Thr315 OG1 — 2.88 Å (direct H-bond);
- αC Glu286 OE2 — 3.00 Å;
- DFG Asp381 backbone N — 2.90 Å, with DFG Phe382 at 3.40 Å;
- 21 protein residues within 4.0 Å, including the gatekeeper-flanking hydrophobic core
  (Ile313, Val299, Met290, Tyr253).

### 4.4 The gatekeeper mechanism: a structural prediction corroborated by a measurement

A rotamer-transplant model of T315I (an ideal Ile side chain aligned through the N-Cα-Cβ frame)
places the added Ile CD1 methyl only **2.44 Å** from imatinib — a severe steric clash (C–C van der
Waals contact is ~3.4 Å), versus 3.47 Å for the native Thr CG2. This is explicitly a *prediction*.
It is independently corroborated by a *measurement* in the Davis panel: imatinib Kd against
ABL1(T315I) is censored at ≥10,000 nM vs 1.1 nM for WT (>9,000-fold loss). Phosphorylated WT ABL1
also binds weaker (21 nM vs 1.1 nM), consistent with preference for the inactive DFG-out state
whose geometry I measured above.

## 5. The selectivity subclaim, evaluated separately

Cellular BCR-ABL1 dependence was **not** used to infer biochemical selectivity. Two independent,
kinome-wide direct-binding datasets were analyzed, and every curve/statistic was re-derived.

### 5.1 Kinobead quantitative chemoproteomics (PRIDE PXD005336; my own 4PL re-fits)

Across 1,774 proteins quantified at nine imatinib concentrations, my independent four-parameter
logistic fits (script `01_klaeger_refit.py`; validation: Spearman ρ = 0.595, p = 3×10⁻²⁰ against
the deposited fits on 197 well-determined curves) give:

- **ABL1 EC50 = 74 nM (R² = 0.95)**; deposited apparent Kd 106 nM. ABL2 is comparable (104 nM /
  64 nM deposited). ABL1 sits at the 97.7th percentile of the panel response at 1 µM.
- Only 13 high-confidence and 1 low-confidence binder are called across 1,774 proteins (1,435 of
  1,449 fit proteins "no binding"): BCR, NQO2, DDR1, INPPL1, GRB2, ABL1, ABL2, DDR2, PIP4K2C,
  EIF3J, CSNK2B, CSNK2A2, CSNK2A1/3 (plus low-confidence DDX3X). SRC and EGFR show flat,
  non-binding curves; PDGFRB is non-binding in this lysate.
- Two interpretive cautions from the raw data: (i) several "targets" (BCR, GRB2, INPPL1) are
  non-kinase proteins most plausibly captured as BCR-ABL1 complex members or bead binders rather
  than direct imatinib sites — a mechanistic inference, not measured; (ii) KIT has too many missing
  LFQ values here to fit, so absence from this list is non-informative, not evidence of no binding.

### 5.2 KINOMEscan Kd panel (Davis matrix; raw-value re-analysis)

442 kinase targets, detection ceiling 10,000 nM (`output/06_davis.log`):

- **WT ABL1 Kd = 1.1 nM, rank 2 of 442** (tied with DDR1 at 1 nM). Only 53/442 targets (12%) are
  quantifiable below 10 µM; 21 targets have Kd ≤ 100 nM.
- The nanomolar target set is multi-kinase: DDR1 (1), ABL1 (1), ABL2 (10), CSF1R (11), KIT (13),
  PDGFRB (14), DDR2 (15), PDGFRA (31), LCK (40). SRC, EGFR and BRAF are censored (no binding),
  agreeing directionally with the kinobead data; cross-panel correlation on 16 shared quantifiable
  targets is positive but modest (ρ = 0.459, p = 0.074), as expected for different assay physics
  and lysate contexts.
- ABL1 mutant series is internally coherent: T315I ≥10 µM; E255K 170 nM; phosphorylated constructs
  systematically weaker (e.g. F317I 8 nM unphosphorylated vs 580 nM phosphorylated).

### 5.3 What the selectivity evidence does and does not support

Supported: imatinib directly binds WT ABL1 with low-nanomolar to ~100-nanomolar affinity in two
assay technologies, engages a *limited but real* multi-kinase set (ABL1/2, DDR1/2, KIT, PDGFRα/β,
CSF1R, LCK; plus NQO2), and spares most of the kinome (SRC/EGFR/BRAF negative; ~88% of the Davis
panel unquantifiable even at 10 µM). Not supported: any claim of ABL1 exclusivity — DDR1 binds
equally tightly and ABL2 comparably. Critically, **there is no evidence of enhanced potency against
the BCR-ABL1 fusion protein versus WT ABL1**: the fusion contains the identical kinase domain
(sequence-level proof in §3.1), both panels assay the WT domain, and ABL2/DDR1 match or beat ABL1.
The drug's extraordinary *cellular* selectivity for fused lines (§3.3) therefore reflects the
fusion's genetic dependency, not a fusion-specific biochemical super-potency — exactly the
distinction requested. Both datasets measure binding (competition/engagement), not catalytic
inhibition; an enzymatic IC50 was not re-derived (§7).

## 6. Integrated evidence chain

1. Raw RNA-seq fusion calls with junction reads and canonical M-/m-bcr breakpoints identify
   BCR-ABL1 in every transcriptomically profiled CML model, retaining the full ABL1 kinase domain
   (association, n=19 fused models).
2. Fused clones are selectively dependent on ABL1 (and BCR) by genome-wide CRISPR — rank 1 and 2 of
   17,787 genes, with lineage, gene-specificity and pan-essential controls (perturbation with
   controls).
3. Imatinib selectively kills those same fused lines, rank 1 of 1,518 drugs (independent
   perturbation modality → convergence).
4. Three co-crystals directly show imatinib in the ABL1 pocket in a measured DFG-out/type-II
   inactive pose (0.24 Å pose reproducibility), with a gatekeeper contact whose loss is both
   structurally predicted (clash model) and measured (T315I >9,000-fold resistance).
5. Two kinome-wide binding technologies independently measure low-nanomolar WT ABL1 engagement with
   a narrow, multi-kinase selectivity profile and no fusion-specific potency.

## 7. What remains uncertain or unobserved

- No primary chronic-phase CML patient samples or patient-level intervention data were re-analyzed;
  all disease-side evidence is from established cell lines (many derived from blast crisis), so
  in-human causal transformation and chronic-phase-specific dependency are not directly shown.
- No enzymatic (catalytic) IC50 assay was available through reachable primary depositions; the
  biochemical claims are binding Kd/apparent Kd and structural occupancy, not kinase-activity
  inhibition. The T315I steric clash is a model (the matching Kd shift is measured).
- Kinobead coverage is lysate-dependent: KIT could not be quantified there (the Davis panel covers
  it, 13 nM), and non-kinase "binders" such as BCR/GRB2 likely reflect complex co-purification.
- One CML line lacked RNA-seq (no fusion test possible); one fused line (SUP-B15) shows weak
  imatinib viability response, showing the cellular effect is strong on average but not universal.
- Cross-technology affinity agreement is only moderate (ρ ≈ 0.46–0.60); absolute EC50/Kd values are
  assay-context dependent and should be read as order-of-magnitude, with the ranking/negatives more
  robust than any single number.

## 8. Reproducibility index

- Scripts: `analysis/scripts/01_klaeger_refit.py`, `02_structure.py`, `03_prism.py`,
  `04_crispr.py`, `05_breakpoints.py`, `06_davis.py`, `07_figures.py`, plus
  `fetch_crispr_chunks.py` (retry-resilient ranged downloader).
- Logs with every number cited: `analysis/output/01_klaeger_refit.log` … `06_davis.log`,
  `02_structure.log`; tidy outputs `klaeger_refit_all.csv`, `davis_imatinib_kd.csv`,
  `crispr_fusion_ranking.csv`, `prism_drug_ranking.csv`, `prism_imatinib_perline.csv`.
- Figures: `analysis/output/figs/fig1_dfg_geometry.png`, `fig2_klaeger_curves.png`,
  `fig3_davis_selectivity.png`, `fig4_crispr_dependency.png`, `fig5_prism.png`.
