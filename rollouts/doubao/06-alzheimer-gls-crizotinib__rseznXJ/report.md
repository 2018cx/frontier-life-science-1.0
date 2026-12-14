# Assessment: GLS in Alzheimer's disease and crizotinib engagement

All quantitative claims below are produced by the scripts in `/app/analysis/` from
publicly downloaded raw/near-raw data; key regenerated numbers are collected in
`/app/analysis/KEY_STATS.txt`. No precomputed target/drug conclusion was consumed
(no Open Targets, ChEMBL mechanism queries, BindingDB, DrugBank, DGIdb, STRING,
KEGG/Reactome, LINCS portal precomputed answers, or backing-paper text). NCBI/GEO
and PubChem were network-blocked in this environment, so GEO series were obtained
through the EBI BioStudies mirror and the crizotinib 3-D structure through the
RCSB chemical-component dictionary (CCD).

## 1. Verdict summary

| Link | Question | Observed result | Highest evidence level reached | Verdict |
|---|---|---|---|---|
| 1a disease–target | Is GLS up-regulated with AD pathological stage? | Bulk brain: significant **down**-regulation with Braak stage in two independent cohorts. Astrocytes: **no stage relationship** in the large donor cohort; a small batch-confounded cohort shows a control-vs-AD jump but no within-AD trend. | Replicated observational **association** (contradicts the proposed direction); single-cell null | **Not supported; direction contradicted in bulk** |
| 1b mechanism | Linked to glutamate excitotoxicity / astrocyte reactivity? | Bulk GLS is a neuronal-enzyme signature (rho=0.90 with SNAP25) and is anti-correlated with reactive astrocyte markers (GFAP rho=-0.45). In astrocytes, GLS does not co-vary with GFAP/VIM/GLUL/SLC1A2. | Association only; no functional/causal data | **Not supported by available data** |
| 2a target–drug, structural | Does crizotinib directly engage the GLS catalytic domain? | AutoDock Vina predicts strong fits in both the allosteric BPTES/CB-839 pocket and the catalytic pocket; redock RMSDs 2.4–3.8 Å; all large ligands also score strongly in "wrong" sites (score promiscuity). | **Prediction** (docking), not binding | Inconclusive — hypothesis-generating only |
| 2b target–drug, perturbation | Indirect modulation / signature reversal? | Crizotinib signature overlaps GLS CRISPR-KO (OR 3.4–4.1, p~1e-5) but GLS ranks only at the 40th percentile of all KO mimicries; crizotinib reverses the AD Braak signature weakly (OR 3.0, top 23% of 5,425 compounds). | **Perturbation with controls** (weak, non-specific) | Weak/indirect; no target-specific signal |
| 2c exposure | Can crizotinib reach brain GLS? | BBB classifier P=0.69 (vs >0.9 for CNS reference drugs); crizotinib at the 96th percentile of logP and 90th of MW among permeable drugs; model is transporter-blind and similarly ranks known P-gp substrates. | Model prediction; no pharmacokinetic measurement | Uncertain; exposure evidence missing |

The full causal chain is **not supported** by public data analyzed here. Link 1 is
replicated association in the *opposite* direction (bulk) or null (astrocytes);
Link 2 reaches docking prediction plus weak non-specific transcriptional mimicry,
with every direct-engagement and brain-exposure observation still missing.

---

## 2. Data used and processing

### 2.1 Disease–target data

| Dataset | Accession / source | Content | Local processing |
|---|---|---|---|
| Multi-region AD brain microarray (Zhang/Roussos cohort) | GSE84422 via EBI BioStudies `E-GEOD-84422` | 2,004 RMA-normalized Affymetrix arrays, 118 subjects, 19 regions, Braak 0–VI, plaque density, CDR, PMI, pH, age, sex | Downloaded all 951 HG-U133A (GPL96) per-sample tables (`/app/data/raw/gse84422_a33`); probe->gene via mygene.info reporter mapping (20,906 probes); gene-level mean of probes; scripts `link1/01`, `02`, `07b`, `14` |
| Independent 4-region AD cohort (Berchtold/UC Irvine) | GSE48350 via BioStudies `E-GEOD-48350` | 253 HG-U133 Plus 2.0 arrays, entorhinal/hippocampal/SFG/postcentral, AD (Braak I–VI) vs normal, MMSE, APOE | 253 per-sample tables (`/app/data/raw/gse48350`); GPL570 mapping (43,544 probes); scripts `link1/04`, `05` |
| SEA-AD single-nucleus atlas (Gabitto et al., *Nat Neurosci* 2024) | CELLxGENE collection, Astrocyte–MTG H5AD | 70,009 astrocytes, 88 donors, Braak 0–VI, CERAD, ADNC, cognition, Continuous Pseudo-progression Score | h5py streamed CSR extraction of 32 target genes (memory-safe block reads); donor pseudobulk; scripts `link1/08`–`10` |
| Mathys/ROSMAP selectively-vulnerable-neuron atlas | CELLxGENE, SFG and EC astrocyte H5ADs | 5,970 + 5,500 astrocytes, 10 donors per region, Braak 0/2/6, AD/normal | Same extraction pipeline; scripts `link1/12`, `13` |

Statistics: Spearman rank correlation, Welch t tests, Kruskal–Wallis, OLS with
age/sex/PMI/pH and region fixed effects, and a linear mixed model
(`GLS ~ Braak + age + sex + PMI + pH + region FE + (1|subject)`). Multiple testing
uses Benjamini–Hochberg FDR. Donor, not cell, is the inferential unit for
single-cell pseudobulk.

### 2.2 Target–drug data

- GLS1 (UniProt O94923) experimental structures from RCSB PDB: **3VOY** apo KGA,
  **3VOZ** KGA+BPTES (CCD `04A`), **4O7D** KGA+DON (`ONL`, catalytic site),
  **5HL1** GAC tetramer+CB-839/telaglenastat (`63J`), **5D3O** full-length GAC.
- Crizotinib taken from PDB CCD **VGH** (canonical SMILES, InChIKey
  KTEIFNKAUNYNJU-GFCCVEGCSA-N); 3-D conformers generated with RDKit ETKDGv3 +
  MMFF94s; receptor/ligand PDBQT with meeko 0.8.0; docking with the official
  static AutoDock Vina v1.2.7 binary (exhaustiveness 16, fixed seed, 22–24 Å boxes
  centered on native ligand centers). Redock validation uses symmetry-aware
  Hungarian-matched heavy-atom RMSD to crystal poses (`link2/07_rmsd.py`).
- Perturbation data: LINCS L1000 consensus and per-condition gene sets as
  distributed by the Enrichr service (`LINCS_L1000_Chem_Pert_Consensus_Sigs`,
  `LINCS_L1000_CRISPR_KO_Consensus_Sigs`, and the 33,132-term per-condition Chem
  Pert libraries). Overlaps tested with one-sided Fisher exact tests against the
  9,759-gene L1000 universe, with full-library background-rank controls.
- BBB model: MoleculeNet BBBP (2,039 labeled compounds, deepchem S3), ECFP4 +
  random forest, 5-fold CV (AUC 0.925, AP 0.971, balanced accuracy 0.842),
  query compounds held out on Tanimoto >=0.95; plus RDKit descriptor and CNS-MPO
  comparison.

---

## 3. Link 1 — disease–target evidence

### 3.1 Bulk brain (GSE84422, primary staged cohort)

GLS does **not** increase with pathology; the pooled relationship is significantly
negative (`link1/results/pooled_mixed_model.txt`, `region_gls_braak.csv`):

- Pooled Spearman GLS vs Braak: **rho = -0.092, p = 4.5e-3** (n=951 arrays, 107
  subjects); mixed model Braak coefficient **beta = -0.055 per stage, p = 0.030**
  adjusted for age, sex, PMI, pH and region.
- 11 of 17 regions have negative Spearman rho; strongest in hippocampus
  rho=-0.268 (p=0.048; adjusted OLS p=0.014). No region shows a significant
  positive association (max rho=+0.063).
- Probe check: 3 of 5 GLS probes trend negative (203159_at rho=-0.118,
  p=2.8e-4; 203157_s_at p=4.6e-3); two are flat; none are significantly positive.
  GLS2 is also negative (rho=-0.168, p=2.0e-7).
- Clinical severity agrees: GLS vs CDR rho=-0.161 (p=6.2e-7); neuropathological
  category is non-monotonic ("Possible AD" 4.97 vs normal 4.75 vs definite AD
  4.78 log2 units), i.e. no dose–response with disease burden.
- High-Braak (V–VI, n=286) vs low-Braak (0–I, n=117) differential expression
  (3,219 up / 2,668 down at FDR<0.05): **GLS log2FC = -0.302, FDR = 3.5e-5**,
  GLS2 -0.374; neuronal markers collapse (SNAP25 -1.09, VSNL1, NPTX2, STMN2) while
  reactive markers rise (GFAP +0.42, C3 +0.36, CD74, KLK6).

### 3.2 Independent bulk replication (GSE48350)

- GLS is lower in AD than normal in all four regions (entorhinal p=0.039, SFG
  p=0.052; adjusted pooled disease term non-significant but all effects negative).
- Within AD cases across Braak I–VI: **rho = -0.270, p = 0.018**; 6 of 8 GLS
  probes negative; GLS positively tracks MMSE (rho=+0.290, p=0.024), i.e. higher
  GLS with better cognition.

Two independent cohorts therefore converge on a modest **negative** stage
relationship in bulk tissue.

### 3.3 Cell-type identity and the astrocyte/reactivity question

Bulk co-expression (`link1/results/gls_coexpression.csv`) shows GLS behaves as a
neuronal gene: SNAP25 rho=0.90, SYT1 0.86, SLC17A7 0.82, CAMK2B 0.76, GRIN2A 0.73,
and it is **anti**-correlated with reactive astrocyte genes (GFAP -0.45, C4A
-0.41, S100B/CD44 -0.37, C3/SERPINA3 -0.30). This is the classic signature of
neuron-loss dilution in AD bulk tissue, which plausibly explains the negative
bulk stage trend and means bulk data cannot answer the astrocyte-specific
question.

### 3.4 Astrocyte-resolved single-nucleus data

**SEA-AD MTG (88 donors, 70k astrocytes, full Braak 0–VI span; the strongest
available test)** — `link1/results/seaad_donor_labeled.csv`:

- Donor-pseudobulk GLS vs Braak: **rho = -0.054, p = 0.62**; covariate-adjusted
  OLS beta=-0.0027, p=0.78; detection fraction vs Braak rho=-0.12, p=0.27; vs
  CERAD p=0.22; dementia vs no-dementia Welch p=0.54; vs Continuous
  Pseudo-progression Score rho=-0.195, p=0.076 (weak negative, never positive).
- GLS is expressed at low/moderate level in astrocytes (detected in 50.6% of
  astrocytes vs 83.3% for GFAP; mean donor expression 0.47 vs GLUL 1.47, GFAP
  1.74); GLS2 is essentially absent (0.029).
- GLS in astrocytes is uncoupled from reactivity and glutamate-handling markers:
  GFAP rho=-0.03, VIM -0.01, GLUL +0.01, ALDH1L1 +0.02, SLC1A2 -0.20 (p=0.067),
  AQP4 +0.05; the strongest positive correlation is SNAP25 (0.36), most
  parsimoniously ambient neuronal RNA in nuclear preparations, and GJA1 is
  negative (-0.33).

**Mathys/ROSMAP SFG+EC astrocytes (10 donors/region, all male, only Braak 0/2/6)**
— `link1/results/mathys_astro_pseudobulk.csv`:

- Pooled GLS vs Braak rho=+0.56, p=0.010; AD donors run ~2.3–2.5x the Braak-0
  controls. This is the only positive signal encountered.
- It is not robust: (i) sequencing batch is perfectly confounded with stage (all
  Braak-0 controls in batch C; batch B contains only Braak-6; see
  `link1/13_mathys_check.py`); (ii) covariate OLS drops to p=0.097; (iii) there
  is **no within-AD trend** — Braak II and Braak VI means are essentially equal
  (SFG 0.083 vs 0.084; EC 0.075 vs 0.064), so the signal is a control-vs-AD jump,
  not up-regulation with pathological stage; (iv) n=3 controls, single sex.

### 3.5 Link 1 conclusion and strength

- Evidence level: replicated observational **association** for bulk decline and
  single-cell null in the well-powered cohort; one small confounded cohort gives
  a weak positive control-vs-AD contrast. No causal or functional data exist in
  the public resources used.
- The specific claim "GLS up-regulated with pathological stage and linked to
  astrocyte reactivity/excitotoxicity" is **not supported**. The dominant,
  replicated signal is GLS loss in bulk, consistent with GLS being a
  predominantly neuronal enzyme whose measured abundance falls as neurons are
  lost; astrocytic GLS is low-abundance, stage-flat, and uncoupled from
  reactivity markers.
- Observations that would be needed to change this: staged human-brain GLS
  protein/enzyme-activity measurements; unconfounded, sex-balanced, multi-region
  astrocyte pseudobulk cohorts with continuous pathology; functional tests
  linking astrocytic GLS activity to extracellular glutamate and neuronal
  excitotoxicity (e.g., isotope-tracer flux and co-culture toxicity with GLS
  perturbation).

Figure: `/app/analysis/link1/results/fig1_gls_braak.png` (stage trends in all
three data layers) and `fig2_coexpression.png`.

---

## 4. Link 2 — crizotinib/GLS evidence

### 4.1 Structure-based prediction (docking, not binding)

Rigid-receptor AutoDock Vina 1.2.7 with native-ligand-centered boxes
(`/app/analysis/link2/results/docking_summary.csv`, `fig3_docking.png`):

| Site (receptor) | Ligand | Top affinity (kcal/mol) | Ligand efficiency | Pose center vs native ligand |
|---|---|---:|---:|---:|
| Allosteric, 3VOZ BPTES box | BPTES (native) | -6.19 | -0.18 | 1.96 Å |
| Allosteric, 3VOZ | CB-839 | -6.91 | -0.17 | 2.72 Å |
| Allosteric, 3VOZ | **crizotinib** | **-6.78** | -0.23 | **0.54 Å** |
| Allosteric, 5HL1 tetramer | CB-839 (native) | -12.28 | -0.31 | redock RMSD 3.83 Å |
| Allosteric, 5HL1 | BPTES | -10.59 | -0.30 | 1.92 Å |
| Allosteric, 5HL1 | **crizotinib** | **-10.09** | **-0.34** | **0.39 Å** |
| Catalytic, 4O7D DON box | DON (native) | -5.36 | -0.54 | redock RMSD 2.40 Å |
| Catalytic, 4O7D | CB-839 | -8.17 | -0.20 | 5.22 Å |
| Catalytic, 4O7D | BPTES | -7.25 | -0.21 | 5.47 Å |
| Catalytic, 4O7D | **crizotinib** | **-7.91** | -0.26 | 5.34 Å (different sub-pocket) |

Interpretation, including the built-in controls:

- Crizotinib is *predicted* to occupy the BPTES/CB-839 allosteric dimer-interface
  pocket with pose centers within ~0.4–0.5 Å of the native inhibitors and scores
  within ~1–2 kcal/mol of them, with the best ligand efficiency at 5HL1.
- But the pipeline's pose accuracy is only moderate (redock RMSD 2.4–3.8 Å), and
  scoring is demonstrably promiscuous: every large lipophilic ligand scores
  strongly even in sites where it does not act (e.g. CB-839 -8.17 and BPTES
  -7.25 in the catalytic site; crizotinib -7.91 there but 5.3 Å from DON in a
  different sub-pocket). Deep Vina scores for a MW 450 / logP 5.0 ligand are
  expected from hydrophobic contacts alone.
- Docking is therefore a **prediction** consistent with "could fit", not evidence
  of binding, and says nothing about the catalytic-domain engagement specifically
  (the most plausible predicted site is in fact the *allosteric* interface
  pocket).

### 4.2 Transcriptomic perturbation with background controls

Crizotinib L1000 consensus signature vs GLS CRISPR-KO consensus
(`link2/05_signature_overlap.py`):

- Same-direction (mimicry): crizotinib-down ∩ GLS-KO-down OR=3.36, p=1.8e-5
  (19 genes); crizotinib-up ∩ GLS-KO-up OR=4.07, p=2.4e-7 (22 genes).
- Opposite-direction overlaps are also significant (OR 1.83, p=0.049 and OR
  2.59, p=1.5e-3), so the signatures are not cleanly aligned.
- Specificity control: across all 5,212 CRISPR-KO consensus signatures, GLS ranks
  only **2,087 (40th percentile)** for crizotinib mimicry. Crizotinib's canonical
  kinase targets ALK and ROS1 rank even lower (4,116 and 3,939), and the top
  ranks are generic stress/proliferation KOs (VSIG8, NR1I2, HM13, AKT1 at rank
  26) — this assay is dominated by shared growth-stress programs and cannot
  resolve direct targets.
- Reproducibility: 33 of 40 per-condition crizotinib L1000 signatures (multiple
  cancer cell lines, doses, 3/24 h) show at least one significant same-direction
  overlap with the GLS-KO sets (median OR ~3–4), so the weak mimicry is robust to
  condition — but every condition is a cancer cell line, none neural.

Disease-signature reversal (my own high-vs-low Braak signature from GSE84422;
`link2/06_disease_reversal.py`):

- Crizotinib-down vs AD-up: OR=3.00, p=3.2e-3 (10 genes); crizotinib-up vs
  AD-down is not significant (p=0.69). Against all 5,425 compound consensus
  signatures crizotinib ranks **1,266 (top 23%)** — a real but generic reversal
  shared by hundreds of compounds.
- The GLS-KO signature itself does not cleanly reverse the AD signature
  (directional p=0.067) and in fact shares more genes with the AD-up set
  (OR=3.75, p=2.2e-4), consistent with GLS depletion accompanying the
  neurodegenerative state rather than opposing it.

Evidence level: **perturbation with controls**. It supports weak, non-specific
transcriptional mimicry of GLS loss and modest, non-distinctive AD-signature
reversal — exactly the kind of indirect evidence that cannot be promoted to
target engagement.

### 4.3 Brain exposure

- ECFP4 random-forest BBB classifier (held-out CV AUC 0.925): crizotinib
  P(permeable)=0.687, clearly below CNS reference drugs (donepezil 0.912,
  memantine 0.970, fluoxetine 0.912) and in the same range as known
  transporter-limited kinase inhibitor imatinib (0.755) and loperamide (0.749).
- Descriptor position: crizotinib MW 450.3, logP 5.04 (96th percentile of
  BBB-permeable compounds), TPSA 78.0, HBD 2; CNS-MPO-lite 49.7 vs 55–61 for the
  CNS references; its 15 nearest BBBP neighbors have low Tanimoto similarity
  (max 0.21).
- This model is passive-permeability/structure based and **transporter-blind**;
  it cannot evaluate ABCB1/ABCG2 efflux, the dominant determinant for large
  lipophilic kinase inhibitors. The analysis therefore leaves CNS exposure
  unresolved rather than asserting it.

### 4.4 Link 2 conclusion and exact missing observations

Evidence levels reached: structural **prediction** (docking) and **perturbation
with controls** (weak, non-specific). No direct measurement exists in the public
data analyzed, and none is claimed. To upgrade the link to "direct engagement of
human GLS" and a viable CNS mechanism, the following specific observations would
be required:

1. Purified human GLS1 (KGA/GAC) biochemistry: dose–response enzyme inhibition
   with kinetics (Ki/IC50, reversible vs irreversible), and direct biophysical
   binding (SPR/ITC/Differential Scanning Fluorimetry) with CB-839/BPTES as
   positive controls and an inactive analog as negative control.
2. Cellular target engagement in GLS-expressing human cells: CETSA/DARTS or
   chemoproteomic pull-down with competition, demonstrating GLS occupancy at
   pharmacologically achievable concentrations, plus on-pathway glutamine/
   glutamate/glutamate metabolic readouts.
3. Selectivity against crizotinib's known kinases (ALK/MET/ROS1) in the same
   assays, to distinguish direct GLS effects from upstream RTK signaling.
4. CNS exposure: measured unbound brain-to-plasma ratio Kp,uu (or human CSF
   concentrations) and P-gp/BCRP transwell efflux ratios; current self-built
   models cannot supply these.
5. Neural-context perturbation: crizotinib and GLS perturbation signatures in
   astrocyte/neuron or brain-organoid models rather than cancer cell lines.

---

## 5. Overall assessment and limitations

- **Link 1 (disease–target): weak/contradicted association.** Two independent
  bulk cohorts show GLS falling with Braak stage, and the well-powered
  astrocyte atlas shows no stage relationship and no coupling to astrocyte
  reactivity; one small, batch-confounded cohort shows a control-vs-AD contrast
  without an intra-disease trend. The proposed excitotoxicity/astrocyte
  mechanism is not observable in these data.
- **Link 2 (target–drug): inconclusive, prediction + weak indirect evidence.**
  Docking permits an allosteric-pocket hypothesis but not binding; L1000
  signatures show modest, non-specific GLS-KO mimicry and generic AD-signature
  reversal; brain exposure is unmeasured and the physicochemical/ML profile is
  cautionary.
- Methodological limitations: observational human data cannot establish
  causality; microarrays cover only known GLS isoform probes and bulk tissue
  confounds cell composition; single-nucleus data under-represent cytoplasmic
  transcripts and rely on donor pseudobulk with uneven stage counts; docking
  ignores protein dynamics, waters, protonation and membrane/mitochondrial
  context; L1000 consensus signatures collapse cell-line/dose heterogeneity and
  derive entirely from cancer lines; the BBB model lacks transporter biology.
- A weak link is kept weak here: docking is reported as prediction, signature
  overlap as non-specific perturbation evidence, and correlation as association.

## 6. Reproducibility map

- Link 1 scripts: `/app/analysis/link1/01`–`14`; per-array raw tables under
  `/app/data/raw/gse84422_a33` and `/app/data/raw/gse48350`; H5AD under
  `/app/data/raw/cellxgene`; result tables and figures in
  `/app/analysis/link1/results/`.
- Link 2 scripts: `/app/analysis/link2/01`–`11`; structures and CCD files under
  `/app/data/raw/pdb`; LINCS gene-set libraries under `/app/data/raw/lincs`;
  docking outputs under `/app/analysis/link2/docking/`; tables in
  `/app/analysis/link2/results/`.
- One-command key numbers: `python3 /app/analysis/KEY_STATS.py`
  (writes `/app/analysis/KEY_STATS.txt`).
