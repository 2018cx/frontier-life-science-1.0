# Rebuilding the AAK1 – SARS-CoV-2 – baricitinib evidence chain from raw public data

All numbers below are produced by commands run in this workspace; scripts are in
`/app/analysis/scripts/`, raw downloads in `/app/analysis/data/`, machine-readable
outputs in `/app/analysis/results/`, figures in `/app/analysis/figures/`.
No precomputed target/drug conclusion source (Open Targets, ChEMBL, BindingDB,
DrugBank, DGIdb, STRING, KEGG/Reactome, literature abstracts, etc.) was used.

Evidence-strength vocabulary used: **association** (co-variation), **prediction**
(computed model, no measurement), **perturbation with controls** (gene-level
screens with matched controls), **direct measurement** (biophysical/structural
observation of the actual pair), **independent convergence** (same answer from
unrelated data/methods).

---

## 1. Data and processing

### 1.1 Disease-target data
- **GEO GSE147507** (Blanco-Melo et al. design, raw integer read counts,
  `GSE147507_RawReadCounts_Human.tsv.gz`, 21,797 genes): six replicated
  SARS-CoV-2 vs mock contrasts (NHBE, A549 x2, A549-ACE2 x2, Calu-3, n=3 each)
  plus one technical-replicate COVID-19 lung autopsy pair. I recomputed
  CPM -> log2(CPM+0.5), Welch t-tests and Benjamini-Hochberg FDR myself
  (`scripts/de_gse147507.py`).
- **GEO GSE175666**: a meta-study that reprocessed **12 independent genome-wide
  SARS-CoV-2 CRISPR screens** (10 knockout, 2 CRISPRa; Brunello/GeCKOv2/C.sabeus
  libraries; VeroE6, A549-ACE2, Calu-3, Huh-7/-7.5/-7.5.1, Caco-2-ACE2) through
  one pipeline yielding gene-level residual z-scores and ranks. I parsed every
  per-screen workbook (`scripts/crispr_meta.py`).
- **GEO GSE197962** raw sgRNA counts (Brunello, 77,441 guides, Calu-3, WT/Alpha/
  Beta vs uninfected and plasmid-input controls): my own screen analysis —
  CPM normalization, per-guide log2FC, gene means, MAD-based z, empirical ranks
  (`scripts/crispr_raw_gse197962.py`). This is independent reprocessing of raw
  perturbation data, not a downloaded score.
- **GEO GSE157103** patient blood (100 RNA-seq samples: 74 COVID, 26 non-COVID;
  ICU/ventilation metadata from the series matrix): Mann-Whitney tests with BH
  FDR (`scripts/gse157103.py`).
- **GTEx v8** median gene TPM across 54 tissues (public GCT).
- **UniProt** Q2M2I8 (AAK1), Q9NSY1 (BMP2K/BIKE), O14976 (GAK), O75716 (STK16),
  O60674 (JAK2): sequences, kinase-domain coordinates, curated function.

### 1.2 Target-drug data
- **PubChem** baricitinib (CID 44205240) and dexamethasone (CID 5743): 3D SDFs.
- **RCSB PDB** (metadata via search/GraphQL, coordinates from files.rcsb.org):
  six human AAK1 kinase-domain co-crystal structures — 4WSQ (K-252A, 1.95 A),
  5L4Q (LKB1/AAK1 dual inhibitor, 1.97 A), 5TE0 (nintedanib, 1.90 A), 8GMC,
  8GMD, 9QB5 — plus **4W9X = BMP2K/BIKE co-crystallized with baricitinib**
  (2.14 A) and **6VN8 = JAK2 JH1 with baricitinib** (1.90 A). Chemical
  component CIFs (KSA, LKB, XIN, YFV, ZRR, F7I, 3JW) were parsed into RDKit
  molecules with atom names and ideal coordinates (`scripts/struct_prep.py`).
- **Docking engine**: AutoDock Vina 1.2.7 (conda-forge aarch64 binary run against
  extracted Boost 1.88 libraries; `bin/vina.sh`). Receptors (chain A, waters/
  ligands removed, Gasteiger charges) and ligands (explicit H) were prepared with
  Meeko 0.8. ATP-site boxes (22 A cube) centered on each native ligand centroid.
  **78 docking runs**: 8 receptors x 3 ligands (native, baricitinib,
  dexamethasone) x 3 fixed seeds, exhaustiveness 10, plus 6 PubChem-conformer
  runs. All logs/poses are under `results/dock/`.

---

## 2. Link 1 — Is AAK1 a host dependency / functional target in SARS-CoV-2 infection?

### 2.1 Mechanistic plausibility (background, not SARS-CoV-2 evidence)
UniProt Q2M2I8 (my parsed annotation, `data/uniprot_aak1.json`): AAK1
phosphorylates the AP2M1/mu2 subunit of AP-2 and **regulates clathrin-mediated
endocytosis**; its microbial-infection annotation states it participates in
**hepatitis C virus entry and Ebola and Dengue life cycles** through this
mechanism. Kinase domain residues 46-315, catalytic Asp176, clathrin-binding
domain 823-960. GTEx shows AAK1 is expressed in lung at **median 7.59 TPM**
(81st percentile vs all lung genes; 87th percentile of its own tissue range;
`results/gtex_keygenes.tsv`). AAK1-ACE2 co-expression across 54 GTEx tissues is
weak and non-significant (Spearman rho = -0.24, p = 0.077).

### 2.2 Transcriptomic association — essentially null
GSE147507, AAK1 in the six replicated SARS-CoV-2 vs mock contrasts
(`results/gse147507_keygenes.tsv`):

| contrast | log2FC | raw p | BH FDR |
---|---:|---:|---:
NHBE (S1) | -0.340 | 0.074 | 0.607
A549 (S2) | -0.187 | 0.097 | 0.675
A549 (S5) | +0.251 | 0.211 | 0.324
A549-ACE2 (S6) | -0.017 | 0.896 | 0.940
Calu-3 (S7) | +0.784 | 0.016 | 0.073
A549-ACE2 (S16) | +0.398 | 0.035 | 0.083

No contrast reaches FDR < 0.05, |log2FC| never exceeds 0.79, and direction is
inconsistent (2 down, 4 up). The same pipeline detects the expected biology:
IFNB1 +8.4 log2 and CXCL10 +5.7 in Calu-3, and ACE2 overexpression models show
~29k-52k CPM. The single COVID-19 autopsy lung pair shows AAK1 -4.7 log2, but it
is one patient in technical replicate with transcriptome-wide composition
shifts (e.g., GAK -7.6, TMPRSS2 -5.1 while ACTB +2.4), so it supports no
gene-specific inference.

Independent patient-blood replication (GSE157103, `results/GSE157103_*.tsv`):
COVID vs non-COVID AAK1 +0.24 log2, p = 0.030 but **FDR = 0.078** (58th
percentile by effect size). ICU vs non-ICU within COVID: -0.50 log2,
FDR = 4.1e-5 — but 9,589 of ~19k genes are FDR-significant in that comparison,
i.e., the signal is dominated by leukocyte composition/inflammation, not AAK1
biology. **Strength: association; weak and inconsistent.**

### 2.3 Perturbation evidence with controls — AAK1 is null in every screen
12 genome-wide screens, gene-level residual z-scores
(`results/crispr_meta_lookup.tsv`; positive z in KO = proviral dependency):

- **AAK1: z from -1.09 to +0.64 across 12 screens; never |z| > 2**; median rank
  percentile 59 (best 16th). The same tables give ACE2 z up to +21.9 (rank 1),
  CTSL +13.0, NPC1 +11.3, VPS35/SNX27 up to +11.2 — the screens demonstrably
  recover known entry/trafficking dependencies, and the two CRISPRa screens
  flag ACE2 at z = -10.2/-5.9 as expected.
- The whole NAK family behaves like AAK1: GAK (-1.59..+0.15), BMP2K
  (-1.50..+1.48), STK16 (-0.81..+1.47) — no screen identifies a NAK kinase as a
  strong single-gene dependency.

My independent reanalysis of raw GSE197962 counts (`results/gse197962_aak1.tsv`,
six analyses over WT/Alpha/Beta x two control choices): AAK1 z between -0.54
and +1.07, rank percentiles 14-70. The self-validation of this pipeline is that
**ACE2 is the #1 or top-5 hit in all six analyses** (z 2.74-3.89). The
endocytosis adaptor AP2M1 — AAK1's direct substrate — is modestly enriched only
in the WT arm (z = +2.25, rank 177) and is inconsistent across variants.

**Interpretation.** Public perturbation data do not support AAK1 as a
non-redundant host dependency for SARS-CoV-2 in the tested cell models. The data
cannot exclude (i) functional redundancy among NAK-family/endocytic kinases,
(ii) effects specific to primary polarized lung cells or in vivo tissue, or
(iii) kinase-independent scaffolding roles. **Strength: perturbation with
matched controls, independently reproduced from raw counts — but negative.**

### 2.4 Link-1 verdict and what is missing
- Supported: target-tissue expression and a credible mechanistic route
  (AAK1 -> AP2M1 phosphorylation -> clathrin-mediated endocytosis, with
  precedent in other viruses).
- Not supported from public data: SARS-CoV-2-specific regulation of AAK1
  (transcriptomics null) or AAK1 dependency (12 screens null + own raw
  reanalysis null).
- Missing observations that would upgrade the link: (1) AAK1 knockdown/knockout
  reducing SARS-CoV-2 entry or titer with non-targeting controls **and**
  wild-type rescue (catalytic-dead rescue to test kinase dependence);
  (2) measurement of AAK1 activity change on infection, e.g., AP2M1
  phospho-Thr156; (3) combinatorial AAK1/GAK/BMP2K perturbation to test
  redundancy; (4) primary airway/organoid or in vivo perturbation.

---

## 3. Link 2 — Does baricitinib engage the human AAK1 kinase domain?

### 3.1 Chemical identity (verified, not assumed)
The PDB chemical component 3JW ("Baricitinib") parsed from RCSB CIF and the
PubChem baricitinib 3D record give the **identical InChIKey
XUZMWHLSFXCVMG-UHFFFAOYSA-N** (formula C16H17N7O2S, MW 371.4;
`scripts/struct_prep.py` output). All baricitinib docking therefore uses the
same molecule in the co-crystal structures and in PubChem.

### 3.2 Direct structural evidence exists for the paralog, not for AAK1
There is **no AAK1-baricitinib co-crystal or AAK1 biophysical assay in the
public structural archive** I searched; the six AAK1 structures contain other
inhibitors. Baricitinib is directly observed bound to **BMP2K/BIKE (4W9X)**,
the closest AAK1 paralog — kinase-domain sequence identity **80.8%**
(266 aligned columns; GAK 41.6%, STK16 22.8%, JAK2 JH1 7.4% global / 10.3%
local; `results/kd_identity.tsv`) — and to JAK2 JH1 (6VN8, 6WTO). Mapping the
19 BIKE residues within 4 A of baricitinib in 4W9X onto AAK1 by alignment
(`results/bike_baricitinib_contacts_to_aak1.tsv`): **15 identical, 3 similar,
1 different**. The hinge H-bond residues are fully conserved
(BIKE Cys133 -> AAK1 Cys129; Gln137 -> Gln133; Glu184 -> Glu180;
Asp198 -> Asp194). HRD/DFG motif positions align correctly, so the low JAK2
identity reflects true kinase-group divergence rather than misalignment.

### 3.3 Controlled docking into six AAK1 ATP sites — a prediction, not a measurement
Controls first (`results/redock_ensemble_rmsd.tsv`, `results/dock_summary.tsv`):
- Native-ligand redocking reproduces crystal poses top-ranked for K-252A
  (**0.88 A**, all 3 seeds) and LKB (**0.80-0.82 A**); native-like poses
  (best of 10 modes) within 2.4 A exist for every receptor, including the
  flexible nintedanib (1.68 A) and the newer structures (0.73-1.25 A), although
  Vina fails to rank them first in 3/8 systems — an explicit scoring
  limitation I carry into the interpretation.
- Baricitinib redocking into its own BIKE and JAK2 co-crystals gives top-1 RMSD
  3.91 A (best mode 2.12 A) and 2.79 A (best 2.39 A): the binding site is
  sampled correctly but pose ranking for this flexible sulfonamide-containing
  ligand is only moderate.

Baricitinib in the six AAK1 structures (3 seeds each;
`results/score_matrix.tsv`, `results/baricitinib_contacts.tsv`):

| AAK1 structure | mean Vina affinity (kcal/mol) | SD | 4 A contacts | H-bonds |
---|---:|---:|---:|---:
4WSQ | -8.17 | 0.04 | 15 | 4 (incl. Cys129)
5L4Q | -7.60 | 0.27 | 15 | 6
5TE0 | -7.45 | 0.12 | 15 | 7 (incl. Cys129)
8GMC | -7.49 | 0.28 | 13 | 5 (incl. Cys129)
8GMD | -7.52 | 0.26 | 12 | 7 (incl. Cys129)
9QB5 | -7.64 | 0.02 | 10 | 6

The score is tightly clustered (-7.45 to -8.17), matches baricitinib's own
scores where binding is crystallographically real (BIKE -7.57, JAK2 -8.25), and
sits in the range of the native AAK1 co-crystal ligands (-7.05 to -11.90).
Docked baricitinib occupies the same pocket location as the native ligands
(centroid distance 0.69-5.29 A; 8-15 shared contact residues;
`results/pose_overlap.tsv`), makes a hinge-backbone H-bond to **Cys129 in 4/6
AAK1 structures** and to **Asp194 in 5/6** — the same conserved hinge/DFG-adjacent
network seen in the BIKE co-crystal. An independent PubChem 3D conformer gives
the same result (-7.93 in 4WSQ; -8.38 in BIKE).

Negative control and its honest message: dexamethasone (a steroid with no
kinase hinge-binding motif) also scores favorably in AAK1 (-7.12 to -7.61),
so **Vina score magnitude alone cannot establish specific binding**.
Differences are qualitative: dexamethasone reaches the Cys129 hinge H-bond in
only 1/6 AAK1 structures (baricitinib 4/6), makes no hinge contact in 3/8
receptors, and in the BIKE structure (where baricitinib truly binds) it is
1.3 kcal/mol weaker (-6.29 vs -7.57) with no hinge contact.

### 3.4 Link-2 verdict and what is missing
- What the public data support: **a strong, internally controlled prediction
  that baricitinib can occupy the AAK1 ATP site with a canonical type-I hinge
  binding mode**, converging with (a) direct crystallographic binding to the
  80.8%-identical paralog BIKE and (b) near-identical contact-residue
  conservation. This is prediction plus independent convergence, not direct
  measurement on AAK1.
- What stays weak: one engine/scoring function, no explicit waters or
  membrane/protonation ensembles, imperfect baricitinib redock ranking, and a
  negative control showing score overlap. Docking does not measure affinity or
  prove engagement.
- Missing observations that would establish direct engagement: (1) an
  AAK1-baricitinib co-crystal or high-quality cryo-EM pose; (2) purified-enzyme
  AAK1 IC50/Ki with inhibitor titration and controls; (3) biophysical Kd
  (ITC/SPR); (4) cellular target engagement (NanoBRET probe displacement or
  CETSA) at clinically relevant exposure; (5) AAK1-specific cellular
  pharmacodynamic readout (AP2M1 Thr156 phosphorylation) with JAK-inhibitor
  controls to separate AAK1 from JAK effects.

---

## 4. Overall chain assessment

1. **AAK1 in SARS-CoV-2 infection — weak.** Expression and endocytosis biology
   make AAK1 a plausible host factor, and other viruses use it for entry, but
   my reanalysis of public transcriptomics shows no robust regulation and 12
   genome-wide CRISPR screens (plus an independent raw-count reanalysis) place
   AAK1 squarely in the null distribution while recovering ACE2/CTSL/NPC1.
   The dependency half of the published chain is an unproven mechanistic
   hypothesis in the public record, not an observed causal effect.
2. **Baricitinib -> AAK1 kinase domain — plausible prediction, one step removed
   from direct proof.** Baricitinib is directly shown to bind the 80.8%-identical
   NAK paralog BMP2K/BIKE; my controlled docking predicts an equivalent AAK1
   ATP-site pose with conserved hinge contacts, but no direct AAK1 binding
   measurement exists in the public data used here, and score-overlap with a
   negative control cautions against treating docking as binding.

A weak link stays weak: the strongest defensible summary is **mechanistically
grounded, independently converging *prediction* of baricitinib-AAK1 engagement,
resting on a disease-target link that public perturbation data do not
currently support at single-gene resolution**. The decisive experiments
(AAK1-specific antiviral perturbation with rescue; AAK1 enzymatic/cellular
engagement assays; an AAK1-baricitinib structure) are precisely the
observations absent from the public archives analyzed here.

## 5. Reproducibility index
- DE: `results/DE_S*.tsv`, `results/gse147507_keygenes.tsv`, `figures/fig1_aak1_de.png`
- CRISPR: `results/crispr_meta_lookup.tsv`, `results/gse197962_*.tsv`,
  `results/gse197962_aak1.tsv`, `figures/fig2_crispr_z.png`
- Patient blood: `results/GSE157103_*.tsv`; GTEx: `results/gtex_keygenes.tsv`
- Sequences/alignment: `data/*.fasta`, `results/kd_identity.tsv`,
  `results/bike_baricitinib_contacts_to_aak1.tsv`,
  `results/jak2_baricitinib_contacts_to_aak1.tsv`
- Docking: `results/dock/all_runs.tsv` (78 runs), `results/dock_summary.tsv`,
  `results/score_matrix.tsv`, `results/redock_ensemble_rmsd.tsv`,
  `results/baricitinib_contacts.tsv`, `results/dexamethasone_contacts.tsv`,
  `results/pose_overlap.tsv`, `figures/fig3_docking_scores.png`,
  `figures/fig4_redock_rmsd.png`
