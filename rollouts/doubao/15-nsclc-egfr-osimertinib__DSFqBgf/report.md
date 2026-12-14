# Evidence rebuild: EGFR-mutant lung adenocarcinoma dependency and osimertinib engagement

All numbers below were produced by commands run in this environment from primary data
downloaded from public archives; scripts and machine-readable outputs live under
`/app/analysis/` (scripts at repo root of that folder, raw data in `data/`, derived
outputs in `out/`). No curated "conclusion" database (Open Targets, ChEMBL activity
records, BindingDB, DrugBank, DGIdb, KEGG/Reactome, STRING, cBioPortal, PubMed, etc.)
was used. Where a source file itself carries a curated label column (e.g. a GDSC
"target" column), it was not used as evidence; only identifiers, structures, raw
measurements and raw calls were used.

---

## 1. Data and processing

| Layer | Primary source (file) | What it contains |
|---|---|---|
| Models / tissue / QC flags | Sanger Cell Model Passports, `model_list_latest.csv.gz` | 293 lung models; CRISPR / mutation / drug availability flags |
| Somatic mutations | CMP, `mutations_all_latest.csv.gz` | 14,370,318 variant rows with protein change, VAF, source (WES/WGS/TGS) |
| CRISPR dependency | CMP, `Project_Score2_..._Sanger_v2_Broad_21Q2_...zip` | 1,107 QC-passing screen profiles (757 Broad/DepMap-21Q2, 350 Sanger), 17,645 genes; fold change, Bayes factors, binary essentiality |
| Drug response | CMP/GDSC, `GDSC2_fitted_dose_response_27Oct23.xlsx` | 242,036 curves; osimertinib (DRUG_ID 1919) in 957 lines |
| Compound identity | CMP `screened_compounds_rel_8.5_inchi.csv`; RCSB wwPDB CCD `YY3.cif`, `Q6K.cif` | InChIKey, formula, SMILES |
| Structures | RCSB PDB mmCIF: `4ZAU, 6JXT, 6JWL, 6JX0, 6JX4, 7K1H, 6LUD, 9BY4, 7LGS` | atomic coordinates, sequence-difference records |
| Reference biology | UniProt `P00533.fasta/.gff`; Ensembl REST (ENST00000275493, VEP); gnomAD v4 API; GDC API (TCGA-LUAD 585, TCGA-LUSC 504) | sequence, exon coordinates, consequence annotation, germline frequency, patient recurrence |

Processing scripts: `dependency_analysis.py`, `osimertinib_response.py`,
`structural_analysis.py`, `structural_table.py`; outputs in `/app/analysis/out/`.

Variant identity was established independently four ways before any phenotype work:
- UniProt FASTA (`P00533`, 1,210 aa): direct extraction gives residues 746-750 = **ELREA**,
  790 = T, 797 = C, 858 = L.
- Ensembl ENST00000275493 (EGFR-201): exon ENSE00001756460 (chr7:55,174,722-55,174,820)
  contains the exon-19 hotspot; exon ENSE00001681524 (55,191,719-55,191,874) contains L858.
- Ensembl VEP: `7:55191822 T>G` -> codon cTg/cGg, **L->R missense**; the 15-bp deletion
  `7:55174771-55174785` -> **in-frame deletion of ELREA (p.E746_A750del)**, not frameshift.
- gnomAD v4 (GRCh38): the L858R position has **zero** variant alleles in ~152k genome
  chromosomes; T790M is ultra-rare (exome AF 6e-6, 9/1.46M); the canonical 15-bp exon-19
  deletion is absent (only AF~1e-6 private nearby variants). A neighboring 1-kb control
  window holds 476 variants, proving the empty driver loci are biological, not API artifacts.
  These are therefore somatic driver events purged from the germline, not standing variation.

Disease recurrence (GDC raw SSM aggregation, counts of distinct cases I computed):
TCGA-LUAD (n=585): any EGFR mutation 13.3%; L858R 22 cases (3.8%); exon-19 deletions
27 (4.6%); either activating mutation **49/585 = 8.4%**. TCGA-LUSC (n=504): either
activating mutation 2/504 = **0.4%** (~21-fold LUAD enrichment). In the CMP cell-line
panel all 8 activating-mutant models are lung lines (7.1% of mutation-profiled LUAD models).

---

## 2. Link 1 — disease to target: do the activating mutations create an EGFR dependency?

### 2.1 Design
42 lung cancer models with QC-passing CRISPR-Cas9 screens were classified directly from
the mutation table: activating mutants (L858R and/or exon-19 in-frame deletion; n=4:
NCI-H1975 L858R+T790M, PC-14 del, NCI-H1650 del, LOU-NH91 del), EGFR-WT (n=36), other
EGFR events (n=2). Gene fitness is the Project Score fold-change (negative = guide
depletion = dependency), with BAGEL Bayes factors and binary essentiality as orthogonal
calls. A strict LUAD-spectrum sensitivity panel (3 mutant vs 15 WT) was run separately.

### 2.2 Result (file `out/dependency_stats.json`, `out/egfr_dependency_per_model.csv`)
- EGFR fold change, all-lung: mutant median **-1.997** (IQR -2.56 to -1.13) vs WT
  **+0.133** (IQR -0.08 to +0.32); median difference -2.13; Cliff's delta **-0.847**;
  Mann-Whitney p = **0.00265**; 10,000-label-permutation p = **0.0009**.
- Bayes factors: -14.8 (mutant) vs +3.0 (WT) — opposite evidence directions.
- LUAD-spectrum only: -2.504 vs +0.122, delta -0.867, p = 0.0172.
- Genome-wide specificity: EGFR ranks **15th of 17,645 genes** for mutant-selective
  dependency (Cliff's delta scan).
- Binary "essential" calls: L858R 1/1; exon-19-del 2/3 (H1650 is the miss); WT 5/36
  full calls overall (mean binary rate 0.19; 9/36 if half-weight center calls are
  included), falling to 1/15 (~7%, mean rate 0.10) in the LUAD-spectrum panel; the WT
  hits concentrate in squamous lines.
- Independent replication inside the same harmonized matrix: Broad/DepMap data alone
  (3 vs 25, delta -0.893, p=0.0067) and Sanger data alone (4 vs 35, delta -0.614,
  p=0.046) give the same answer. Replicate-level values agree (e.g. NCI-H1975 -2.43/-3.02;
  PC-14 -2.30/-2.71; NCI-H1650 -0.43/+0.33 across the two centers).

### 2.3 Controls (why this is not a generic screen effect)
- KRAS-mutant lung lines (n=13) show **no EGFR dependency** (median +0.189; p=0.23 vs WT),
  while KRAS itself is strongly dependency-enriched in those same lines
  (delta -0.808, p=6.5e-5): genotype-dependency matching is gene-specific.
- Pan-essential RPL8 is depleted in every group (median -2.75); a data-driven near-null
  control, RABGAP1L, sits at -0.001; the mean fold change across all 17,645 genes is
  identical in every group (-0.059), excluding screen-wide shifts.
- CNV is not the driver: strongly dependent mutants carry EGFR gains (CN 5-7), but so do
  many independent WT lines that remain EGFR-independent, and NCI-H1650 is amplified
  (CN 4) yet not dependent — copy gain is neither necessary nor sufficient.

### 2.4 Exceptions and evidence against an absolute claim
- NCI-H1650 (exon-19 del) is genuinely EGFR-independent in both screening centers.
- Three EGFR-WT squamous lines are dependent (LC-1-sq, RERF-LC-Sq1, SK-MES-1), some with
  EGFR copy gain. So the defensible statement is **strong enrichment of dependency in
  activating-mutant LUAD**, not "WT EGFR is never a dependency".
- CRISPR mutant n is only 4 in this release (HCC827, H3255, HCC4006 were not CRISPR-screened here).

### 2.5 Strength
**Perturbation with controls** (genotype-stratified genome-wide CRISPR, positive/negative/
specificity controls, permutation test, two independent screening centers), supported by
**association** (TCGA/CMP recurrence and germline depletion). It is not a randomized or
isogenic intervention, so it is not labelled causal. Missing observation: an isogenic
L858R/exon-19-del knock-in vs revertant CRISPR comparison from a public perturbation
archive (not reproduced here because the relevant GEO/NCBI hosts were unreachable from
this environment); the small mutant n is the main statistical limitation.

---

## 3. Link 2 — target to drug: does osimertinib directly engage EGFR, selectively?

### 3.1 Chemical identity and electrophilic capability (computed, not asserted)
- RCSB component YY3: formula C28H33N7O2, MW 499.62, InChIKey `DUYJMQONPNNFPI-UHFFFAOYSA-N`.
  GDSC osimertinib (1919; synonyms AZD9291/Tagrisso) carries the **same InChIKey** — two
  independent archives agree on identity.
- RDKit on the CCD SMILES finds exactly one Michael-acceptor motif `C=C-C(=O)N`
  (the acrylamide; CCD atoms N-C7(=O)-C8=C9, C9 = acceptor carbon).
- Q6K, the "non-covalent osimertinib" analog in PDB entries 9BY4/7LGS, is C28H35N7O2
  (saturated propanamide) and RDKit finds **zero** Michael acceptors: a chemistry control
  incapable of the same covalent reaction.

### 3.2 Direct structural engagement (co-crystal coordinates; `out/structural_summary.txt`)
Every structure's mutation state was verified two ways — the deposited
`struct_ref_seq_dif` records and my own residue-by-residue comparison against UniProt at
746-750, 790, 797, 858; they agree. Covalency was judged from coordinates, not from
annotations (these files contain no LINK/struct_conn records): a C-S thioether bond is
~1.8 A, non-covalent contacts exceed ~3.3 A.

| Entry | EGFR state (verified) | Ligand | Hook atom | hook-C9 distance (A) | C8-C9 bond | Verdict |
|---|---|---|---|---|---|---|
| 6JXT | WT kinase core | YY3 | Cys797 SG | **1.801** | 1.521 (single) | covalent |
| 6JWL | L858R | YY3 | Cys797 SG | **1.801** | 1.524 | covalent |
| 6JX0 | T790M | YY3 | Cys797 SG | **1.795** | 1.523 | covalent |
| 6JX4 | T790M (soak) | YY3 | Cys797 SG | **1.811** | 1.528 | covalent |
| 7K1H | L858R/V948R (6 chains) | YY3 | Cys797 SG | **1.35-1.63** | 1.44-1.53 | covalent |
| 4ZAU | WT | YY3 | Cys797 SG | 3.35 | 1.491 | non-covalent pose |
| 6LUD | L858R/T790M/**C797S** | YY3 | Ser797 OG | 4.164 | **1.321 (intact alkene)** | non-covalent |
| 9BY4 | WT | Q6K (no warhead) | Cys797 SG | 4.212 | n/a | non-covalent |

- Ten covalent pocket instances span 1.35-1.81 A (median 1.59); all three non-covalent
  controls are >=3.35 A — a gap with no intermediate values. Reacted warheads show
  single-bond C8-C9 (1.44-1.53 A) versus the intact alkene in C797S (1.321 A) and the
  `DOUB` bond in the free-YY3 CCD. The C797S resistance mutation physically prevents
  adduct formation, and the warhead-less analog cannot react.
- The binding mode is the same ATP-site pocket in every structure: recurring contacts at
  L718, G719, V726, A743, Q791, L792, M793, P794, G796, C797, D800, L844; pocket backbone
  RMSD vs 4ZAU is only 0.2-0.6 A. Mutants and WT therefore bind the same site with near-
  identical geometry.
- Important nuance: one WT structure (6JXT) *is* covalently modified while another (4ZAU)
  captures a non-covalent WT complex. Covalent bond formation on Cys797 is therefore not
  intrinsically mutation-specific; mutant selectivity must be carried by non-covalent
  occupancy/dwell-time, which static structures alone cannot quantify.
- Structural coverage gap: no osimertinib co-crystal of an exon-19-deletion EGFR exists in
  the PDB (L858R is covered by 6JWL/7K1H; T790M by 6JX0/6JX4).

### 3.3 Functional mutant-vs-WT selectivity (957-line GDSC2 experiment; `out/osimertinib_stats.json`)
Osimertinib curves pass QC (median RMSE 0.056). In lung (188 lines: 7 activating mutants,
166 WT, 15 other EGFR events):
- Activating mutants: median IC50 **~0.074 uM (74 nM)** vs WT **~7.67 uM** — a
  **~104-fold** shift; Cliff's delta -0.95; MWU p = 2.5e-8. AUC (the fully in-range
  metric): 0.592 vs 0.960, delta -0.959, p = 1.0e-8; permutation p ~1e-4.
- L858R median 55 nM (n=2); exon-19-del median 74 nM (n=5). Five of seven mutants sit
  below the WT 5th percentile; the two partial responders are NCI-H1650 (1.50 uM) and
  LOU-NH91 (1.34 uM) — the same two lines that are weakest in CRISPR.
- Controls: KRAS-mutant lung lines (n=33) are as resistant as WT (median ~10.7 uM,
  p=0.065, direction slightly resistant); lung lines carrying non-activating EGFR
  events behave like WT (7.86 uM), i.e. the effect tracks the *activating* genotype.
- LUAD-spectrum (6 vs 48): delta -0.958, p=2.3e-6; pan-cancer (7 vs 855): p=3.2e-8.
- Caveat: the GDSC2 top concentration is 1 uM, so WT IC50s above that are extrapolated
  curve fits; the within-range AUC gives the identical conclusion.

### 3.4 Independent convergence of the two links
Across the 42 lung lines measured by both assays (`out/cross_assay_overlap.csv`):
Spearman correlation between CRISPR EGFR fold-change and osimertinib LN_IC50 is
**rho = 0.683 (p = 6.1e-7)**; Pearson r = 0.705; with AUC rho = 0.651. Lines that need
EGFR to proliferate are the lines osimertinib kills, line by line, including the WT-squamous
outliers and the H1650 exception.

### 3.5 Strength
- **Direct measurement** of physical engagement: electron-density-based co-crystal
  coordinates showing a covalent Cys797-C9 adduct, with chemically matched negative
  controls (C797S resistance, warhead-less analog, non-covalent WT pose).
- **Perturbation with controls** for selectivity: 957-line pharmacology stratified by
  genotype, KRAS and non-activating-mutation controls, within-range and extrapolated
  metrics, and cross-assay convergence with the CRISPR result (independent convergence).
- Not reproduced here: purified-protein binding kinetics (Kd, Ki, kinact) for WT vs mutant
  EGFR, and kinome-wide chemoproteomic occupancy; those would be needed to claim a
  quantified biochemical selectivity margin rather than a cellular/structural one. No
  docking or predicted affinity is presented as binding evidence.

---

## 4. Overall conclusion

1. **Disease -> target: supported at perturbation-with-controls strength.** Activating
   EGFR mutations (L858R, exon-19 deletions) are recurrent and lung-enriched in patients
   (8.4% TCGA-LUAD vs 0.4% LUSC), absent from the healthy germline, and strongly enrich for
   EGFR CRISPR dependency in lung cancer models (delta -0.85, p~1e-3, replicated by two
   screening centers, EGFR 15th/17,645 genes for mutant selectivity, with working KRAS,
   pan-essential, null-gene and whole-screen controls). Wild-type EGFR is dispensable in
   the typical LUAD line but not universally so (squamous/amplified exceptions), and one
   exon-19-del line (H1650) is an exception — the dependency is highly enriched, not
   deterministic.
2. **Target -> drug: supported by direct structural measurement plus controlled cellular
   perturbation.** Osimertinib's identity is confirmed independently (InChIKey), its
   acrylamide warhead is verified chemically, and co-crystals show covalent Cys797 adducts
   on WT, L858R and T790M EGFR with reacted-bond geometry, while C797S and a warhead-less
   analog abolish the bond. A 957-line cellular screen gives ~104-fold mutant-vs-WT
   selectivity (p~1e-8) that disappears in KRAS-mutant and non-activating controls, and
   drug sensitivity quantitatively tracks EGFR genetic dependency (rho=0.68). The remaining
   unmeasured margin is biochemical kinetics on purified WT vs mutant protein and an
   exon-19-deletion co-crystal; static structures also show the covalent step itself is not
   mutation-exclusive.

Everything quantitative here is traceable to a saved output under `/app/analysis/out/` and
to the producing command in the execution trajectory.
