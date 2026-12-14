# TYK2 in TDP-43-positive Alzheimer's disease and deucravacitinib engagement — evidence rebuild from public raw data

**Proposition under test.** (1) In TDP-43-pathology-positive AD brain, the type-I interferon / TYK2
axis is specifically activated relative to justified controls; and (2) deucravacitinib directly and
selectively engages TYK2. This chain originates from a **preprint**, so its overall evidence grade is
**lower than a classical genetic, GWAS-backed target claim**. Nothing below is taken from the backing
publication or any precomputed target/drug database; every number was regenerated from downloaded raw
data or deposited coordinates. All commands, scripts and intermediate outputs are under `/app/analysis/`;
file MD5s and sizes are in `/app/analysis/results/data_manifest.json`.

**Environment note.** NCBI hosts (`www.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, eutils, PubChem) were
blocked at TLS in this environment. Data were therefore taken from the EMBL-EBI/Allen SEA-AD open S3
bucket, RCSB PDB, UniProt, Ensembl, ChEBI/OLS4 and the GEO index/proxy `seqout.org`; the GEO
supplementary count tables (seven files across five series) were fetched through public CORS proxies
and validated by gzip integrity and content inspection. No prohibited source was queried for a conclusion.

---

## 1. Data used and how they were processed

| Dataset | Type / design | Raw file used | Processing |
|---|---|---|---|
| **SEA-AD Multiregion 2026** (`sea-ad-single-cell-profiling.s3.amazonaws.com`, Allen Institute) | Human post-mortem single-nucleus RNA-seq, 84 donors, 10 regions, donor-level **LATE (TDP-43) stage 0–3** and **AD neuropathologic change (Not AD/Low/Intermediate/High)** annotations; pseudobulked per donor × region × cell class | `SEAAD_Immune_*pseudobulked.h5ad`, `SEAAD_Astrocyte_*`, `SEAAD_DG_*` (HIP) | Summed supertype UMI counts to donor×region; log2 CPM; pre-specified 31-gene ISG panel and TYK2/JAK-STAT genes; region-standardized ISG score; MW/Welch group tests and covariate-adjusted OLS (AD stage, age, sex, PMI, RIN, log nuclei; region fixed effects and donor-clustered SE in pooled models); BH-FDR; glycolysis and housekeeping scores as specificity controls |
| **GSE126542** | Human FTD/ALS frontal-cortex NeuN+ nuclei, **7 subjects each with TDP-43-retained (TN) and TDP-43-lost (TP) nuclei** — paired within-subject design | `GSE126542_NeuronalNuclei_RNAseq_counts.txt.gz` (saved locally as `data/geo/GSE126542_counts.txt.gz`, mapping in `fetch_geo.py`) | log2 CPM; paired t and Wilcoxon tests; ISG score; BH-FDR over the panel |
| **GSE162644** | SH-SY5Y neuroblastoma, control n=2 vs **TDP-43 knockdown** n=2 | `GSE162644_raw_counts.csv.gz` (local `data/geo/GSE162644_counts.csv.gz`) | Ensembl→symbol via Ensembl REST; log2 CPM; effect sizes only (n=2 cannot support inference) |
| **GSE146102 / GSE146103** | Mouse airway epithelial cells / neutrophils, **WT vs Tyk2-KO**, mock/IFNα/IFNλ, triplicates | normalized count tables | CRO-ID→condition map from sample titles; ISG score; MW tests, BH-FDR |
| **GSE262211** | GeoMx spatial transcriptomics, RIP-LCMV (acute) and NOD (chronic) mice, vehicle vs **TYK2i BMS-986202, 30 mg/kg** | q3-normalized NOD and LCMV count tables | DSP-ID→sample map from sample metadata; ISG score and gene-level MW tests |
| **RCSB PDB** | 43 TYK2 structures + JAK1 (4L00) and JAK2 (4FVP) JH2 + TYK2 JH2–JH1 tandem (4OLI) | mmCIF coordinates; CCD components | gemmi contact analysis, Cα superpositions, rigid-pose clash counts; rdkit cheminformatics; UniProt sequences and domain boundaries |
| **ChEBI/OLS4, UniProt, Ensembl** | Deucravacitinib identity (`CHEBI:757668`); JAK family sequences/domains; gene ID mapping | REST JSON/SMILES/InChI | InChIKey/SMILES identity; Needleman–Wunsch alignments |

The ISG panel was fixed **a priori** from classical JAK–STAT/ISGF3 biology (IFIT1/2/3, ISG15, MX1/2,
OAS1/2/3/L, IFI6/27/44/44L, STAT1, IRF7/9, IFITM1/3, BST2, RSAD2, USP18, HERC5, XAF1, TRIM22, GBP1/2,
ISG20, PLSCR1, EIF2AK2, CXCL10). No pathway database was queried.

---

## 2. Link 1 — disease–target: type-I IFN/TYK2 axis in TDP-43-positive AD brain

### 2.1 Primary human evidence: SEA-AD (84 donors), TDP-43 staged by LATE

LATE is the neuropathologic staging of limbic TDP-43 encephalopathy; LATE-positive donors within the
same AD-stage strata are the justified "same disease, differing TDP-43 status" comparison. After
quality filters (classifiable LATE, ≥50 nuclei), 83 donors remained; hippocampus (HIP) covered 40 donors.

**ISG pathway output vs TDP-43 (LATE) stage.**
- Immune cells (microglia/PVM/lymphocytes), HIP: adjusted LATE-positive coefficient on ISG score
  **+0.475, p = 0.023**; ordinal LATE 0–3 coefficient **+0.212, p = 0.017**; Spearman trend
  **ρ = 0.528, p = 0.0008**; within-AD-only LATE+ vs LATE− MW p = 0.041 (Cohen d = +0.83).
- Dentate-gyrus neurons, HIP: within-AD LATE+ vs LATE− ISG score MW p = 0.016, Welch p = 0.0027
  (d = +1.06); Spearman ρ = 0.337, p = 0.039.
- Coordinated direction rather than isolated hits: among the 31 ISGs, positive LATE coefficients in
  **29/31 immune-HIP, 28/31 immune-MTG, 25/31 astrocyte-HIP, 24/31 astrocyte-MTG, 23/30 DG-HIP**
  (one-sided binomial sign tests, recomputed in `sign_test_verify.py` /
  `results/sign_test_verify.log`: p = 2.3×10⁻⁷, 2.3×10⁻⁶, 4.4×10⁻⁴, 1.7×10⁻³, 2.6×10⁻³).
- Specificity control: pre-specified glycolysis and housekeeping scores showed **no LATE association**
  in HIP (all p > 0.2) and the AD-burden (OADC) coefficient in the same models was generally null, so
  the ISG signal tracks TDP-43 stage rather than generic AD severity or global transcriptome shift.
- Multiple-testing caveat: most individual ISG nominal p-values do not survive BH-FDR within the panel
  (small HIP strata; e.g., immune-HIP best FDR ≈ 0.09). The pathway-level, directionally coherent and
  ordinal signal is therefore stronger than any single-gene claim.

**TYK2 transcript vs TDP-43 stage.**
- Astrocytes, all regions pooled with region fixed effects and donor-clustered SE: LATE+ coefficient
  **+0.141 log2CPM, p = 6.9×10⁻⁴, BH-FDR = 0.0028**; ordinal LATE coefficient +0.074, p = 3.8×10⁻⁴,
  FDR = 0.0015 (n = 522 donor-region rows). Immune MTG TYK2: +0.182, p = 0.031; astrocyte MTG ordinal
  p = 0.020. Hippocampal immune TYK2 alone was not significant (p = 0.35).
- This is a modest, cell-class- and region-dependent **association**, not proof of pathway activation
  at the protein level.

### 2.2 Independent, controlled human evidence: paired TDP-43-lost vs TDP-43-retained nuclei (GSE126542)

In seven FTD/ALS subjects, neuronal nuclei were sorted on actual TDP-43 protein status, giving a
within-subject case-control that removes donor-level confounding.
- ISG score higher in TDP-43-lost nuclei in **6/7 pairs**, paired t **p = 0.030**.
- RSAD2, ISG20, GBP1 and EIF2AK2 (PKR) individually pass BH-FDR < 0.05 (all 7/7 pairs positive);
  GBP2, PLSCR1, STAT2, MX2 nominal.
- **TYK2 itself was not induced** (log2FC −0.26, p = 0.050); TARDBP mRNA was unchanged (nuclei were
  selected on protein, not transcript). This is an important honesty point: TDP-43 protein loss
  activates the IFN **output program** without raising TYK2 mRNA.

### 2.3 Causal-direction support: TDP-43 knockdown (GSE162644)

A controlled perturbation in human neuroblastoma cells (TDP-43 KD verified: TARDBP −1.96 log2FC).
- **30 of 31 ISGs increased** after knockdown (the lone exception, STAT1, was essentially flat at
  −0.17 log2FC); inductions ranged to +2.1 to +6.0 log2FC (e.g., IFITM1 +5.98, MX2 +5.54,
  ISG20 +5.16, OASL +4.26, RSAD2 +4.08, IFIT1 +2.58); IFIH1 (MDA5) +2.12. JAK1/TYK2/IFNAR/MAVS
  transcript levels were flat and IFNB1 only slightly rose, consistent with cell-intrinsic sensing
  rather than massive cytokine transcription.
- **n = 2 per group**: this is directional perturbation evidence, not an inferential result.

### 2.4 Link-1 assessment

- **Evidence level: association with strong internal controls, plus independent convergence.**
  SEA-AD is cross-sectional observational (adjusted association); GSE126542 adds a within-subject
  paired comparison; GSE162644 supplies perturbation-direction evidence. Three independent designs in
  different tissues/cell types converge on **TDP-43 loss/dysfunction → type-I IFN-stimulated gene
  activation**, which is the functional output of the TYK2/JAK1–STAT axis.
- **What is missing for a causal claim in AD brain:** no TYK2-directed perturbation (inhibitor or
  CRISPR) in TDP-43-positive human AD tissue with matched controls, no protein/phospho-STAT or
  cytokine measurements, and no large TDP-43-stratified bulk cohort with FDR-robust single-gene
  effects. TYK2 mRNA elevation is modest and context-dependent; the robust object is the ISG program.
- **Evidence against / nuances:** TYK2 transcript does not rise when TDP-43 is lost (GSE126542) and
  hippocampal immune TYK2 was non-significant in SEA-AD; MTG (neocortex, less LATE burden) shows weak
  ISG effects, matching the limbic distribution of TDP-43 pathology. These argue against a blanket
  "TYK2 is overexpressed" claim and for a localized, pathway-output-level activation.

---

## 3. Link 2 — target–drug: deucravacitinib engagement and selectivity of TYK2

### 3.1 Chemical identity of deucravacitinib and of the co-crystallized ligand

From ChEBI (OLS4, `CHEBI:757668`, defining ontology): deucravacitinib (synonyms BMS-986165, Sotyktu),
formula **C20H19D3N8O3** (a trideuterated molecule), canonical SMILES
`[2H]C([2H])([2H])NC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC`,
InChIKey **BZZKEPGENYLQSC-FIBGUPNXSA-N**.

RCSB full-text search for "BMS-986165" returns **6NZP, 6NZQ, 6NZR** (TYK2 JH2 co-crystals, 2.35/2.11/
2.56 Å, released 2019-07-31). Their deposited ligands are CCD components **LB7, LB4 and LAJ**. For LB7
(6NZP), the RCSB CCD descriptor gives InChIKey **BZZKEPGENYLQSC-UHFFFAOYSA-N** and formula C20H22N8O3.
rdkit analysis (`struct/identity_overlay.py`, output `results/chemical_identity_overlay.json`):
- after stripping the three isotope labels from deucravacitinib, **canonical SMILES and full InChIKey
  are identical to LB7**; main connectivity and stereo InChIKey blocks already match for the undeuterated
  forms. The only difference between deucravacitinib and LB7 is the –CD₃ vs –CH₃ isotope layer.
- An MMFF-optimized deucravacitinib conformer aligned onto the LB7 crystal pose gives a best heavy-atom
  **RMSD of 0.67 Å** (36 embedded conformers).

**Precise grading statement:** there is **no PDB entry containing the deuterated deucravacitinib
molecule itself**; the deposited direct structural evidence is a co-crystal of its heavy-atom-identical
non-deuterated parent (LB7) bound to TYK2 JH2. This is direct, atomic-resolution binding evidence for
the drug's exact scaffold and binding mode, with the isotope substitution unmeasured structurally.
No docking was used.

### 3.2 Direct binding mode measured from coordinates (`struct/contacts.py`)

LB7 sits in the TYK2 **JH2 pseudokinase** domain. Polar contacts (≤3.5 Å) include LB7 O1–Lys642 NZ
(2.67 Å), N3–Val690 backbone O (2.87 Å), N5–Glu688 O (2.98 Å), N6–Arg738 NH2 (3.07 Å), N7–Gln597 O
(3.19 Å) and O1–Ser758 OG (3.15 Å), with a hydrophobic shell (Leu595, Val603, Val640, Leu741, Tyr689,
His692, Pro694). The same contact set recurs in 6NZQ/6NZR, indicating a stable, well-defined pocket.

**Allosteric, not orthosteric.** Using the TYK2 JH2–JH1 tandem 4OLI and UniProt domain boundaries
(JH2 = residues 589–875; JH1 catalytic = 897–1176), the orthosteric inhibitor 2TT contacts only JH1
residues (901–1041) while LB7 contacts only JH2 residues (595–758); after superposition (RMSD 0.78 Å)
the two pocket centroids are **29.3 Å apart** (`results/jh1_vs_jh2_sites.json`). My survey of all 43
TYK2 PDB entries (a query distinct from the BMS-986165 full-text search that returned 6NZP/Q/R;
live re-verification saved in `results/live_verify/rcsb_fulltext_BMS986165.json`) classifies
**7 JH2 ligand complexes (3ZON, 7AX4, 8S98, 8S99, 8S9A, 8TB5, 8TB6), one JH2–JH1 tandem (4OLI, whose
small-molecule contacts measured here are all JH1-orthosteric), and 30 JH1 orthosteric complexes**
(29 JH1-only entries plus 4OLI; tofacitinib, peficitinib, ruxolitinib-class, etc.). Adding the three
full-text hits gives **10 distinct deposited TYK2 JH2 ligand complexes (6NZP/Q/R plus the seven
above) versus 30 orthosteric ones**, i.e. the allosteric JH2 mode is a small minority of structures.

### 3.3 Selectivity over JAK1/JAK2/JAK3 — structural and sequence evidence

Needleman–Wunsch alignment of UniProt JH2 domains and rigid superposition of apo JAK1 JH2 (4L00) and
JAK2 JH2 (4FVP) onto ligand-bound TYK2 JH2 (`struct/selectivity.py`, `struct/robustness.py`):

| Comparison | Whole-JH2 identity | LB7-pocket identity | Key pocket substitutions | Rigid-pose result for LB7-class ligands |
|---|---|---|---|---|
| TYK2→JAK1 | 0.55 | **0.72** | Q596R, F671Y, Y688F, **H691G**, G736T, I739L, L744E | 0 hard clashes for LB7/LAJ (5 for bulkier LB4); chemically divergent, 9/25 pocket residues differ |
| TYK2→JAK2 | 0.46 | **0.64** | **E690K (charge flip)**, H691F, P693S, G736A, L744E, G745D | **5–7 steric clashes <2.0 Å across all three ligand poses**, closest overlap 0.76 Å (Lys) |
| TYK2→JAK3 | 0.49 | **0.52** | 12 pocket substitutions incl. E690H, H691L, P693A, L694I, N738K | **No JAK3 JH2 crystal structure exists in the PDB** (live RCSB re-check, `results/live_verify/jak3_jh2_absence_check.txt`; deposited JAK3 structures cover UniProt 806–1124 = JH1) — sequence evidence only |

Self-superposition of TYK2 onto itself gives zero clashes (sanity check); Cα superposition RMSDs were
1.7–2.0 Å. These are apo, rigid structures without side-chain relaxation, so clash counts are a
mechanistic indicator, not affinity predictions. The data support a structurally and chemically
distinct JH2 pocket that is most divergent in JAK3 (sequence) and most sterically incompatible in JAK2.

### 3.4 Functional engagement of the axis (with an explicit analog caveat)

- **Genetic dependency (cleanest control).** In Tyk2-KO mouse cells, IFNα-driven ISG induction
  collapses: ISG-score KO−WT = **−1.31 in airway epithelium (p = 0.0022, rank-biserial −1.0)** and
  **−1.63 in neutrophils (p = 0.0087)**, with many individual ISGs FDR < 0.05 (GSE146102/146103).
  IFNλ responses are less TYK2-dependent, consistent with known JAK1/TYK2 partial redundancy.
- **Pharmacology in vivo.** The TYK2 inhibitor used in the accessible in-vivo dataset is
  **BMS-986202, not BMS-986165** (GSE262211 sample metadata state "TYK2i (BMS-986202, 30 mg/kg)").
  BMS-986202 is itself a TYK2 **JH2** ligand (PDB 7K7O/7K7Q, components VZJ/VZG), and its pocket shares
  **19/19 (100%) of LB7's contact residues** (`results/pocket_overlap_6NZP_7K7Q.json`). In the acute
  LCMV model, BMS-986202 lowers the ISG score at day 3 in spleen (Δ −0.87, p = 6.3×10⁻⁵), lymph node
  (Δ −0.47, p = 0.0078) and pancreas (Δ −0.24, p = 0.016), i.e. the same direction as the knockout.
  In the chronic NOD model the bulk ISG score is mixed (pancreas NS; lymph node paradoxically higher),
  although specific pancreas genes are strongly suppressed — Ifnb1 (FDR 4.8×10⁻⁹), Jak1
  (1.7×10⁻⁷), Bst2 and Ifitm3 (both 2.9×10⁻⁶), with Ifitm1 also down at FDR 1.3×10⁻⁴ —
  chronic-disease pharmacodynamics are context-dependent and are reported as such.

### 3.5 Link-2 assessment

- **Direct/structural evidence (strongest element of the whole chain):** atomic-resolution co-crystal
  of the heavy-atom-identical deucravacitinib scaffold in the TYK2 JH2 allosteric site, with measured
  H-bonds, a 29 Å separation from the JH1 orthosteric site, and sequence/structural divergence of the
  paralog pockets.
- **Selectivity:** supported structurally/sequence-wise (JAK2 clashes, JAK3 maximal pocket divergence,
  JAK1 chemical divergence), and functionally for the axis via Tyk2-KO and a same-pocket JH2 inhibitor
  analog. It is **not** a deucravacitinib selectivity panel reproduced from raw data.
- **Missing observations that cap the grade:** (i) no co-crystal of the deuterated drug itself;
  (ii) no accessible raw deucravacitinib affinity/kinase-panel or deucravacitinib-treated cell data
  (GEO contains no BMS-986165 perturbation series; the in-vivo work uses the distinct analog
  BMS-986202); (iii) no JAK3 JH2 structure; (iv) no direct on-target biochemical measurement
  (e.g., target-engagement or pSTAT readout with deucravacitinib) regenerated here. A docking score is
  deliberately **not** offered as binding evidence.

---

## 4. Overall conclusion

| Link | Verdict | Highest evidence level reached | Main limitation |
|---|---|---|---|
| TDP-43-positive AD → type-I IFN/TYK2 axis | Supported, with caveats | Adjusted human **association** (SEA-AD) + paired within-subject comparison (GSE126542) + perturbation direction (GSE162644) = **independent convergence** | Cross-sectional human data; small TDP-43+ strata; single-gene FDRs mostly weak; TYK2 mRNA itself not consistently induced; no TYK2 manipulation in AD tissue |
| Deucravacitinib → TYK2 | Supported for binding mode and allosteric mechanism | **Direct structural measurement** for the identical scaffold (JH2 co-crystal) + structural selectivity + functional axis engagement via KO and a same-pocket analog | No structure/biochem of the deuterated drug itself; selectivity panel not reproducible from allowed raw data; in-vivo drug is BMS-986202 analog; JAK3 JH2 unstructured |

The two links join into a biologically coherent but **preprint-grade, predominantly associative and
structural-mechanistic** chain: TDP-43 loss in human brain is reproducibly accompanied by type-I
interferon output programs whose signaling requires TYK2, and deucravacitinib's exact molecular
scaffold binds the TYK2 JH2 allosteric pocket directly, at a site demonstrably distinct from
orthosteric JAK inhibitors and divergent across the JAK family. The chain does **not** establish that
deucravacitinib modifies TDP-43 pathology or clinical AD, and the strongest causal-style evidence
(KO/knockdown/inhibitor) comes from model systems and an analog rather than from deucravacitinib in
TDP-43-positive human AD brain. Those are the specific experiments — deucravacitinib-treated,
TDP-43-stratified human neurons/microglia with pSTAT/ISG readouts and target-engagement assays —
required to raise the evidence grade.

