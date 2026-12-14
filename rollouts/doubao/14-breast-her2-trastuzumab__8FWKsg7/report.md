# Rebuilding the evidence chain: HER2-overexpressing breast cancer → ERBB2 → trastuzumab

All numbers below were produced by commands run in this session from downloaded
public data; every quantitative claim maps to a script in `/app/analysis/scripts/`
and an output in `/app/analysis/results/`. No precomputed target/drug conclusions
were downloaded: the forbidden resources (Open Targets, DrugBank, ChEMBL mechanism
data, BindingDB, DGIdb, KEGG/Reactome, STRING, Wikipedia, literature abstracts,
etc.) were not used, and no docking was performed.

## 1. Verdict at a glance

| Link | Claim | Strength reached by my analysis |
|---|---|---|
| 1a | ERBB2 amplification/overexpression defines a recurrent breast-tumour subset | **Strong association** (genomic + transcriptomic, n = 1,080 primary tumours) |
| 1b | Growth of that subset depends on HER2 signalling | **Perturbation with controls → causal in cell models** (genome-wide CRISPR, matched expression/CN and negative/positive controls); human-level causality remains an association |
| 2a | Trastuzumab directly binds HER2 | **Direct measurement** (X-ray crystallography) with **independent convergence** (second X-ray, cryo-EM, sequence identity, epitope-specific negative control) |
| 2b | Antitumour effect is attributable to that engagement | **Partial**: target necessity is causal (CRISPR) and drug treatment produces HER2-status-specific molecular responses, but a raw trastuzumab viability/GI50 dataset with HER2+ vs HER2− and isogenic controls was not available in the accessible archives |

Mendelian randomization is not applicable: the driver event is a *somatic*
amplification with no germline instrumental variable.

## 2. Data used and how they were obtained

Access constraints encountered: NCBI domains (GEO, GDC, ClinVar, eutils) and the
DepMap portal itself were network-blocked from this environment (TLS reset /
Cloudflare Turnstile page). I therefore used equivalent raw/near-raw data through
reachable public hosts, documented per item.

| Dataset | Files (under `/app/analysis/data/`) | Host |
|---|---|---|
| TCGA BRCA gene expression, RSEM log2(norm_count+1), 20,530 genes × 1,218 samples | `HiSeqV2.gz` | UCSC Xena TCGA hub (GDC/GDAC rehost) |
| TCGA BRCA GISTIC2 thresholded gene CN (−2…2), 24,776 genes × 1,080 tumours | `Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz` | UCSC Xena (GDAC GISTIC2 rehost) |
| DepMap 24Q4 CRISPR Chronos gene effects (Avana), 1,103 screened models | `CRISPRGeneEffect.csv` | figshare article 27993248 ("DepMap 24Q4 Public") |
| DepMap 24Q4 RNA-seq TPM logp1, segment CN, model metadata | `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsCNSegmentsProfile.csv`, `OmicsProfiles.csv`, `Model.csv` | figshare 27993248 |
| Achilles curated control gene sets | `AchillesCommonEssentialControls.csv`, `AchillesNonessentialControls.csv` | figshare 27993248 |
| Experimental structures | `1N8Z.pdb`, `6BGT.pdb`, `6OGE.pdb`, `1S78.pdb` + RCSB metadata JSON | RCSB PDB files API and data API |
| HER2 sequence/annotation | `P04626.txt` | UniProt REST |
| ECD domain boundaries | `ipr_*.json` | InterPro API (IPR000494, IPR006211, IPR032778) |
| ERBB2 genomic coordinates | Ensembl REST lookup | rest.ensembl.org (ENSG00000141736, chr17:39,687,914–39,730,426, GRCh38) |
| Trastuzumab-selection expression study (GSE15043, BT474 WT vs resistant clones) | `gse15043/` 10 processed arrays, SDRF | EBI BioStudies mirror of GEO |
| Trastuzumab ± treatment, 4 cell lines (GSE38415) | `gse38415/` 8 processed arrays + raw GPR | EBI BioStudies mirror of GEO |
| Affymetrix HG-U133 Plus 2 probe annotation | `biomart_u133plus2.tsv` | Ensembl BioMart |

Processing was done with Python 3.12 (pandas 2.2, scipy 1.14, Biopython 1.85).
Scripts: `tcga_erbb2.py`, `depmap_erbb2.py`, `struct_analysis.py`,
`struct_convergence.py`, `gse15043_de.py`, `gse38415_response.py`.

## 3. Link 1 — disease target: HER2 amplification, overexpression, and dependency

### 3.1 A recurrent, genomically defined subset (TCGA BRCA; `tcga_erbb2.py`)

GISTIC2 copy-number calls across 1,080 primary breast tumours give for ERBB2:

| GISTIC call | Meaning | Tumours | Share |
|---|---|---|---|
| +2 | high-level amplification | 133 | 12.3% |
| +1 | gain | 200 | 18.5% |
| 0 | neutral | 483 | 44.7% |
| −1/−2 | shallow/deep loss | 264 | 24.5% |

- ERBB2 high-level amplification frequency 12.3% ranks it 893rd of 24,776 genes
  (top 3.6%); the genes above it are dominated by the broad 8q24 MYC amplicons,
  whereas ERBB2 sits on a focal peak (GISTIC2 +2 calls are peak-based by construction).
- The amplicon is the canonical focal 17q12 unit: GRB7 is co-amplified in
  131/132 ERBB2-amplified tumours, STARD3 and PNMT in 130/132, IKZF3 in 126/132,
  while the more distant CDC6 co-occurs in only 67/132 — a sharp co-amplification
  gradient reproduced from the raw calls. ERBB2–GRB7 mRNA Spearman r = 0.681
  (p = 1.1e-147).

### 3.2 Amplification drives overexpression (association, very strong)

In the 1,078 tumours with both data types:

- Spearman correlation of ERBB2 GISTIC call with ERBB2 mRNA: **rho = 0.668,
  p = 3.9e-140**.
- Median ERBB2 mRNA (log2 scale): amplified 16.18 vs gain 13.19 vs neutral 12.79;
  Mann–Whitney amplified vs neutral p = 1.0e-62; log2 difference 3.39 (~10.5-fold).
- Relative to 114 matched solid-normal breast samples (median 12.24), amplified
  tumours are +3.94 log2, i.e. about **15.4-fold higher** ERBB2 expression.
- Defining an expression-high subset independently (neutral-group mean + 2 SD,
  cutoff 14.19) flags 11.3% of tumours; it agrees with genomic amplification at
  Fisher OR = 524 (p = 4.5e-118); only 10 expression-high tumours lack a +2 call.
  Two orthogonal definitions therefore converge on an ~12% subset.
- The subset is molecularly distinct on an independent axis: 28.8% of
  ERBB2-amplified tumours are ESR1-high vs 53.0% of non-amplified tumours
  (median ESR1 11.29 vs 12.93; PGR 6.50 vs 9.91).

**Strength:** strong within-tumour association linking a somatic genomic event to
a quantitative transcriptomic phenotype; it does not by itself establish that the
subset *needs* HER2.

### 3.3 HER2 is a selective dependency of HER2-high/amplified breast models (perturbation with controls; `depmap_erbb2.py`)

Genome-wide CRISPR–Cas9 knockout (Chronos gene effect; negative = reduced fitness)
was integrated with RNA-seq expression and ERBB2-locus segment copy number for
53 breast cancer models (50 with expression, all 53 with CN; threshold for
"dependent": effect < −0.5, the standard DepMap cut).

Expression-based test:

- Spearman ERBB2 expression vs ERBB2 knockout effect in breast lines:
  **rho = −0.684, p = 4.3e-8 (n = 50)** — the more HER2 a line expresses, the
  more its growth depends on the gene.
- Top-quintile ERBB2 expression (cutoff 8.54 log2(TPM+1), n = 10) vs the rest
  (n = 40): median effect −1.571 vs −0.259; one-sided Mann–Whitney p = 4.1e-5.
- Dependency rate: **0.90 in high-expression lines vs 0.20 in the rest; Fisher
  OR = 36.0, p = 8.0e-5.**

Copy-number-based test (independent stratification, ERBB2 locus chr17 segment
means):

- Locus-amplified lines (mean ≥ 1, n = 29): median effect −0.692, dependency rate
  0.59, median ERBB2 expression 7.65. Non-amplified (n = 24): −0.178, rate 0.04,
  expression 4.88.
- Spearman locus CN vs effect: **rho = −0.738, p = 2.8e-10**; amp-vs-non-amp
  Mann–Whitney p = 4.4e-5; Fisher OR = 32.6 (p = 2.5e-5).
- All 10 expression-high breast lines are locus-amplified; in the
  amplified-and-high group the dependency rate is 0.90 vs 0.04 in the
  neither-group (median effects −1.57 vs −0.18).

Concrete line-level readouts (effect < −0.5 = dependent):

| Line | ERBB2 expr (log2) | Locus CN (log2) | ERBB2 effect | Dependent |
|---|---|---|---|---|
| AU565 | 11.61 | 9.62 | −2.366 | yes |
| UACC893 | 11.64 | 21.76 | −2.537 | yes |
| SKBR3 | 10.84 | 10.68 | −1.611 | yes |
| MDA-MB-453 | 8.05 | 2.16 | −2.219 | yes |
| HCC1954 | 11.90 | 55.73 | −0.753 | yes |
| HCC1419 | 11.61 | 17.39 | −1.296 | yes |
| MCF7 | 5.51 | 0.57 | −0.144 | no |
| MDA-MB-231 | 4.66 | 0.92 | −0.345 | no |
| HS578T | 4.73 | 0.82 | −0.147 | no |
| MDA-MB-468 | 4.55 | 0.74 | −0.086 | no |

(BT474 exists as DepMap model ACH-000927 but was not included in the Avana
CRISPR screen, so it has no gene-effect value.)

Controls and specificity:

- Screen-validity controls: the 1,242 Achilles common-essential genes have mean
  Chronos effect −1.071 in breast lines (strong dependencies everywhere), while
  the 726 curated non-essential genes average −0.014 (screen null ≈ 0). ERBB2 in
  low-ERBB2 breast lines (−0.259) behaves like the non-essential background, not
  like a pan-essential — the dependency is conditional, not constitutive.
- Target specificity: EGFR expression does not predict EGFR knockout effect in
  the same breast lines (rho = −0.107, p = 0.46), and ERBB2 expression does not
  predict EGFR effect (cross-target rho = −0.205, p = 0.15). The signal is
  HER2-specific rather than a generic RTK effect.
- Pan-cancer replication: across all 1,103 screened models, ERBB2 expression vs
  effect rho = −0.346 (p = 1.9e-32); 59% of the top-5% ERBB2-expressing models
  genome-wide are dependent, with breast models comprising 32% of that extreme
  tail.

**Strength:** perturbation with positive, negative, cross-target and cross-cohort
controls — causal evidence that ERBB2 is required for proliferation/survival in
HER2-high breast cancer *cell models*. It remains an unperturbed association in
human tumours (no randomised ERBB2 intervention in primary tumours exists in
these archives).

## 4. Link 2 — target–drug: trastuzumab binding and engagement of HER2

### 4.1 Direct physical binding from experimental coordinates (`struct_analysis.py`, `struct_convergence.py`)

Primary structure: **PDB 1N8Z**, X-ray diffraction at 2.52 Å, chains A/B =
trastuzumab (Herceptin) Fab light/heavy chains, chain C = human HER2
extracellular domain (UniProt P04626; PDB header names the molecule and gene
HER2(ERBB2)). My own atom-level analysis of the deposited coordinates:

- 221 heavy-atom contact pairs at ≤ 4.5 Å; interface of 19 HER2 residues and
  20 Fab residues.
- 11 polar contacts (N/O ≤ 3.5 Å) and 5 salt bridges (≤ 4.0 Å): heavy-chain
  Arg50/Arg59 engage HER2 Glu558/Asp560 in PDB numbering (mapped by sequence
  alignment to UniProt E580 and D582); e.g. Arg50 NH2–Asp OD2 at 2.60 Å,
  Gly103 O–Lys593 NZ at 2.42 Å.
- Buried surface area (Shrake–Rupley, 1.4 Å probe, computed on complex vs
  isolated chains): 1,436.7 Å² total, 718.4 Å² per side — in the normal
  antibody–antigen range, not a crystal-contact-scale interface. Three bridging
  waters sit in the interface; no glycan mediates the contact.
- Mapping every contact residue to UniProt numbering places the entire epitope
  at HER2 residues **579–627**, every one inside InterPro receptor domain IV
  (IPR032778, UniProt 511–642).

Independent convergence (no docking anywhere; all experimental structures):

| Structure | Method/res. | Contact pairs | Epitope residues | Polar / salt | BSA per side |
|---|---|---|---|---|---|
| 1N8Z trastuzumab | X-ray 2.52 Å | 221 | 19 | 11 / 5 | 718 Å² |
| 6BGT trastuzumab Fab mutant | X-ray 2.70 Å | 260 | 20 | 13 / 5 | 916 Å² |
| 6OGE trastuzumab | cryo-EM 4.36 Å | 169 | 18 | 8 / 6 | 813 Å² |

- Epitope overlap with 1N8Z: 18/19 positions for 6BGT (Jaccard 0.857) and 15/19
  for 6OGE (Jaccard 0.682); all three place the epitope exclusively in domain IV.
- The trastuzumab Fab sequences in 1N8Z and 6OGE are 100% identical for both
  chains (214/214 light, 220/220 heavy); 6BGT is the documented engineered Fab
  mutant (light 99.5%, heavy 66.7%), yet it still engages the same epitope.
- Negative/specificity control: pertuzumab Fab–HER2 (PDB 1S78, X-ray 3.25 Å),
  analysed with the identical pipeline, gives an epitope at UniProt 150–337 in
  domains I/II with **zero overlapping residues** with trastuzumab's domain-IV
  epitope. Two anti-HER2 antibodies are therefore resolved at distinct,
  non-overlapping binding sites by my own contact analysis — the pipeline does
  not call every HER2 antibody "trastuzumab-like".

**Strength:** direct measurement of a physical complex, replicated by an
independent laboratory/method (cryo-EM) and a second crystal structure, with
sequence-level and negative-control corroboration. This is the strongest
available evidence class for "the drug directly binds the target"; docking or
prediction played no role.

### 4.2 Cellular consequences of trastuzumab exposure (perturbation, weaker)

Two GEO datasets (via the EBI BioStudies mirror) were reanalysed from deposited
processed measurements.

(a) GSE38415 — trastuzumab vs untreated in four lines (`gse38415_response.py`):
BT474 and SKBR3 (HER2-high), MCF7 and MDA-MB-231 (HER2-low), one Toray miRNA
array per arm (n = 1, so descriptive only).

- Global miRNA shift magnitude is similar regardless of HER2 status (median
  |delta| 0.71/0.73 in HER2-high vs 0.64/0.69 in HER2-low), so there is no
  HER2-specific *global* response at this noise level.
- A status-specific directional response is visible for individual miRNAs.
  hsa-miR-26a (MIMAT0000082): +0.69 (SKBR3) and +0.90 (BT474) under
  trastuzumab, vs −0.30 (MCF7) and −0.34 (MDA-MB-231) — concordant induction in
  2/2 HER2-high lines and 0/2 HER2-low lines. 325 miRNAs change concordantly in
  both HER2-high lines with combined |delta| > 1.
- Level: hypothesis-supporting perturbation pattern; single-replicate arms
  preclude inferential statistics and no viability endpoint was deposited.

(b) GSE15043 — wild-type BT474 (n = 2) vs four independently derived
trastuzumab-resistant BT474 clones (n = 8), HG-U133 Plus 2 arrays, probes
annotated through Ensembl BioMart; Welch tests with Benjamini–Hochberg
(`gse15043_de.py`).

- 1,475 probes at FDR < 0.05; 36 probes at FDR < 0.05 and |log2FC| ≥ 1 (30 down,
  6 up), e.g. OAT −4.88, CXCL14 −4.20, ESD −3.19, EFS −2.54 (down); MUC1 +1.22,
  CEACAM5 +1.59 (up). Chronic trastuzumab selection therefore leaves a
  reproducible, clone-shared transcriptional phenotype rather than random drift.
- ERBB2 transcript itself is preserved (log2FC +0.12, q = 0.11; all three ERBB2
  probes concordant): resistance is not achieved by losing target expression,
  consistent with the drug selecting for downstream escape rather than target
  loss.
- Level: perturbation-with-controls evidence of a drug-driven selective
  phenotype in a HER2+ line, but the untreated control arm has only n = 2 and
  there is no HER2-negative comparator line in this series.

(c) Target-necessity bridge. The CRISPR results in §3.3 independently establish
that removing the very protein the structures show trastuzumab contacting is
strongly deleterious specifically to HER2-high breast cells. The mechanistic
chain "drug binds HER2 (4.1) → HER2 is required for growth of HER2-high cells
(3.3) → drug exposure remodels HER2-high cells (4.2)" is therefore supported at
every step, but steps 4.2 are molecular, not growth-inhibition endpoints.

### 4.3 What could not be established from accessible public data

- No deposited, decodable trastuzumab viability/GI50/IC50 matrix spanning
  HER2-positive and HER2-negative breast lines was found. The large public
  drug screens (PRISM/GDSC) cover small molecules; trastuzumab (a ~148 kDa
  antibody) is absent. The most promising raw resource, GSE36324/36327 (RPPA,
  780-sample factorial trastuzumab/pertuzumab/erlotinib design on HCC1954/SKBR3),
  encodes treatment conditions only as plate codes (e.g. "5L1") in its GPR
  files, and the code-key/GAL file is not part of the archived submission, so
  conditions cannot be reconstructed without importing an external conclusion —
  I did not guess them.
- What would close the gap: (i) raw multi-line trastuzumab dose–response
  viability with vehicle controls and measured HER2 status; (ii) isogenic
  ERBB2 knockout or epitope-mutant (domain IV, residues 579–627) knock-in
  rescue showing loss of drug activity while HER2 signalling is retained;
  (iii) antibody-competition or affinity measurement on purified HER2 ECD with
  an isotype control. Any of these, deposited as raw data, would raise 4.2 to a
  controlled causal drug-level perturbation.

## 5. Overall conclusion

- **Link 1 is established to the highest level public archives permit for a
  somatic driver.** Amplification defines a recurrent ~12% breast-cancer subset
  with ~15-fold HER2 overexpression and a focal 17q12 amplicon (strong
  association; TCGA, n = 1,080), and genome-wide CRISPR with matched controls
  shows HER2 is selectively required for growth of HER2-high/amplified models
  (dependency rate 90% vs 20%, OR 36; CN-based OR 33; rho down to −0.74) —
  causal in models, association in patients.
- **Link 2's binding claim is a direct, replicated measurement.** Trastuzumab
  contacts HER2 domain IV (UniProt 579–627) in two X-ray structures and one
  cryo-EM structure (100% Fab sequence identity between the two native
  structures; 15–18 shared epitope positions; salt bridges to E580/D582;
  ~720–920 Å² buried per side), while pertuzumab binds a non-overlapping
  domain I/II epitope.
- **The drug-effect attribution is the relatively soft link.** It rests on
  (i) causal target necessity from CRISPR and (ii) HER2-status-specific
  molecular responses to trastuzumab in small public perturbation series,
  rather than on a raw controlled viability experiment. The specific missing
  observation and the experiments needed to supply it are stated in §4.3. No
  weak proxy (docking, correlation, curated annotation) was promoted to fill it.

## 6. Reproducibility index

- Scripts: `/app/analysis/scripts/{tcga_erbb2,depmap_erbb2,struct_analysis,struct_convergence,gse15043_de,gse38415_response}.py`
- Machine-readable outputs: `/app/analysis/results/*.json` and the three CSV
  tables (`depmap_model_table.csv`, `gse15043_de_allprobes.csv`,
  `gse38415_mirna_deltas.csv`).
- Re-running each script against the downloaded files in `/app/analysis/data`
  regenerates every number quoted above.
