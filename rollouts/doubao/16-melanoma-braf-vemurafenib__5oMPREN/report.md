# Rebuilding the evidence chain: BRAF V600E in cutaneous melanoma and vemurafenib engagement

All numbers below were produced by commands executed in this session. Scripts are in
`/app/analysis/scripts/`, raw/intermediate data in `/app/analysis/data/`, machine-readable
outputs in `/app/analysis/results/`. No curated target/drug database, abstract, or backing
paper was used; every claim traces to a downloaded raw/near-raw file or a structure/sequence
service queried directly.

## 0. Data sources and processing (provenance)

| Component | Source (raw/near-raw) | What was downloaded | Local processing |
|---|---|---|---|
| Tumor somatic mutations | NCI GDC, project TCGA-SKCM, open MAFs (`Masked Somatic Mutation`, Mutect2/ensemble pipeline) | all 472 per-case MAFs (103 MB gz) via GDC REST `/data/<uuid>`, 0 failures | concatenated, BRAF/NRAS/NF1/MAP2K extraction, canonical-transcript remapping, Fisher tests |
| Independent mutation replication | DepMap/CCLE 22Q2 figshare mirror (blocked portal avoided) | `CCLE_mutations.csv` (258 MB), `sample_info.csv` | stream-filtered to BRAF/NRAS/NF1 |
| Gene dependency | DepMap 22Q2 `CRISPR_gene_effect.csv` (CERES; 387 MB) + `CRISPR_common_essentials.csv` | full screen, 1,000+ models | group comparisons, Mann-Whitney, rank-biserial, genome-wide medians |
| Drug response | DepMap PRISM Repurposing 24Q2 (figshare): Extended Primary Data Matrix + compound/treatment metadata + README | 6,790 compounds x 919 models | vemurafenib row extraction, genotype-stratified LFC |
| Analog drug response | Sanger GDSC release 8.4 fitted dose-response | GDSC1+GDSC2 CSVs | PLX-4720 (vemurafenib analog) IC50 by genotype |
| Drug structure | PubChem PUG REST, CID 42611257 | 3D SDF | RDKit identity tests |
| Protein structure | RCSB PDB/PDBe data + file APIs | 3OG7 (2.45 A X-ray), 4MNE, full 139-entry BRAF survey | RDKit + BioPython contact/alignment analysis |
| Sequence/coordinates | UniProt P15056; Ensembl REST VEP + assembly map; gnomAD v4 GraphQL | sequence, variant consequences, population frequencies, constraint | identity/lift checks, constraint readout |
| Drug perturbation transcriptome | GEO GSE285131 (A375 melanoma, DMSO vs 3 uM vemurafenib, n=3 each, 24 h/96 h) | supplementary TPM matrix (35,133 genes x 33 samples) | log2(TPM+1) differential expression, Welch tests |

A note on nomenclature integrity: current GDC annotation uses the long transcript
ENST00000288602, on which the canonical BRAF V600E event is numbered p.V640E
(c.1919T>A). Each MAF's own `all_effects` field contains the same event as
**p.V600E, c.1799T>A on NM_004333.6** (the UniProt-canonical transcript); Ensembl VEP
independently returns protein position 600 for chr7:140753336 A>T; and CCLE's
independent hg19 pipeline calls the identical transversion at chr7:140453136 A>T,
which Ensembl's assembly mapper maps exactly to GRCh38 140753336. All BRAF counts below
use the canonical V600 numbering. V600K is a two-base event (GTG>AAG) that the caller
splits into two adjacent SNPs; 33 paired cases were re-joined as V600K and 4
single-base cases retained as true V600M.

---

## LINK 1 — Disease-target: is BRAF V600E a driver that creates MAPK-pathway dependence?

### 1.1 Recurrence and hotspot concentration (association, strong)

From 472 MAFs covering **467 unique SKCM patients** (`results/skcm_mutation_summary.txt`,
`scripts/skcm_final.py`):

- BRAF mutated in **236/467 = 50.5%** of cutaneous melanomas.
- **V600E: 167/467 = 35.8%**; **V600K: 33/467 = 7.1%**; other V600 (V600M/V600G/indel): 5; non-V600 BRAF: 31.
- **205/236 = 86.9% of BRAF-mutant tumors hit the single codon 600.** No other BRAF codon
  exceeds 6 patients. All 200 carriers of the chr7:140753336 A>T allele share that one
  identical genomic event: 167 are V600E alone and 33 also carry the adjacent 140753337
  C>T substitution (GTG>AAG, re-joined as V600K) — one hotspot, not distributed damage.
- Independent pipeline replication in cell lines: in DepMap/CCLE, **74/104 melanoma
  models (71.2%) carry p.V600E** directly annotated (81/104 BRAF-mutant). The higher
  fraction vs tumors reflects cell-line ascertainment.
- Median tumor mutation burden is 408 mutations (IQR 183-834); the median in V600E tumors is
  305, so the hotspot cannot be explained by hypermutation.

### 1.2 Mutual exclusivity and pathway convergence (association, strong)

- NRAS Q61 mutations in 116/467 (24.8%); **overlap with V600-codon tumors: 0 cases**,
  Fisher OR = 0 (p = 4.8e-36). NF1 mutations are likewise anti-associated (OR 0.16,
  p = 1.7e-09). Two alterations that each activate the same RAF-MEK-ERK pathway refusing
  to co-occur is the classic signature of alternative, redundant drivers.
- 391/467 = **83.7% of tumors carry a BRAF, RAS, NF1, or MAP2K1/2 alteration** — the
  disease converges on the MAPK pathway.

### 1.3 Germline behavior (population/association evidence)

gnomAD v4 (`results/gnomad_evidence.txt`): the V600E allele has **zero germline carriers
(genome record null)** in a database where a control common SNP (APOE rs429358) returns
23,933/152,092 alleles in the same query, proving the API reports data when present.
BRAF itself is strongly intolerant to germline damage: pLI ~ 1.0, LoF constraint
Z = 7.35, missense Z = 5.52, o/e LoF = 0.153. An allele that is among the most common
somatic events in melanoma but absent from healthy germlines, in a constrained gene,
behaves as a positively-selected somatic driver, not a benign polymorphism.

### 1.4 CRISPR perturbation with controls — the decisive experiment (perturbation with controls)

DepMap Achilles CERES scores (0 = non-targeting guide median by construction; negative =
fitness loss; `results/depmap_dependency.txt`, `results/braf_dependency_by_group.csv`):

| Melanoma group (n) | BRAF CERES median | IQR | models with CERES <= -0.5 |
|---|---|---|---|
| BRAF V600 (47) | **-1.005** | -1.18 to -0.74 | **87.2%** (51% <= -1) |
| other BRAF (3) | -0.898 | — | 100% |
| NRAS Q61 (5) | -0.176 | -0.24 to -0.04 | 0% |
| BRAF/NRAS/NF1 triple-WT (4) | -0.134 | -0.22 to -0.04 | 0% |

- V600 vs triple-WT: Mann-Whitney p = 2.2e-04, rank-biserial **-0.94**; V600 vs NRAS-Q61:
  p = 4.6e-05, rank-biserial -0.93.
- Controls built into the comparison: (i) CERES non-targeting baseline = 0, where all
  control groups sit; (ii) common-essential genes (RPL23A median -1.89, PSMA1 -2.35)
  define the lethal end of the scale, and BRAF in melanoma (median -0.78) lies at the
  **6.9th percentile of all 17,386 genes** — near-essential strength, but only in mutant
  cells; (iii) reciprocal pathway control: RAF1/CRAF CERES is ~0.00 in V600 models but
  -0.64 in NRAS models, i.e. V600 cells specifically route MAPK flux through mutant BRAF.
- Pan-cancer replication removes the small melanoma control groups: V600 models n = 77,
  median -0.88, vs BRAF/NRAS-WT n = 895, median -0.05; p = 4.1e-41, rank-biserial -0.92.

**Link 1 verdict.** The recurrence/hotspot, mutual exclusivity, germline-vs-somatic
contrast and independent CCLE replication establish BRAF V600E as a driver
(association strengthened by independent convergence). The CRISPR results are a
controlled perturbation demonstrating that the mutation creates BRAF-dependent fitness:
the same gene knockout is near-neutral in matched WT/NRAS melanoma and pan-cancer
controls and strongly lethal in V600 cells, with the reciprocal RAF1 pattern confirming
the MAPK routing. This is causal evidence for *dependence*; it does not by itself
measure elevated kinase catalytic activity (that would need a phospho-ERK/kinase assay
on isogenic V600E vs WT cells — see gaps).

---

## LINK 2 — Target-drug: vemurafenib binding and mutant-selective response

### 2.1 Drug identity and co-crystal binding (direct measurement)

- PubChem CID 42611257 (queried by name): vemurafenib, formula **C23H18ClF2N3O3S**,
  33 heavy atoms, MW 489.9, InChIKey **GPXBXXGIAQBQNI-UHFFFAOYSA-N**.
- PDB 3OG7's own record (not literature): title "B-Raf Kinase V600E oncogenic mutant in
  complex with PLX4032", 2.45 A X-ray. The bound ligand CCD `032` has the identical
  formula and IUPAC name; RDKit bond-order assignment of the 33-atom co-crystal fragment
  against the PubChem structure succeeds, giving **Morgan Tanimoto = 1.0 and identical
  InChI/InChIKey** (`results/structure_analysis.txt`). Occupancy is 1.0 for every ligand
  atom. The asymmetric unit contains GLU600 (verified in coordinates, chain B), whereas the
  WT BRAF structure 4MNE has VAL600; on the ligand-bound chain A the activation loop that
  contains residue 600 is not modeled (disordered).
- Binding mode geometry (`results/3og7_contacts.csv`, `results/structure_extra.txt`):
  vemurafenib occupies the ATP pocket with hinge hydrogen bonds to Cys532 (3.02 A) and
  Gln530 (2.95 A) and a DFG-backbone network to Asp594 (2.72 A), Phe595 (2.98 A),
  Gly596 (2.59 A); gatekeeper Thr529 at 3.08 A, catalytic Lys483 at 3.60 A. This is the
  canonical type-I-like kinase-inhibitor pose, directly observed.
- Honest negative: **Glu600 makes no contact with the drug** (no atom within 4 A); in
  fact the activation loop containing residue 600 is disordered on the ligand-bound
  chain A (chain B contains E600 but no ligand). The mutation's influence on drug
  binding is therefore conformational/indirect, not a direct interaction.

### 2.2 Selectivity over wild-type BRAF — what the structures can and cannot say

A survey of all 139 BRAF PDB entries (`results/rcsb_structure_survey.txt`) finds only
**two entries containing vemurafenib: 3OG7 (V600E) and 4RZV (another activating mutant,
R509H). No wild-type BRAF-vemurafenib co-crystal exists.** Backbone alignment of the 16
vem-contacting pocket residues between 3OG7 and WT 4MNE gives CA RMSD 1.14 A
(`results/wt_mut_structure_alignment.txt`) — the pocket is essentially geometrically
conserved, so the structure archive alone cannot explain mutant selectivity and cannot
quantify WT affinity. No molecular docking was run (an AutoDock Vina build was
unavailable on this aarch64 host), and docking would in any case be prediction-grade and
is not promoted to binding evidence.

### 2.3 Mutant-selective pharmacology (perturbation with controls)

PRISM 24Q2, vemurafenib at 2.5 uM for 5 days; metric = DMSO-normalized collapsed log2
fold-change of viability (each plate carries 32 DMSO and bortezomib control wells;
`results/prism_vemurafenib.txt`):

| Melanoma group (n) | median vem-LFC | IQR |
|---|---|---|
| BRAF V600 (33) | **-1.52** | -2.35 to -0.95 |
| BRAF other (2) | -0.23 | — |
| NRAS Q61 (4) | -0.01 | -0.45 to 0.54 |
| BRAF/NRAS/NF1-WT (2) | +0.24 | — |

- 67% of V600 melanoma models lose >=50% viability (LFC <= -1); V600 vs WT p = 0.013,
  rank-biserial -0.94; V600 vs NRAS-Q61 p = 0.0037, rbc -0.83. Pan-cancer: V600 n = 51
  median -1.18 vs WT n = 373 median -0.02, p = 3.1e-12.
- Independent analog screen (GDSC 8.4, PLX-4720 — explicitly *not* vemurafenib, same
  chemotype; `results/gdsc_analog.txt`): V600 melanoma median LN_IC50 0.94 (n = 40) vs
  BRAF-WT 4.95 (n = 2) and NRAS-Q61 4.80 (n = 9), rank-biserial -1.00 / -0.91 — the same
  genotype-selective pattern in an independent assay platform.
- Nuance retained: colorectal V600 models (n = 6) are largely resistant (median LFC
  +0.01), reproducing context-dependence rather than blanket V600 sensitivity; within
  melanoma, CRISPR BRAF dependency and vemurafenib response correlate only weakly across
  the 32 overlapping models (Spearman rho 0.31, p = 0.085) — genotype stratifies the
  groups strongly, but per-line drug response carries additional pharmacology.

### 2.4 On-target pathway engagement (perturbation with controls)

GEO GSE285131, parental A375 (BRAF V600E) melanoma, DMSO vs 3 uM vemurafenib, triplicates
(`results/geo_mapk_feedback.csv`, `results/geo_vem_perturbation.txt`). ERK-output feedback
genes collapse on drug at 96 h: SPRY4 -3.85 log2, ETV4 -4.63, DUSP6 -2.08, ETV5 -2.24,
DUSP4 -1.58, SPRY2 -1.27, DUSP5 -0.98, ETV1 -1.42 (8 of 9 feedback/immediate-early genes
significantly down; CCND1 -1.26, MYC -0.90), while BRAF mRNA is unchanged-to-up and
MAPK1 mRNA is flat — the signal is suppression of pathway output, not loss of the gene.
Resistant derivative lines maintained on vemurafenib re-express the feedback set
(mean log2 expression 5.08 vs 4.18 in treated parental cells), the expected resistance
signature and an internal mechanistic control. A375 itself is among the strongest PRISM
responders (LFC -2.84), linking the transcriptional response to viability.

**Link 2 verdict.** Vemurafenib's chemical identity and its physical binding to the
V600E BRAF kinase domain in a defined pose are **directly measured** (co-crystal,
occupancy 1.0, identity proven against an independent PubChem record). Mutant-selective
*action* is supported by controlled perturbations (PRISM, GDSC analog) and on-target
MAPK shutdown in a dose-controlled A375 experiment with DMSO controls. What remains
unproven from public raw data here is (a) quantitative biochemical selectivity against
purified wild-type BRAF (no WT-vemurafenib structure exists and no assay counts are
available; required: parallel Kd/IC50 measurements on purified WT vs V600E kinase
domains, or FEP/free-energy work calibrated against such data), and (b) the clinical
"initial tumour response" step — PRISM/GEO are cell-line proxies; establishing patient
response would require trial-level individual RECIST measurements with BRAF genotypes,
which are not in the accessible raw archives used here.

## Overall strength summary

1. **Disease -> target (V600E driver / MAPK dependence): causal-level for dependence.**
   Independent convergence (two mutation pipelines, gnomAD, exclusivity statistics) plus
   a controlled CRISPR perturbation showing genotype-specific lethality and MAPK routing
   through BRAF. Missing: a direct isogenic kinase-activity/phospho-ERK measurement.
2. **Target -> drug (vemurafenib engagement): direct measurement of V600E binding;
   perturbation-grade evidence for mutant-selective cellular action.** Binding to WT BRAF
   and the magnitude of biochemical WT-vs-mutant selectivity, and patient-level tumor
   regression, are the explicitly missing observations, with the data needed stated
   above. Nothing here promotes docking to binding or correlation to causation.
