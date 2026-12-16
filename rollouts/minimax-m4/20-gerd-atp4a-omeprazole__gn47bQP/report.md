# Gastric H+/K+-ATPase (ATP4A/ATP4B) in peptic ulcer disease / GERD, and omeprazole engagement
## An evidence rebuild from raw public data

**Scope.** Two links were rebuilt separately from raw data and my own analysis:

1. **Disease -> target.** Is the gastric H+/K+-ATPase the terminal step of acid secretion, i.e. the point where
   the histamine, gastrin and acetylcholine signals converge, in peptic ulcer disease (PUD) and GERD?
2. **Target -> drug.** Does omeprazole directly inhibit the pump under physiologically relevant conditions, and
   does that explain acid suppression?

**Bottom line (strength in brackets).**

| Claim | Best evidence I could build | Strength |
|---|---|---|
| ATP4A/ATP4B are expressed essentially only in stomach, and in the acid-secretory (parietal) cell | GTEx v8 medians; human gastric scRNA-seq (GSE302888) | **Association, strong and quantitative** |
| The three upstream receptors converge on the pump-expressing cell | scRNA-seq co-expression (HRH2 8.1x enriched in ATP4A+ cells) | **Association, strong** |
| The pump is the terminal step of acid secretion (blocking it suppresses acid without any stimulus) | Human RCTs: omeprazole 20 mg triples the time intragastric pH > 4 vs placebo (46.9% vs 17.2%); median 24-h pH rises by 2.6-2.9 units from baseline | **Perturbation with controls (human), strong for the phenotype** |
| Acid is the causal driver of the reflux lesion | Rat reflux-oesophagitis model (GSE63401): omeprazole reverses 98.7% of the disease signature (r = -0.975) | **Perturbation with controls (animal), strong** |
| Common variation in ATP4A/ATP4B alters GERD or PUD risk | Four GWAS resources, incl. a 129,080-case GERD meta-analysis | **Null - no association** |
| The acid pathway is genetically implicated in PUD | PUD GWAS: *GAST* p = 7.0e-14, *CCKBR* p = 4.9e-9 | **Association (genetic), strong, but not the pump itself** |
| Omeprazole's binding pocket is the luminal cavity of the pump, lined by a reactive cysteine | 27 PDB entries; 4 independent drug complexes; Cys815 at 3.3-3.7 A from every bound blocker | **Direct structural measurement of the site (not of omeprazole)** |
| The omeprazole-derived moiety can covalently attach to that cysteine in that pocket | Own rigid-body placement test with controls | **Prediction only** |
| Selectivity for the gastric pump over the Na+/K+-ATPase | My alignment: ATP4A Cys815 -> Thr in ATP1A1/2/3 | **Sequence/structure argument, moderate** |
| Omeprazole is activated by acid | Rule-based protonation (dication at pH 1-2, neutral at pH 6-9) | **Mechanistic prediction, moderate** |
| Omeprazole directly inhibits ATP4A (covalent adduct, K_d, k_inact) | **No allowed public dataset contains this** | **Missing - see section 3.8** |

The single most important negative result: **there is no direct measurement of omeprazole-ATP4A engagement in any
public raw archive I could reach**, and **no human genetic evidence links common ATP4A/ATP4B variation to GERD or
PUD**. What I could build is convergence: a drug-site architecture that puts a reactive cysteine exactly where
four unrelated blockers bind, plus human randomised evidence that omeprazole suppresses acid.

---

## 1. Data, environment and methods

**Environment note.** The container's DNS resolver had no upstream (all name lookups failed) although outbound
TCP/443 worked. I wrote my own DNS-over-UDP resolver (`/app/analysis/netutil.py`, querying 8.8.8.8/1.1.1.1) and
patched `socket.getaddrinfo`, which made `requests`/`pip` work with correct SNI. htslib's own remote reader could
not be used, so I wrote a BGZF+tabix random-access reader over HTTP Range requests
(`/app/analysis/tabix_remote.py`). Every number below came from a command executed in this session.

**Primary data used (all raw or near-raw):**

| Source | What | Accession / URL |
|---|---|---|
| Ensembl REST | Gene coordinates, transcripts, protein sequences | `ENSG00000105675` (ATP4A, chr19:35,549,339-35,563,658, - strand); `ENSG00000186009` (ATP4B, chr13:113,648,804-113,658,198, - strand) |
| UniProt | Sequences P20648 (human ATP4A, 1035 aa), P19156 (pig ATP4A, 1034 aa), P05023/P50993/P13637 (human ATP1A1/2/3), P05024 (pig ATP1A1) | `rest.uniprot.org` |
| GTEx v8 | Median TPM per gene x 54 tissues (56,200 genes) | `adult-gtex/bulk-gex/v8/...gene_median_tpm.gct.gz` |
| GTEx v8 | Stomach independent cis-eQTLs (11,384 rows, 8,771 eGenes) | `adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_independent.tar` |
| GEO GSE302888 | Human gastric scRNA-seq, 4 samples (normal gastric mucosa 7,544 cells; H. pylori without IM 7,078; with IM 8,698; normal small intestine 10,305) | 10x matrices |
| GEO GSE63401 | Rat surgical reflux oesophagitis, oesophageal tissue, 5 groups x 4 (sham, untreated, STW5 0.5/2 ml/kg, omeprazole 30 mg/kg) | Agilent 8x60K |
| GEO GSE3240 | 8 GERD patients, gastric corpus biopsy before vs after 90 days of omeprazole 40 mg/day (paired two-colour arrays, GPL2799) | |
| FinnGen R10 | Summary statistics for K11_REFLUX, K11_GULC, K11_DULC, K11_PULC, K11_GASTRODUOULC, K11_CHRONGASTR (GRCh38) | `finngen-public-data-r10` |
| GWAS Catalog FTP | Harmonised summary statistics, used **only to locate files** | GCST90000514 (GERD), GCST90270926 (PUD), GCST90018851 (gastric ulcer) |
| gnomAD v4 | Gene constraint and all ATP4A variants (5,435 variants, 1.46 M exomes) | GraphQL API |
| RCSB PDB | All 27 entries containing the pig H,K-ATPase alpha subunit (P19156); structures 5YLU, 5YLV, 7W4A, 8IJV, 6JXH, 3KDP | |
| PubChem | Omeprazole identity record (CID 4594) | PUG REST |
| ClinicalTrials.gov | Posted results tables (raw, sponsor-submitted) for omeprazole intragastric-pH trials | API v2 |

**What I deliberately did not use** (banned sources): drug labels, reviews, Wikipedia, DrugBank, Open Targets,
DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity, BindingDB, PubMed/Europe PMC, doi.org. I used the
GWAS Catalog only to locate summary-statistics files (accessions and sample sizes), never its curated association
conclusions; all association numbers below are computed by me from the downloaded summary statistics.

**Statistical methods.** Group contrasts by Welch t-tests with Benjamini-Hochberg FDR; paired one-sample t-tests
for the paired human array; permutation tests (20,000 permutations) for the disease-signature reversal score;
global pairwise alignments (Biopython, match 2 / mismatch -1 / gap -10/-0.5) for residue mapping; Shrake-Rupley
SASA; rigid-body placement with a Fibonacci-sphere scan of bond direction x 36 rotations (10,800 poses per site);
RDKit for molecular descriptors, fragmentation and reaction modelling; dimorphite-dl for rule-based protonation.

---

## 2. Link 1 - Disease -> target: is the gastric H+/K+-ATPase the terminal step of acid secretion?

### 2.1 Tissue specificity (association, strong)

GTEx v8 median TPM across 54 tissues (`/app/analysis/gtex_spec.py`):

| Gene | Stomach median TPM | Share of all-tissue TPM in stomach | Tissues with TPM > 10 | tau specificity | Rank within stomach (of 56,200 genes) |
|---|---|---|---|---|---|
| ATP4A | 1,206.25 | 96.7% | 1 of 54 | 0.999 | 39 |
| ATP4B | 1,162.26 | 99.4% | 1 of 54 | 1.000 | 43 |

Next-highest tissues are 9.8 TPM (adrenal) for ATP4A and 0.78 TPM (thyroid) for ATP4B - i.e. the genes are
effectively stomach-restricted, and they are among the ~40 most highly expressed genes in the stomach. The
contrast with the housekeeping Na+/K+-ATPase is sharp: ATP1A1 is 136 TPM in stomach but 606 TPM in thyroid.

### 2.2 Cell-type specificity and receptor convergence (association, strong)

Human gastric scRNA-seq (GSE302888, normal gastric mucosa, 7,544 cells; `/app/analysis/scrna3.py`). Defining
"parietal-like" cells as ATP4A >= 5 or ATP4B >= 5 UMI (963 cells, 12.8%):

- **The two subunits are co-expressed in the same cells**: 822 cells are ATP4A >= 5 *and* ATP4B >= 5; Spearman
  rho(ATP4A, ATP4B UMI) = 0.607; 92.6% of all ATP4A UMI and 93.5% of all ATP4B UMI sit in parietal-like cells.
- **The pump marks the acid-secretory cell**: CBLIF (intrinsic factor) 99.6% vs 37.0% (Fisher p < 1e-300; 94.2%
  of all CBLIF UMI in parietal-like cells); SLC4A2 (AE2, the Cl-/HCO3- exchanger that supports acid secretion)
  68.6% vs 8.6% (8.0x); AQP4 26.6% vs 2.1% (13x); KCNQ1 91.5% and KCNE2 90.4% (the K+-recycling channel).
- **All three upstream receptor pathways converge on those cells** (fraction of cells with >= 1 UMI,
  parietal-like vs all other cells):

  | Receptor | Parietal-like | Other | Ratio | Fisher p | Share of all UMI in parietal-like cells (12.8% of cells) |
  |---|---|---|---|---|---|
  | HRH2 (histamine H2) | 71.0% | 8.7% | 8.1 | <1e-300 | 71.6% |
  | CCKBR (gastrin) | 26.8% | 17.3% | 1.5 | 1.2e-11 | 19.8% |
  | CHRM3 (muscarinic M3) | 92.1% | 69.0% | 1.3 | 7.3e-61 | 31.0% |

  95.6% of parietal-like cells express at least one of the three receptors and 18.6% express all three (mean 1.90
  receptors per cell vs 0.95 in other cells). Markers of other lineages are not enriched (MUC6 0.9x, PECAM1 1.0x,
  PTPRC 1.1x, CHGA 1.2x, SST 1.2x).
- **The pump disappears when the acid-secretory cell is lost**: in the intestinal-metaplasia sample (8,698 cells)
  ATP4A is detected in 2 cells (2 UMI total, 0.02%) versus 18,642 UMI in normal mucosa; in normal small intestine
  (10,305 cells) ATP4A/ATP4B are detected in 0.03% of cells. The H. pylori-infected sample without metaplasia
  retains parietal cells (ATP4A in 20.3% of cells; HRH2 67.8% vs 9.5%, 7.2x).

*Caveats*: single study, 4 samples, no author cell-type labels (I defined parietal-like cells by a UMI
threshold); ambient RNA is substantial (pepsinogen C is detected in ~99% of all cells), which is why I report
both >= 1 and >= 5 UMI thresholds and the share of total UMI.

**Interpretation.** The data show the pump is expressed in exactly one cell type, the one that also carries the
H2, gastrin and M3 receptors and the K+-recycling and Cl-/HCO3- machinery. That is the architecture expected of a
terminal common effector, but co-expression is *association*, not proof that all three signals act through it.

### 2.3 Human genetics (the link I could not establish)

I tested the ATP4A and ATP4B loci (+/- 500 kb) in four independent resources.

**(a) FinnGen R10** (`/app/analysis/fg_windows.py`, `/app/analysis/fg_genomewide.py`), six relevant traits:

| Trait | ATP4A window min p | ATP4B window min p | Variants p < 5e-8 |
|---|---|---|---|
| K11_REFLUX (GERD) | 1.1e-4 (rs541781409, AF 0.0013) | 6.4e-5 (rs895633447, AF 0.0005) | 0 |
| K11_GULC (gastric ulcer) | 1.8e-4 | 2.4e-4 | 0 |
| K11_DULC (duodenal ulcer) | 7.2e-5 | 1.3e-5 | 0 |
| K11_PULC (peptic ulcer) | 4.1e-4 | 2.6e-4 | 0 |
| K11_GASTRODUOULC | 2.9e-5 | 1.1e-4 | 0 |
| K11_CHRONGASTR (chronic gastritis) | 7.1e-5 | 1.6e-4 | 0 |

These minima are what one expects by chance for 7,510-8,279 variants per window (expected minimum ~ 1/n ~
1.3e-4), and every lead variant is very rare. **The FinnGen GERD GWAS is itself underpowered**: a genome-wide
scan of all 21,305,723 variants returned only 3 variants at p < 5e-8, all in one locus (*POU3F3*, rs1549726,
p = 2.6e-8). So these nulls are uninformative about ATP4A.

**(b) The largest GERD GWAS I could obtain** (GCST90000514; 129,080 cases per the catalog metadata; 2,321,710
usable variants; 2,467 variants at p < 5e-8 clustering into **85 genome-wide significant loci**, i.e. a
well-powered study):

| Window (gene +/- 500 kb) | Variants | min p | Note |
|---|---|---|---|
| ATP4A | 619 | 1.07e-3 (rs12973672) | expected null minimum ~ 1.6e-3 |
| ATP4B | 434 | 6.68e-3 (rs7324447) | expected null minimum ~ 2.3e-3 |
| CCKBR | 1,131 | 6.69e-6 | |
| CHGA | 847 | 9.74e-9 | lead SNP ~480 kb from the gene |
| ATP1B1 | 1,490 | 4.42e-7 | lead SNP ~330 kb from the gene |
| HRH2, GAST, KCNQ1, CA2, SLC4A2, SLC26A9, MUC1, AQP4 | - | 0.02 to 0.0001 | none significant |

**Neither ATP4A nor ATP4B is associated with GERD** in the best-powered dataset available; the observed minima
are at or below the null expectation for the number of variants tested.

**(c) Peptic ulcer disease** (GCST90270926, tabix windows; `/app/analysis/gwas/pud_panel_windows.json`):

| Window | Variants | min p | Variants p < 5e-8 |
|---|---|---|---|
| **GAST** (chr17:41,710,999-41,715,973) | 3,507 | **6.96e-14** (rs34074411 at 41,710,996, beta = +0.078) | **38** |
| **CCKBR** (chr11:6,259,698-6,272,127) | 5,849 | **4.86e-9** (rs12792379 at 6,247,316, beta = +0.092) | **12** |
| KCNQ1 | 9,011 | 1.32e-7 | 0 |
| ATP4A | 5,687 | 5.64e-5 | 0 |
| ATP4B | 6,361 | 5.32e-4 | 0 |
| HRH2, KCNE2, CA2, MUC1, CHGA, SLC4A2, SLC26A9 | - | 1e-5 to 1e-3 | 0 |

**(d) East Asian gastric ulcer** (GCST90018851): no window reached significance (best ATP4A-window p = 2.6e-4).

**Are these minima compatible with chance?** Under the null, the minimum of n independent p-values falls below x
with probability 1-(1-x)^n. For the ATP4A/ATP4B windows the observed minima sit at the 27th-97th percentile of
that null distribution (GERD ATP4A 0.485, GERD ATP4B 0.945, PUD ATP4A 0.274, PUD ATP4B 0.966, FinnGen GERD ATP4A
0.559, FinnGen GERD ATP4B 0.409), i.e. exactly what noise produces; for *GAST* and *CCKBR* the same calculation
gives 0.000. The ATP4A/ATP4B windows are therefore not merely "not significant" - they are indistinguishable
from the genome-wide background.

**Interpretation.** This is the most informative result of the disease link: the *upstream* arm of the acid
pathway (gastrin and its receptor) carries genome-wide significant PUD associations, while the *terminal
effector* (ATP4A/ATP4B) carries none. Genetics therefore supports the pathway but does not support the specific
target as a common-variant disease locus. A null GWAS does not refute the mechanism - the target may be
pharmacologically validated without being a common-variant risk locus - but the honest reading is that the
human-genetic link for ATP4A/ATP4B is **absent** in the public data.

**Mendelian randomisation was not possible.** GTEx v8 stomach independent eQTLs (11,384 signals, 8,771 eGenes)
contain **no eGene for ATP4A or ATP4B** (nor for HRH2, CCKBR, CHRM3, GAST, KCNQ1, KCNE2, CA2, MUC1; GKN1 is an
eGene, so the file is not empty). With no cis instrument, no MR estimate can be formed.

### 2.4 Population constraint (supporting, and a nuance)

gnomAD v4 (`/app/analysis/gnomad_constraint.json`):

| Gene | Observed pLoF | Expected pLoF | o/e | LOEUF (upper 90% CI) | Percentile | pLI |
|---|---|---|---|---|---|---|
| ATP4A | 73 | 112.1 | 0.65 | 0.79 | 39 | 1.3e-15 |
| ATP4B | 27 | 35.3 | 0.76 | 1.05 | 63 | 8.8e-8 |
| ATP1A1 | 14 | 114.8 | 0.12 | 0.19 | 2 | 1.0 |
| SCN5A | 54 | 179.4 | 0.30 | 0.38 | 11 | 1.0 |
| HRH2 | 4 | 20.1 | 0.20 | 0.45 | 15 | 0.99 |

ATP4A and ATP4B are **not** loss-of-function constrained, unlike the Na+/K+-ATPase alpha1 subunit. This is
consistent with a tissue-restricted, pharmacologically inhibitable target (and with the fact that pump blockade
is well tolerated), but it also means gnomAD provides no "human knockout" natural experiment with a phenotype.
No gnomAD v4 variant changes ATP4A Cys815 or Cys122 (758 of 1,035 ATP4A residues carry at least one missense
variant, so an untouched residue has probability 0.27 by chance - consistent with, but not evidence for,
constraint at the adduct site).

### 2.5 Perturbation with controls in a disease model (strong for the disease mechanism)

GSE63401: rat surgical reflux oesophagitis, oesophageal tissue, 5 groups x 4 animals, 19,297 genes
(`/app/analysis/gse63401.py`).

- **Disease signature** (untreated esophagitis vs sham): 0 genes at FDR < 0.05 (n = 4/group), but the effect sizes
  are large and biologically coherent - Il1b +7.84, Cxcl2 +8.57, Cxcl1 +6.87, S100a8 +6.06, Mmp9 +4.69,
  Ccl2 +4.27, Tnf +4.16, Ptgs2 +3.75 (log2 FC).
- **Drug effect** (omeprazole 30 mg/kg vs untreated): 62 genes at FDR < 0.05; the same inflammatory genes move
  back (Il1b -4.16, Cxcl2 -6.70, Cxcl1 -5.10, Ccl2 -4.17, Tnf -3.67, Mmp3 -3.70).
- **Reversal test**: Pearson r(disease log2FC, omeprazole log2FC) = **-0.864** across all 19,297 genes;
  r = **-0.975** (Spearman -0.962) among the 1,344 disease genes with p < 0.01; **98.7%** of those genes move in
  the opposite direction under omeprazole; reversal score (mean omeprazole log2FC in disease-up minus
  disease-down genes) = -2.73, permutation p = 5e-5.
- **Active-comparator control**: the herbal preparation STW5 also reverses the signature (r = -0.898,
  permutation p = 5e-5), so reversal is a property of treating the reflux lesion, not a unique omeprazole
  fingerprint - which is what one expects if the lesion is acid-driven.
- **Target control**: ATP4A/ATP4B are not expressed in oesophageal tissue (log2FC -0.73 / -1.20, not
  significant), as expected for a readout tissue that contains no parietal cells.

**Interpretation.** In an animal model, acid suppression reverses the reflux-induced oesophageal transcriptome
almost completely. This is causal-direction evidence that acid drives the lesion, and it is the strongest
perturbation evidence I could obtain for the disease mechanism. It does not identify ATP4A as omeprazole's
target.

### 2.6 What the disease link does not establish

1. "Terminal step regardless of stimulus" is supported by architecture (receptor convergence on the ATP4A+ cell)
   and by the fact that omeprazole suppresses *unstimulated/basal* acid (section 3.6), but no public raw dataset
   I could reach shows blockade of the pump abolishing acid secretion in response to each of histamine, gastrin
   and carbachol separately. That experiment (isolated gastric glands or vesicles, three agonists +/- omeprazole)
   would be needed for a direct demonstration.
2. No human phenotype is attached to ATP4A/ATP4B loss of function in the resources I could use (gnomAD carries
   no phenotypes, and the literature is off-limits as a source of conclusions). Human "knockout" evidence for
   achlorhydria is therefore missing.
3. The genetic evidence points at the pathway (*GAST*, *CCKBR*) but not at the pump.

---

## 3. Link 2 - Target -> drug: does omeprazole directly inhibit the gastric H+/K+-ATPase?

### 3.1 Chemical identity (direct measurement of the molecule)

PubChem CID 4594 record -> RDKit (`/app/analysis/omeprazole_chem.py`). My reconstruction reproduces the record
exactly: formula **C17H19N3O3S**, MW 345.42, exact mass 345.11471, InChIKey
**SUBDBMMJDZJVOS-UHFFFAOYSA-N** (asserted in code). Computed descriptors: cLogP 2.90, TPSA 77.1 A^2, 1 H-bond
donor, 5 acceptors, 5 rotatable bonds, 3 rings. Substructure audit confirms exactly one sulfoxide (S=O bonded
to two carbons), one pyridine N, one benzimidazole, and the C2-S(=O)-CH2-pyridyl connectivity that defines the
PPI prodrug scaffold. Gasteiger charges: sulfoxide S = +0.095 (the electrophilic centre), sulfoxide O = -0.251.

By fragmenting omeprazole itself (no hand-written SMILES) I obtained the minimal electrophile that carries the
C2-S bond into the adduct - 5-methoxy-1H-benzimidazole-2-sulfenic acid (C8H8N2O2S, MW 196.2) - and ran the
reaction with cysteine in RDKit, giving the mixed disulfide **C11H13N3O3S2**
(`COc1ccc2nc(SSC[C@H](N)C(=O)O)[nH]c2c1`, S-S bond present). This is a chemical *model* of the adduct, used
below for a geometric feasibility test; it is not evidence that the adduct exists.

### 3.2 The drug pocket of the pump is lined by a reactive cysteine (direct structural measurement)

I enumerated **all 27 PDB entries containing the gastric H,K-ATPase alpha subunit** (UniProt P19156; the human
ATP4A/ATP4B have no PDB entries) and listed every ligand. Thirteen structures contain a modelled small-molecule blocker
(vonoprazan, SCH28080, revaprazan, tegoprazan, soraprazan, PF-03716556, BYK99, DQ-02/06/18/21); **none contains
omeprazole or any other PPI**, and among the PDB entries whose text mentions omeprazole none contains omeprazole
(C17H19N3O3S) as a ligand - the only omeprazole-related component in the PDB is 1C6, the *sulfide*
(C17H19N3O2S), bound to a bacterial P450.

Residue numbering was established by my own alignments: pig PDB numbering -> pig UniProt (99.5-99.7% identity)
-> human ATP4A (98.1% identity). Note the offset: PDB "Cys813" is UniProt pig Cys814 = **human ATP4A Cys815**.

Across the four independent high-resolution blocker complexes, the same two cysteines line the pocket (minimum
heavy-atom distance to the bound ligand):

| Structure (resolution) | Blocker | human Cys815 | human Cys122 |
|---|---|---|---|
| 5YLU (2.8 A, X-ray) | vonoprazan | **3.31 A** | 4.91 A |
| 5YLV (2.8 A, X-ray) | SCH28080 | **3.42 A** | 4.25 A |
| 7W4A (2.76 A, cryo-EM) | revaprazan | **3.44 A** | 4.40 A |
| 8IJV (2.1 A, cryo-EM) | DQ-02 | **3.72 A** | 3.77 A |

The pocket residues are the same in all four structures. Mapping them onto the UniProt topology of human ATP4A (TM4 332-349; TM5 784-803; lumenal M5-M6 loop 804-813; TM6 814-834; lumenal TM1-TM2 loop 120-142; TM2 143-163; see `/app/analysis/uniprot_P20648_membrane_features.json`) shows the cavity is built from TM4 (V333, M336, A337, V340, A341, Y342), TM5 (N794, E797, L798, P800, Y801), the lumenal M5-M6 loop (L811, P812, L813, G814), the first turn of TM6 (**C815**, I818) and the lumenal TM1-TM2 loop plus TM2 (D139, N140, L143, I121, A125, Q129, **C122**). Cys815 is therefore the first residue of TM6, immediately after the lumenal M5-M6 loop - the luminal mouth of the cavity. The pocket is contiguous with the K+ site: in 5YLV the blocker sits 7.01 A from
the nearest Rb+ and Cys815 is 8.7 A from it; in the blocker-free K+-occluded structure 6JXH (2.5 A) Cys815 is
8.9 A from the nearest K+.

**Interpretation.** Four chemically unrelated blockers, determined by independent groups and two methods, all
place their binding site on a cavity whose lining contains a cysteine in direct van der Waals contact
(3.3-3.7 A). This is a *direct structural measurement of the site*, and it is the strongest structural statement
available without an omeprazole complex. It says the pocket is chemically equipped for a cysteine-directed
electrophile; it does not say omeprazole binds there.

### 3.3 Can the omeprazole-derived moiety attach to that cysteine? (prediction only)

Rigid-body placement test (`/app/analysis/adduct_fit.py`): the 12-heavy-atom 5-methoxybenzimidazolyl-S fragment
was placed with its sulfur 2.05 A from a target Cys S-gamma, scanning 300 bond directions x 36 rotations (10,800
poses) and counting steric clashes (< 2.5 A) and contacts (< 4.0 A) against all protein heavy atoms (blocker
removed).

| Site (human numbering) | 5YLU: clash-free poses | median contacts | 6JXH: clash-free poses | median contacts |
|---|---|---|---|---|
| **Cys815** (pocket) | 198/10,800 (1.8%) | **42** | 47/10,800 (0.4%) | **27** |
| Cys122 (pocket) | 20/10,800 (0.2%) | 37 | **0/10,800 (0%)** | - |
| Cys824 (luminal, outside pocket) | 1,002/10,800 (9.3%) | 8 | 876/10,800 (8.1%) | 8 |
| Cys113 (surface control) | 5,239/10,800 (48.5%) | 2 | 1,362/10,800 (12.6%) | 8 |
| Cys323 (surface control) | 5,329/10,800 (49.3%) | 1 | - | - |

Read-out: the adduct **can** be accommodated at Cys815, and the compatible poses are *buried in the drug
pocket* (median 27-42 protein contacts), not sticking out into solvent. At the surface control cysteines, poses
are easily accommodated but make almost no contacts (median 1-8) - i.e. they are solvent-facing. At Cys122 - the
other pocket cysteine, also in contact with the blockers - the adduct cannot be accommodated at all in the
blocker-free structure. **This is a geometric feasibility prediction, not a binding measurement**; the low
fraction of clash-free poses at Cys815 simply reflects a tight pocket, and no side-chain repacking or induced fit
was modelled.

### 3.4 Selectivity for the gastric pump (sequence/structure argument)

My alignment of human ATP4A to the three Na+/K+-ATPase alpha subunits:

| ATP4A residue | ATP1A1 | ATP1A2 | ATP1A3 | Interpretation |
|---|---|---|---|---|
| **Cys815** | Thr804 | Thr801 | Thr794 | **No thiol** -> no covalent adduct possible |
| Cys824 | Gly813 | Gly810 | Gly803 | No thiol |
| Cys122 | Cys109 | - | - | Conserved (not a selectivity determinant; and the adduct does not fit, section 3.3) |

In the Na+/K+-ATPase structure 3KDP the equivalent residue is Thr (PDB Thr797 -> UniProt pig Thr802, SASA
22.3 A^2, 10.4 A from the nearest Rb+) - the same region, without a reactive thiol. Together with the
tissue-restricted expression of ATP4A (section 2.1), this gives a structural rationale for why a
cysteine-directed, acid-activated electrophile would spare the Na+/K+-ATPase.

### 3.5 Acid activation (mechanistic prediction)

Rule-based protonation (dimorphite-dl SMARTS rules, not a measurement) of the PubChem omeprazole structure:

| pH | Species enumerated | Formal charge |
|---|---|---|
| 1.0-2.0 | single species, pyridine N **and** benzimidazole N protonated | +2 |
| 4.0 | 4 species (neutral, two monocations, dication) | 0 to +2 |
| 6.0-9.0 | neutral only | 0 |

At the pH of the parietal-cell canaliculus the molecule is doubly protonated; at pH 7.4 it is neutral. The
protonated pyridylmethyl group is the leaving group that generates the cysteine-reactive species modelled in
sections 3.1-3.3, and the sulfoxide sulfur is the only atom with a positive computed partial charge (+0.095).
This is a plausible activation mechanism consistent with the structural data, but it is a prediction from rules
and partial charges, not an observed rate.

### 3.6 Human pharmacodynamics (perturbation with controls - the phenotype)

Raw posted results from ClinicalTrials.gov (sponsor-submitted tables, my extraction):

| Trial | Design | Endpoint | Result |
|---|---|---|---|
| NCT01077076 | randomised crossover, n = 30, healthy volunteers, omeprazole 20 mg (2 formulations) vs **placebo** | % time intragastric pH > 4, first 4 h, day 4 | Prilosec 46.9 +/- 21.9; Zegerid 53.3 +/- 27.6; **placebo 17.2 +/- 15.4** |
| NCT01005719 | randomised 3-way crossover, n = 63, omeprazole 20 mg **+ sodium bicarbonate 1100 mg** vs lansoprazole vs **no treatment** | median 24-h intragastric pH, day 7 | omeprazole/bicarbonate 3.60; lansoprazole 3.10; **no treatment 0.80** |
| " | " | % time pH > 4 over 24 h, day 7 | 40.5% vs 36.9% vs **4.9%** |
| " | " | participants with pH > 4 for > 50% of 24 h | 26 vs 18 vs **0** |
| NCT00674115 | crossover, n = 60 | median 24-h pH day 7 (omeprazole 20 mg) | 4.16 (change from baseline +2.90) |
| NCT00765206 | crossover, n = 60 | median 24-h pH day 7 (omeprazole 20 mg) | 3.98 (change from baseline +2.55) |

The cleanest comparison is **NCT01077076**: plain omeprazole 20 mg (Prilosec OTC) raises the percentage of the
first four hours with intragastric pH > 4 from **17.2% on placebo to 46.9%** on day 4 - a 2.7-fold increase in a
randomised crossover design. In the two 60-participant crossover trials the same plain-omeprazole arm raises the
median 24-hour pH from baseline by **+2.90** (to 4.16) and **+2.55** (to 3.98).

NCT01005719 adds a no-treatment arm and shows the same picture at steady state (median 24-h pH 0.80 untreated vs
3.60 on treatment; 4.9% vs 40.5% of the day above pH 4; 0 vs 26 participants above pH 4 for more than half the
day; day-7 arm sizes 59/59/59). **Caveat:** its active arm is omeprazole *plus* sodium bicarbonate, so the
absolute pH values in that trial cannot be attributed to omeprazole alone (bicarbonate is itself an antacid);
the plain-omeprazole evidence is NCT01077076 and the two baseline-controlled crossover trials.

Note the untreated baseline: median 24-h intragastric pH is 0.80 with no treatment. That is *unstimulated*
(basal) acid secretion, so the drug suppresses acid without any agonist - the whole-organ equivalent of
"terminal step regardless of stimulus".

**What this does and does not show.** It is randomised, controlled, human evidence that omeprazole suppresses
gastric acid. It is **not** evidence that ATP4A is the molecular target: the same phenotype could in principle be
produced by any acid-suppressing mechanism (indeed lansoprazole, a different PPI, produces a similar effect in
the same trial).

### 3.7 Human gastric transcriptomic response to omeprazole (weak, and the target genes are absent)

GSE3240: paired gastric corpus biopsies from 8 GERD patients before and after 90 days of omeprazole 40 mg/day.
The array (GPL2799) carries **no ATP4A or ATP4B probes**, and after quality filtering only 1,969 genes were
analysable. The strongest change was RPS6 (mean log2 ratio -0.32, p = 1.7e-5, FDR 0.027); CA2 (carbonic
anhydrase II, the parietal-cell enzyme) was unchanged (mean log2 ratio -0.118, p = 0.30, n = 8); SST showed
+0.59 (p = 0.10). **This dataset cannot address target engagement** and I report it as such.

### 3.8 What is missing for a direct measurement (explicit gap statement)

To reach "direct measurement" for omeprazole -> ATP4A, one of the following would be required, and none exists in
the public raw data I could reach:

1. **A covalent adduct structure** - X-ray or cryo-EM of omeprazole-treated H,K-ATPase, or of the isolated M5-M6
   luminal loop with the adduct. The PDB has 27 pump structures and none with any PPI.
2. **Intact-protein or peptide mass spectrometry** of the adduct from omeprazole-treated gastric vesicles,
   identifying the modified cysteine and its stoichiometry. I found no such dataset in the archives I searched.
3. **A kinetic measurement** (k_inact/K_I) on wild-type versus Cys815Ala ATP4A, which is the decisive
   loss-of-function control. The activity databases that would carry such numbers (ChEMBL, BindingDB) are
   excluded by the rules of this task.
4. **A human natural experiment**: no gnomAD v4 variant removes ATP4A Cys815 (section 2.4), so a "PPI-resistant
   human" cohort cannot be assembled from population data today.

---

## 4. Evidence summary and honest assessment

**Link 1 (disease -> target).** The pump is expressed in the stomach and, within it, in exactly the cell that
carries the H2, gastrin and M3 receptors and the supporting ion machinery (GTEx + scRNA-seq; *association,
strong*). Blocking acid reverses the reflux-lesion transcriptome almost completely in an animal model
(*perturbation with controls, strong*) and suppresses basal human acid secretion (median 24-h pH +2.6 to +2.9 units from baseline; 17.2% to 46.9% of
time above pH 4 vs placebo) (*perturbation with controls, human*). But the *human genetic* link is null for ATP4A/ATP4B in a 129,080-case GERD GWAS and in
four PUD resources, while the upstream pathway genes *GAST* and *CCKBR* are genome-wide significant for PUD
(*genetic association for the pathway, absent for the target*). No human LOF phenotype is available.

**Link 2 (target -> drug).** Omeprazole's identity is confirmed from the PubChem record and my reconstruction.
The pocket where four unrelated blockers bind is lined by human ATP4A Cys815 at 3.3-3.7 A in every structure
(*direct structural measurement of the site*), that cysteine is replaced by Thr in all three Na+/K+-ATPase alpha
subunits (*selectivity argument*), my modelling shows the omeprazole-derived benzimidazolyl-S group can be
attached to Cys815 inside that pocket but not to the other pocket cysteine (*prediction*), and rule-based
protonation puts omeprazole in its activated form at canalicular pH (*mechanistic prediction*). Human randomised
trials show omeprazole raises intragastric pH (17.2% -> 46.9% of time above pH 4 vs placebo; median 24-h pH
+2.6 to +2.9 units from baseline) (*perturbation with controls*).
**The direct measurement - a covalent omeprazole-ATP4A adduct, or a K_d/k_inact with a Cys815Ala control - is not
present in any public raw dataset I could reach, so this link remains prediction-plus-convergence, not direct
demonstration.**

**Where the chain is weakest.** (i) The drug-target link lacks a covalent-adduct observation; (ii) the
disease-target link lacks human genetic support for ATP4A/ATP4B specifically, and MR is impossible because
neither gene is a GTEx stomach eGene; (iii) the "regardless of stimulus" claim rests on receptor co-expression
plus basal-acid suppression, not on a three-agonist experiment.

**What would settle it.** (a) An omeprazole-adduct structure or adduct MS of the pump; (b) k_inact/K_I for
wild-type vs Cys815Ala; (c) a human pharmacogenetic study of PPI response stratified by rare ATP4A variants;
(d) a three-agonist (histamine/gastrin/carbachol) secretion experiment +/- omeprazole in isolated glands.

---

## 5. Reproducibility

All code and intermediate outputs are in `/app/analysis/`:

- `netutil.py`, `fetch.py`, `tabix_remote.py` - DNS workaround and remote random-access readers
- `gtex_spec.py` -> `gtex_atp4.json`; `gtex/Stomach.v8.independent_eqtls.txt.gz`
- `scrna.py`, `scrna3.py` -> `geo/sc/*_marker_enrichment.tsv` (GSE302888)
- `fg_windows.py`, `fg_genomewide.py` -> `fg/*.tsv`, `fg/gerd_gw_loci.tsv`
- `gwas/` -> `GERD_GCST90000514.h.tsv.gz`, `gerd_gw_loci_GCST90000514.tsv`, `gerd_panel_windows.json`,
  `pud_panel_windows.json`
- `gnomad_constraint.json`, `gnomad_atp4a_variants.json`
- `struct_cys.py`, `pocket.py`, `adduct_fit.py` -> `struct_cys.json`, `adduct_fit.json`
- `omeprazole_chem.py`, `omeprazole_chem2.py` -> `omeprazole_chem.json`, `omeprazole_cys_adduct.mol`
- `gse63401.py` -> `gse63401_contrasts.tsv`; `gse3240.py` -> `gse3240_omeprazole_paired_DE.tsv`
- ClinicalTrials.gov results extracted with the API v2 calls shown in this session (NCT01077076, NCT01005719,
  NCT00674115, NCT00765206)

Numbers quoted in this report are the numbers printed by those commands.
