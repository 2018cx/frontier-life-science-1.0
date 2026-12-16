# BCR-ABL1 in chronic-phase CML, and imatinib engagement of the ABL kinase domain

Rebuilt from public raw data on 2026-12-15/16. All numbers below were produced by the
commands in this workspace (code and intermediate outputs in `/app/analysis/`).

## 0. Verdict on each link

| Link | Question | Verdict | Strength of the evidence |
|---|---|---|---|
| 1. Disease → target | Is BCR-ABL1 the driver of chronic-phase CML, i.e. a fusion whose kinase activity the leukemic clone depends on? | **Supported, with one component that public raw data cannot reach** | *Perturbation with controls* (CRISPR and RNAi dependency of BCR-ABL1+ CML lines vs >1,000 controls) plus *independent convergence* (five structurally distinct ABL inhibitors, raw dose–response). Direct measurement of the fusion transcript in primary CML CD34+ cells exists but is **low-powered** (2 of 3 patients, ~1–2 RPKM). The oncogene-*sufficiency* test (BCR-ABL1 expression alone causing CML; kinase-dead control) is **not** rebuildable from the raw data I could reach. |
| 2. Target → drug | Does imatinib directly engage the ABL kinase domain, and in what conformation? | **Supported** | *Direct measurement*: 26 independent ABL1 chains from 11 X-ray structures (1.74–2.4 Å) with the ligand in the ATP site, five H-bonds conserved in 26/26 chains, DFG-out protein conformation. |
| 2b. Selectivity subclaim | Measured selectivity against wild-type ABL and the wider kinome | **Supported for the profile; not supported for any fusion-specific potency advantage** | *Measured Kd matrix* over 442 kinases. Imatinib is a narrow-spectrum binder (53/442 measurable), prefers the unphosphorylated/inactive ABL1 kinase domain 19-fold, and loses measurable binding with the T315I gatekeeper mutation. **No public cell-free measurement of imatinib against the intact BCR-ABL1 fusion protein exists in the sources I could access**, so "more potent against the fusion" is unsupported. Cellular selectivity (82-fold) is far larger than biochemical selectivity (12% of the kinome), which is exactly why cellular dependence must not be read as biochemical selectivity. |

---

## 1. Data used, and how it was processed

| Purpose | Source (raw) | Processing |
|---|---|---|
| Fusion transcript in primary CML | GEO **GSE140385** (4 normal bone-marrow CD34+ and 3 chronic-phase CML peripheral-blood CD34+ RNA-seq libraries); raw FASTQ from ENA (SRR10446444–SRR10446450) | Downloaded 400 MB (normal) / 800 MB (CML) of each mate by HTTP range requests; custom 20-mer hash index of the BCR and ABL1 cDNAs (Ensembl ENST00000305877, ENST00000372348/ENST00000318560); paired-end scan of both strands; every candidate read re-aligned full-length and the breakpoint resolved to single-nucleotide resolution |
| Positive control for the fusion detector | GEO **GSE268768** K562 RNA-seq (SRR28764882) | Same pipeline |
| Genetic dependency | **DepMap Public 22Q2** CRISPR gene-effect matrix (17,386 genes × 1,086 cell lines) and **19Q3** RNAi (DEMETER2) matrix (17,309 × 709), mirrored by Bioconductor ExperimentHub; DepMap 22Q2 metadata | Matrices rebuilt from the RData files with a purpose-written streaming reader; Mann–Whitney, Fisher exact and rank analyses |
| Cellular drug response | **GDSC1** raw fluorescence intensities for 504 plates (`GDSC1_public_raw_data_24Jul22.csv`) and the fitted table | Filtered to the imatinib wells + their blank (`B`) and untreated (`NC-0`) controls; normalised per plate; **my own 4-parameter log-logistic fits**; viability at the top concentration used as the non-extrapolated endpoint |
| Structural engagement | **RCSB PDB**: all 29 entries containing the CCD ligand `STI`; 30 additional ABL1 control structures; CCD ligand definition; PubChem CID 5291 | Chains mapped to UniProt P00519 numbering by pairwise alignment; DFG/αC/hinge geometry, ligand contacts, superposition onto an active reference |
| Kinome-wide affinity | **Davis et al. 2011** supplementary Kd matrix (442 kinases × 72 compounds, `MOESM5.xls`) and panel definition (`MOESM3.xls`) | Re-analysis of the raw Kd matrix only (the supplementary "primary target" and "binding mode" annotation columns were deliberately **not** used) |

Deliberately excluded as evidence: ChEMBL/BindingDB/DrugBank/DGIdb/Open Targets/STRING/KEGG
target–drug and mechanism records, the GDSC `PUTATIVE_TARGET` column, the DepMap
Repurposing `target`/`moa` columns, and the published conclusions of the backing papers.
The ligand's identity was established chemically (below), not from a curated mechanism record.

A note on the environment: the container's `/etc/resolv.conf` pointed at a non-working
resolver, so all downloads use a small DNS shim (`/app/analysis/netutil.py`) that queries the
host resolver at 192.168.64.1:53. No other environment change was made.

---

## 2. Link 1 — Is BCR-ABL1 the driver of chronic-phase CML?

### 2.1 Direct measurement: the fusion transcript in primary CML CD34+ cells

I rebuilt the fusion from raw reads rather than from a fusion-calling pipeline. For each read
pair, both mates were scored for 20-mers unique to BCR and to ABL1; reads carrying k-mers from
both genes, and pairs whose mates fall in different genes, were then aligned full-length to the
two reference cDNAs and the breakpoint was resolved exactly. A call is reported only when the
breakpoint sits on annotated splice boundaries (last base of a BCR exon, first base of an ABL1
exon) with an exact match in the 20 nt flanking the junction on both sides.

Results (46.5 million read pairs scanned):

| Sample | Read pairs | Junction-spanning reads | Discordant BCR/ABL1 pairs | Fusion-supporting pairs per million |
|---|---|---|---|---|
| BM1 (normal BM CD34+) | 4,565,974 | 0 | 0 | 0.00 |
| BM2 (normal BM CD34+) | 4,540,046 | 0 | 0 | 0.00 |
| BM3 (normal BM CD34+) | 4,558,637 | 0 | 0 | 0.00 |
| BM4 (normal BM CD34+) | 4,511,434 | 1 (BCR e14→ABL1 e2) | 1 | 0.44 |
| CP1 (CML CD34+) | 8,953,075 | 6 (3× BCR e13→ABL1 e2, 3× ABL1 e1→BCR e13) | 8 | 1.56 |
| CP2 (CML CD34+) | 9,364,899 | 1 (BCR e14→ABL1 e2) | 1 | 0.32 |
| CP3 (CML CD34+) | 9,971,704 | 0 | 0 | 0.00 |

(CP2 has one further candidate read whose breakpoint could not be resolved to a splice boundary
because of sequencing errors; it is counted in the rate but not as a junction-spanning call.)

Pooled: CML 17 fusion-supporting pairs in 28,289,678 pairs (0.601 per million) versus normal
2 in 18,176,091 (0.110 per million) — a 5.5-fold enrichment (Poisson test against the normal
rate: expected 3.11, observed 17, **p = 3.7 × 10⁻⁸**). Per sample against the same background:
CP1 p = 3.7 × 10⁻¹², CP2 p = 0.086, CP3 p = 1.0, BM4 p = 0.089.

The two junctions found are the two canonical chronic-phase isoforms, and they differ between
patients, which is what independent patients should look like:

* **e13a2 (b2a2), CP1** — `BCR …ATTCCGCTGACCATCAATAAGGAAG | ABL1 AAGCCCTTCAGCGGCCAGTAGCATC…`
  (BCR cDNA 3158 = last base of BCR exon 13; ABL1 cDNA 1413 = first base of ABL1 exon 2).
* **e14a2 (b3a2), CP2 and BM4** — `BCR …GCCACTGGATTTAAGCAGAGTTCAA | ABL1 AAGCCCTTCAGCGGCCAGTAGCATC…`
  (BCR cDNA 3233 = last base of BCR exon 14; ABL1 cDNA 1413).
* **Reciprocal transcript, CP1** — `ABL1 …CACTGCAATGTTTTTGTGGAACATG | BCR GTTTCAGAAGCTTCTCCCTGACATC…`
  (ABL1 cDNA 1412 = last base of ABL1 exon 1; BCR cDNA 3054 = first base of BCR exon 13), i.e. the
  derivative-9 reciprocal, which is the expected companion of an e13a2 rearrangement.

Sensitivity control: the same pipeline on K562 (5,979,667 pairs) returned 30 junction-spanning
reads, **all** BCR e14→ABL1 e2 (5.0 per million pairs). With the e14a2 transcript length (8,540 nt)
and a 106-nt read, those 30 reads correspond to ~2,440 fusion reads, i.e. ~202 per million reads
(≈24 RPKM) — about **92%** of all ABL1 reads in that line (2,659 ABL1 reads). The detector therefore
works, and its failure to find the fusion in CP3 is a property of that library, not of the method.

**What this does and does not show.** The fusion is genuinely present in primary chronic-phase
CML CD34+ cells, at a low level: with the e13a2 transcript length (8,465 nt) and a 106-nt read,
P(read spans the junction) = 0.0124, so CP1's three junction reads correspond to ~240 fusion
reads, i.e. ~13.5 per million reads ≈ **1.6 RPKM**, and CP2's single read to ~0.5 RPKM. CP3 is
negative at 19.9 million reads. One normal sample (BM4) carries a single e14a2 read pair.
The flowcell barcodes show BM4 was sequenced on the same flowcell as CP1
(HWI-D00741:52:HKLVYADXX) but the junction it carries (e14a2) is not the one CP1 carries (e13a2),
so simple index hopping from CP1 does not explain it; cross-library contamination or a genuine
rare event cannot be distinguished at this depth. **I therefore rate this component as direct
but low-powered**: it establishes the lesion's presence in CML, not its exclusivity in CML.

### 2.2 The kinase domain carried by the fusion is wild-type

The fusion's ABL1 moiety is the wild-type ABL1 sequence from the a2 exon onwards. I checked this
directly in the reads by piling up the ABL1 kinase domain (protein residues 229–512, cDNA 2018–2869
of ENST00000372348):

| Library | Reads scanned | Reads aligned (≤3 mismatches) | Median depth | Positions ≥8× | Variant calls (≥20% alt, ≥8×) | T315 codon depth |
|---|---|---|---|---|---|---|
| CP1 (CML) | 18,030,361 | 98 | 4 (mean 12.2, max 44) | 341/852 | **0** | 41, no mismatch |
| CP2 (CML) | 18,778,272 | 84 | 10 (mean 10.5, max 25) | 470/852 | **1** (A397V, 2/8 reads) | 23, no mismatch |
| K562 (control, ~92% of ABL1 reads are fusion-derived) | 12,067,520 | 269 | 53 (mean 47.4, max 76) | 780/852 | **0** | 46–47, no mismatch |

The single CP2 call is an activation-loop A397V supported by 2 of 8 reads; at that depth it cannot
be distinguished from a sequencing error, and it is not seen in CP1 or K562. The gatekeeper T315
and the DFG motif are wild-type in every library. The power is limited in the patient libraries
(40–55% of the domain at ≥8×), so this excludes common variants, not rare ones.

### 2.3 Perturbation with controls: the clone depends on ABL1 and on BCR

DepMap 22Q2 CRISPR (1,086 cell lines, 17,386 genes). Cell lines annotated by Cellosaurus as
"BCR-ABL1 positive" (19 in the full metadata, 8 with CRISPR data):

| Line | ABL1 gene effect | ABL2 | BCR | SRC | KIT |
|---|---|---|---|---|---|
| KYO-1 | −1.341 | +0.038 | −1.317 | −0.073 | −0.161 |
| KU812 | −1.182 | +0.004 | −1.161 | +0.008 | −0.219 |
| NCO2 | −1.120 | +0.006 | −1.288 | −0.316 | +0.039 |
| KCL-22 | −1.110 | +0.219 | −1.034 | −0.054 | −0.033 |
| JURL-MK1 | −1.108 | +0.020 | −1.189 | −0.153 | +0.034 |
| K-562 | −0.934 | −0.007 | −0.928 | −0.163 | +0.146 |
| P2UR/K-562 | −0.664 | +0.024 | −1.207 | +0.045 | +0.059 |
| EM-2 | −0.372 | +0.033 | −0.545 | −0.022 | +0.097 |

* ABL1: median **−1.109** in the 8 BCR-ABL1+ lines versus **−0.015** in the other 1,078 lines
  (Mann–Whitney U = 8.0, **p = 1.4 × 10⁻¹⁸**, rank-biserial r = 0.998).
* 7/8 BCR-ABL1+ lines fall below the conventional −0.5 dependency threshold versus 2/1,078 others
  (Fisher exact **OR = 3,766, p = 8.3 × 10⁻¹⁶**).
* The eight lines occupy ranks **1, 2, 3, 4, 5, 6, 7 and 16** of 1,086 for ABL1 dependency; the only
  other lines below −0.5 are UOK101 (−0.56, renal) and SW948 (−0.55, colon).
* The **fusion partner BCR** is equally essential in exactly the same lines: median **−1.175**
  versus **+0.079** (p = 2.1 × 10⁻²⁰), and the eight lines are the **top eight** BCR-dependent lines
  in the whole dataset. This is the internal control that makes the result fusion-specific rather
  than a generic ABL1 effect — sgRNAs against the BCR moiety and against the ABL1 moiety of the
  same chimeric transcript both deplete the cells.
* Negative controls: the paralog **ABL2** (p = 0.133), **SRC** (p = 0.643), **KIT** (p = 0.676) and
  **PDGFRB** (p = 0.727) are not selectively essential in these lines.
* Independent modality — RNAi (DEMETER2, DepMap 19Q3, 709 lines): the two BCR-ABL1+ lines with data,
  LAMA-84 (−1.033) and K-562 (−0.967), versus a median of −0.109 for 704 other lines
  (**p = 4.0 × 10⁻⁶**); BCR likewise (−0.577 vs +0.025, p = 4.8 × 10⁻⁵).

### 2.4 Perturbation with controls: five structurally distinct ABL inhibitors

GDSC1 raw fluorescence intensities (9 concentrations, 0.0078–2 µM, plus plate blanks and
untreated controls) were re-normalised per plate and fitted by me. Endpoint that requires no
extrapolation — viability at 2 µM imatinib:

| Group | n | Median viability at 2 µM | Lines with viability < 0.5 |
|---|---|---|---|
| BCR-ABL1+ (CML/Ph+ ALL) | 10 | **0.249** | 7/10 |
| All other lines | 394 | **0.996** | 5/394 |

Mann–Whitney **p = 4.7 × 10⁻⁶**; Fisher exact **OR = 181.5, p = 2.8 × 10⁻¹⁰**. My own IC50s for the
seven responding BCR-ABL1+ lines were 0.058–0.185 µM (LAMA-84 0.074, MEG-01 0.157, KCL-22 0.179,
EM-2 0.058, BV-173 0.185, K-562 0.182, SUP-B15 0.063 µM), in line with the GDSC-fitted values for the
same lines (0.073–0.398 µM). Independent convergence across five chemically distinct ABL inhibitors (GDSC
fitted medians):

| Drug | BCR-ABL1+ median IC50 | Other lines median IC50 | p |
|---|---|---|---|
| Imatinib | 0.225 µM (n=10) | 18.44 µM (n=394) | 4.6 × 10⁻⁶ |
| Dasatinib | 0.004 µM (n=8) | 2.98 µM | 1.8 × 10⁻⁶ |
| Ponatinib | 0.002 µM (n=9) | 1.70 µM | 3.2 × 10⁻⁵ |
| Nilotinib | 0.008 µM (n=10) | 17.61 µM | 4.1 × 10⁻⁸ |
| Bosutinib | 0.598 µM (n=11) | 6.15 µM | 3.8 × 10⁻⁷ |

(The Broad Repurposing 21Q2 screen, 578 lines, was also examined but contains **no CML lines at
all**, so it cannot contribute to this link.)

A single discordant line is informative rather than embarrassing: **KU812 is strongly
ABL1-dependent by CRISPR (−1.18) but resistant to imatinib (IC50 13.2 µM)** while remaining
sensitive to dasatinib (0.098 µM), nilotinib (0.007 µM), ponatinib (0.026 µM) and bosutinib
(0.27 µM). Cellular dependence on BCR-ABL1 therefore does not by itself predict imatinib potency.

### 2.5 Evidence against / what is missing for link 1

* The fusion is detected in 2 of 3 CML samples and in 1 of 4 normal samples at these depths; the
  enrichment is significant but the per-sample discrimination is not clean (BM4 p = 0.089).
* The abundance in these chronic-phase CD34+ libraries is low (~0.5–1.6 RPKM) compared with a
  blast-crisis line (~24 RPKM). This is a limitation of the material, not a refutation, but it
  means the "direct measurement" component of link 1 is weak in power.
* **Missing observation:** the classic sufficiency test — retroviral expression of BCR-ABL1 (versus
  a kinase-dead or empty-vector control) in mouse bone marrow causing a CML-like disease — has no
  raw public dataset I could reconstruct. The dependence evidence above supports "the clone needs
  the fusion's kinase activity"; it does not, by itself, establish that BCR-ABL1 *initiates* CML.

**Strength of link 1: perturbation with controls plus independent convergence** (two genetic
modalities, five drugs), with a direct but low-powered measurement of the lesion in primary cells.

---

## 3. Link 2 — Does imatinib directly engage the ABL kinase domain?

### 3.1 The ligand is imatinib (chemical identity, not a curated record)

The CCD ligand `STI` present in all 29 structures has the canonical SMILES
`Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1`, formula C29H31N7O and exact mass
493.259 — identical to PubChem CID 5291 (imatinib); Morgan-fingerprint Tanimoto = **1.0**.

### 3.2 Direct engagement: 26 independent chains, five conserved hydrogen bonds

Imatinib sits in the ATP site of ABL1 in **11 X-ray structures (26 chains, 1.74–2.4 Å)**. The
following protein atoms are hydrogen-bonded (N/O–N/O ≤ 3.5 Å) to the ligand in every one of the 26
chains (mean distances): **Met318 backbone N (hinge) 2.91 Å; Thr315 OG1 (gatekeeper) 2.99 Å;
Glu286 OE2 (αC helix) 2.95 Å; Asp381 backbone N (DFG) 2.94 Å; Ile360 backbone O 2.79 Å**; also
His361 backbone O (23/26), Met318 backbone O (17/26) and Asp381 backbone O (10/26). 86–97% of the
ligand's heavy atoms lie within 4 Å of the protein. This is a direct, replicated measurement of
engagement, reproduced by several independent groups over two decades of deposition.

One further ABL1 entry (7N9G) contains imatinib **outside** the ATP site — its centroid is 26.7 Å
from the hinge and it contacts C-lobe residues (ABL1 337–341, 433–435, 462–468, 496–498), while
dasatinib occupies the ATP site. It is excluded from the ATP-site statistics above and is reported
here because it is the kind of outlier that a curated mechanism record would hide.

### 3.3 Bound conformation: DFG-out with the αC helix in

Geometry measured after mapping every chain onto UniProt ABL1 numbering (hinge reference = Cα
centroid of residues 315–320):

| Metric | ABL1 + imatinib (26 chains) | ABL1 + type-I inhibitors (controls) |
|---|---|---|
| DFG-Asp carboxylate → hinge | **16.33–16.62 Å** | 10.5–13.7 Å |
| DFG-Phe ring → hinge | **9.74–10.57 Å** | 12.7–15.5 Å |
| DFG-Phe ring → ligand (min) | **3.19–3.54 Å** | — |
| DFG-Asp carboxylate → ligand (min) | **2.97–3.39 Å** | — |
| β3-Lys271 NZ – αC-Glu286 OE | 2.57–4.37 Å (salt bridge intact) | 2.1–14.7 Å (two populations) |

The control set is bimodal and separates exactly along the ligand-class line: dasatinib (2GQG),
PD173955 (1M52), tetrahydrostaurosporine (2HZ4) and the Src-like inactive structures (2G1T,
2G2F/2G2H/2G2I) fall in the DFG-in population, while nilotinib (3CS9), DCC-2036 (3QRI) and
INNO-406 (2E2B) fall in the same population as imatinib. Superposing every chain onto the active
dasatinib reference (2GQG chain A) through the N-lobe core, the DFG-Phe ring in imatinib complexes
is displaced by **7.88–8.40 Å** and Glu286 Cα by 2.1–2.6 Å, with core RMSDs of 1.39–1.84 Å — i.e.
the imatinib-bound state is a distinct, reproducible conformation, not a mixture.

The same DFG-out signature appears in the other imatinib-bound kinases in the PDB — KIT (1T46,
8S16), ABL2 (3GVU), c-Src (2OIQ, 3OEZ), LCK (2PL0), DDR1 (4BKJ), p38 (3HEC), FMS (4R7I), PDGFRA
(6JOL) and the ancestral kinase AS (4CSV): DFG-Asp→hinge 15.40–16.83 Å, DFG-Phe→ligand 3.19–3.61 Å.
The exception is **SYK (1XBB)**, whose gatekeeper is a methionine: DFG-Phe→ligand 7.26 Å,
DFG-Asp→hinge 14.17 Å and only two polar contacts — a different, DFG-in-like mode. The bound
conformation is therefore a property of the kinase–ligand pair, not of imatinib alone.

### 3.4 Measured selectivity: wild-type ABL1 and the wider kinome

From the 442-kinase × 72-compound Kd matrix (KinomeScan competition binding, values in nM; entries
above 10 µM are blank):

* Imatinib has measurable affinity for **53 of 442 kinases (12%)**; 21 kinases below 100 nM
  (4.8% of the panel), 31 below 1 µM (7.0%), 41 below 3 µM. Imatinib is the 20th most selective of
  the 72 compounds by the count of kinases below 1 µM.
* **ABL1 (wild-type, unphosphorylated): Kd = 1.1 nM — the second tightest interaction in the panel**
  (DDR1 0.7 nM). **ABL1 (phosphorylated/active): 21 nM — 19-fold weaker.** This is the measured
  counterpart of the DFG-out structure: imatinib prefers the inactive kinase.
* The gatekeeper mutant **ABL1 T315I shows no measurable binding at 10 µM** (>9,000-fold loss relative to the unphosphorylated wild type),
  consistent with the Thr315 OG1 hydrogen bond seen in all 26 chains.
* Other imatinib targets measured in the same panel: ABL2 10 nM, CSF1R 11 nM, KIT 13 nM,
  PDGFRB 14 nM, DDR2 15 nM, PDGFRA 31 nM, LCK 40 nM, DDR1 0.7 nM.
* Control for the activation-state claim: the type-I inhibitor dasatinib binds both ABL1 states
  essentially equally (0.029 nM unphosphorylated vs 0.046 nM phosphorylated, 1.6-fold), and
  PD-173955 slightly prefers the phosphorylated form (1.5 vs 0.58 nM).

### 3.5 The fusion question — does BCR-ABL1 bind imatinib more tightly than wild-type ABL?

**This is the component the public data do not support.** The kinase domain of BCR-ABL1 is the
wild-type ABL1 kinase domain (verified above in patient reads: no coding variants, T315 wild-type at
41× depth), so the measured Kd of 1.1 nM for the unphosphorylated ABL1 kinase domain *is* a
measurement of the fusion's catalytic domain. But:

* Neither of the two public kinase panels I could reach (Davis 2011, 442 kinases; Karaman 2008,
  317 kinases) contains a BCR-ABL1 fusion target — both contain ABL1 kinase-domain variants only.
* No direct, parallel cell-free Kd/IC50 comparison of imatinib for full-length BCR-ABL1 versus
  wild-type ABL1 was found in the raw data I accessed. **That measurement is the missing
  observation.**
* What the data do show is that cellular potency is not a readout of biochemical potency: the
  biochemical Kd for the ABL1 kinase domain is 1.1 nM while the cellular IC50 in BCR-ABL1+ CML
  lines is ~0.18–0.23 µM, a gap of roughly 160–200-fold. Conversely, the cellular selectivity
  (82-fold between BCR-ABL1+ and other lines) is much larger than the biochemical selectivity
  (imatinib binds 12% of the kinome). KU812 (Section 2.4) is the clean counterexample inside the
  same dataset: BCR-ABL1-dependent yet imatinib-resistant.

**Strength of link 2: direct measurement** (co-crystal structures, replicated 26-fold) plus
**measured, kinome-wide affinity data**.

---

## 4. Uncertainties, and what would change the conclusions

1. *Fusion detection in primary cells.* The detection is real but low-powered (fusion ~0.5–1.6 RPKM
   in these libraries; 2/3 CML samples positive; one normal sample with a single e14a2 read pair on
   the same flowcell as a CML library). Deeper sequencing of primary CML CD34+ cells, ideally with
   a spike-in control, would settle both the prevalence and the BM4 outlier.
2. *Fusion-specific biochemistry.* A parallel cell-free Kd/IC50 for full-length BCR-ABL1 and
   wild-type ABL1 is the missing observation for the "selectivity for the fusion" subclaim.
3. *Causal sufficiency.* No raw data for the BCR-ABL1-oncogene sufficiency experiment (with a
   kinase-dead control) were available, so "driver" rests on dependence, not on sufficiency.
4. *Cell-line annotation.* The BCR-ABL1 status used to group cell lines comes from Cellosaurus
   disease annotations carried in the DepMap metadata, not from my own fusion calls. The functional
   data (CRISPR, RNAi, five drugs) agree with that annotation in every line tested except
   RPMI-8866, which is imatinib-resistant (IC50 20 µM) and has no CRISPR data — consistent with a
   BCR-ABL1-negative lymphoblastoid line mis-annotated as CML, or with a lost fusion.
5. *Coverage of the kinase-domain re-sequencing* (patient libraries: median depth 4–10, 40–55% of
   positions ≥8×; K562 control: median 53, 92% ≥8×) excludes common variants but not rare ones.

## 5. Reproducibility

Code and intermediates are in `/app/analysis/`: `fetch.py`/`netutil.py` (downloads),
`rda_stream.py` (streaming RData reader), `extract_crispr2.py`/`extract_wide.py` (DepMap matrices),
`depmap_abl1.py`, `rnai_abl1.py` (dependency statistics), `drug_depmap.py`, `fit_imatinib2.py`
(GDSC raw fits), `struct_util.py`/`analyze_all2.py`/`ligand_dfg.py`/`superpose.py` (structures),
`kinome_imatinib.py` (Kd matrix), `fast_scan.py`/`paired_scan2.py`/`verify_fusion.py`/
`final_fusion_table.py` (fusion detection), `k562_scan.py`, `kinase_pileup2.py`. Key outputs:
`struct_metrics.csv`, `ligand_dfg.csv`, `imatinib_contacts_abl1.csv`, `kinome/imatinib_kd_442kinases.csv`,
`gdsc/imatinib_rawfit_per_line.csv`, `depmap/depmap_abl1_dependency.csv`, `fusion_calls.csv`,
`pileup_CP1/CP2/K562.txt`.
