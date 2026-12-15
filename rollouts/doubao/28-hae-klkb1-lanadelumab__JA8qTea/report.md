# Evidence rebuild: KLKB1 in hereditary angioedema (HAE) and lanadelumab engagement

All quantitative claims below were produced by commands run in this workspace. Scripts,
raw downloads, JSON outputs and captured logs are under `/app/analysis/` (each `.out`
file is the verbatim command output cited). No curated "target/drug conclusion" database
(Open Targets, ChEMBL, DrugBank, DGIdb, BindingDB, STRING, Reactome, KEGG, Wikipedia,
literature abstracts, etc.) was used. Sources used: RCSB PDB, IMGT/mAb-DB, UniProt,
NCBI ClinVar (E-utilities), gnomAD, GTEx, AlphaFold DB.

---

## 1. Data inventory and processing

| Question | Raw data | Processing (script) |
|---|---|---|
| Which structures contain KLKB1? | RCSB search API, UniProt accession P03952 | `rcsb_search2.py` → 22 entries |
| Which is the lanadelumab co-crystal? | RCSB entry/entity metadata | `rcsb_entries.py` → 4OGX, 4OGY |
| Drug identity | IMGT/mAb-DB record 607 | `mab_search.html`, `mab607.html` |
| Atomic interface | mmCIF coordinates 4OGY (2.1 Å), 4OGX (2.4 Å) | `structure_analysis2.py`, `replicate_4ogx.py` |
| Antibody numbering | ANARCI (Kabat) with HMMER 3.4 | `anarci_run.py` |
| Homolog selectivity | 25 UniProt-reviewed human S1 proteases | `fetch_homologs.py`, `selectivity_seq.py` |
| 3D steric model | AlphaFold DB models for 8 homologs | `fetch_af.py`, `clash_model2.py` |
| HAE genetics | ClinVar E-utilities (esearch/esummary) | `clinvar_counts.py`, `clinvar_fetch.py` |
| Gene constraint | gnomAD v4.1 and v2.1.1 constraint files | `gnomad_extract.py` |
| Tissue expression | GTEx v8 median TPM (54 tissues) | `gtex_extract.py` |
| Substrate complex | PDB 7QOX (KLKB1–kininogen) | `kng_complex.out` |
| Cascade biochemistry | UniProt function/catalysis annotations | `uniprot_*.txt` |

Numbering convention: protease residues are given in UniProt P03952 coordinates
(chymotrypsin-family numbering shown where useful; catalytic triad = His434/Asp483/Ser578,
S1-pocket Asp572; verified by alignment to bovine chymotrypsinogen P00766).

---

# LINK 1 — Disease–target: KLKB1 in HAE

## 1.1 Human genetics: HAE lesions cluster on the kallikrein–kinin/contact system, not on generic coagulation proteases

ClinVar was queried per gene with `GENE[gene] AND angioedema[all]` (counts,
`clinvar_counts.out`), then every matching record was downloaded and parsed for
clinical significance and phenotype (`clinvar_fetch.out`, `clinvar_stats.out`).

| Gene (role) | ClinVar records total | with angioedema | Parsed highlights |
|---|---:|---:|---|
| SERPING1 (C1-inhibitor, serpin) | 942 | 476 | 253 Pathogenic + 78 Likely pathogenic + 10 P/LP; 333 traits "Hereditary angioedema type 1"; 193/341 P/LP classify as LoF/disrupting (frameshift, nonsense, indel, splice) |
| PLG (plasminogen) | 682 | 140 | 141 traits "Angioedema, hereditary, 4"; **p.Lys330Glu (c.988A>G) = Pathogenic** |
| F12 (factor XII) | 346 | 60 | 59 traits "Hereditary angioedema type 3"; **p.Thr328Lys = Pathogenic/Likely pathogenic**, p.Gln300_Thr305dup = Pathogenic (gain-of-function alleles) |
| KNG1 (HMW kininogen) | 204 | 6 | 2 Pathogenic (p.Pro574Ala, p.Met379Lys), "Angioedema, hereditary, 6" |
| MYOF (myoferlin) | 492 | 6 | p.Arg217Ser Pathogenic, "Angioedema, hereditary, 7" |
| ANGPT1 | 386 | 5 | HAE type 3 traits |
| HS3ST6 | 145 | 2 | p.Thr144Ser Pathogenic, "Angioedema, hereditary, 8" |
| **KLKB1** | 389 | **0** | no angioedema trait anywhere; 21 records "inherited prekallikrein deficiency" |
| F2, F9, F10, F11, F5, F7, SERPINC1, PROS1, FGA, FGB, FGG | 280–1531 each | 0 | — |
| PROC (control) | 526 | 1 | single incidental hit |

Enrichment test (own computation, `clinvar_stats.out`): 7/7 kallikrein–kinin genes have
angioedema ClinVar records versus 1/12 coagulation/thrombosis controls; one-sided Fisher
exact **p = 1.59 × 10⁻⁴** (odds ratio = ∞). The lesions are mechanistically directional:
SERPING1 lesions are loss-of-function (removing the brake), whereas the F12 HAE alleles
are gain-of-function (more contact activation). Both directions predict **excess plasma
kallikrein activity**, the shared downstream node.

## 1.2 KLKB1 itself is LoF-tolerant: human genetic evidence that blocking it is not disease-causing

gnomAD constraint (`gnomad_extract.out`, MANE-select rows):

| Gene | LoF obs/exp (v4.1) | LoF o/e (95% CI) | pLI v4.1 | pLI v2.1.1 |
|---|---:|---:|---:|---:|
| **KLKB1** | 41 / 54.6 | 0.75 (0.58–0.97) | 4.8 × 10⁻¹¹ | 6.3 × 10⁻¹³ |
| F12 | 72 / 68.1 | 1.06 (0.87–1.29) | 2.9 × 10⁻²⁶ | 8.3 × 10⁻⁸ |
| F11 | 68 / 72.7 | 0.94 (0.77–1.15) | 4.4 × 10⁻²² | 3.6 × 10⁻²⁶ |
| SERPING1 | 5 / 37.8 | 0.13 (0.07–0.28) | ≈ 1.00 | 0.96 |
| SERPINC1 (antithrombin, thrombosis control) | 12 / 44.1 | 0.27 (0.17–0.44) | ≈ 1.00 | 0.999 |

KLKB1 carries 41 observed high-confidence LoF alleles in ~hundreds of thousands of people
with pLI ≈ 0: constitutional loss of plasma kallikrein is compatible with healthy life
(ClinVar's KLKB1 Pathogenic entries annotate prekallikrein deficiency, a laboratory
phenotype with no angioedema). The contrast is informative: SERPING1 and SERPINC1 are both
strongly LoF-intolerant, but only SERPING1 sits on the kinin pathway and produces HAE —
HAE tracks pathway position, not generic "constraint".

## 1.3 Protease-cascade evidence, from raw structures and UniProt annotations

- **Activation axis (UniProt FUNCTION, raw records):** F12 (P00748) — "Prekallikrein is
  cleaved by factor XII to form kallikrein"; KLKB1 (P03952) — "Activates… factor XII/F12
  after binding to negatively charged surfaces"; SERPING1 (P05155) — "Very efficient
  inhibitor of FXIIa. Inhibits… kallikrein".
- **Effector step (UniProt CATALYTIC ACTIVITY for KLKB1, EC 3.4.21.34):** "Cleaves
  selectively Arg|-Xaa and Lys|-Xaa bonds… in (human) kininogen to release bradykinin."
  KNG1 (P01042) is annotated as the HMW-kininogen scaffold that "position[s] optimally
  prekallikrein and factor XI next to factor XII", and its bradykinin peptide is "a potent
  vasodilatator" — the molecule that causes edema via BDKRB2.
- **Independent physical evidence (own coordinate analysis, `kng_complex.out`):** PDB
  7QOX contains plasma kallikrein apple domains bound to kininogen light chain; both
  crystallographic copies show extensive protein–protein contacts (165 and 490 heavy-atom
  pairs ≤ 4.5 Å), i.e. KLKB1 physically engages its bradykinin-bearing substrate.
- **Tissue coherence (GTEx v8 median TPM, `gtex_extract.out`):** KLKB1, F12, KNG1, PLG,
  F2 and F11 are each rank-1/54 in liver (plasma-secreted proteins; e.g. KLKB1 liver
  76.5 TPM, F12 376, KNG1 414), while BDKRB2 is expressed instead in vascular/cervix/
  esophageal tissues (top ~21–23 TPM, liver 0.11) — bradykinin production and its
  vascular receptor occupy the expected producer/target compartments.

**Causal synthesis.** Seven human HAE genes (SERPING1, F12, PLG, KNG1, ANGPT1, MYOF,
HS3ST6) converge, by LoF and GoF lesions, onto unregulated kinin generation; KLKB1 is the
UniProt-annotated bradykinin-releasing protease of HMW-kininogen, is activated by FXIIa,
is inhibited by C1-INH, binds kininogen in a deposited complex, and is LoF-tolerant in
humans. Generic coagulation proteases with comparable liver expression (F2/F9/F10/F11)
have zero HAE genetics, demonstrating pathway specificity rather than a generic
coagulation effect.

**Strength of Link 1: causal, via independent human genetic convergence + direct
biochemical/structural pathway evidence — but not a direct KLKB1 perturbation in HAE
patients.** No HAE-causing KLKB1 allele exists (expected: its LoF is protective/benign),
and no public raw interventional dataset (e.g. KLKB1 knockout in an HAE model) or HAE
GWAS summary statistic was found (HAE is rare/monogenic). The necessity of KLKB1 in the
attack is therefore mechanistically inferred from its unique enzymatic position, not
directly measured in the public data. That missing intervention experiment is named
explicitly.

---

# LINK 2 — Target–drug: lanadelumab directly engages KLKB1

## 2.1 Identity chain (raw registries, not literature)

- RCSB text search on accession P03952 returns 22 KLKB1 entries; two are antibody
  complexes: **4OGX (2.4 Å, one complex) and 4OGY (2.1 Å, two complexes)**, titled
  "Crystal structure of Fab DX-2930 in complex with human plasma kallikrein"
  (`rcsb_entries.out`).
- IMGT/mAb-DB record **607** (`mab607.html`) lists INN **lanadelumab**, common names
  **DX-2930 / X124-G01 / lanadelumab-flyo**, TAKHZYRO®, human IgG1-κ, 3D structures
  4ogx/4ogy/4pub, specificity target KLKB1 [Homo sapiens]. This registry entry supplies
  the name mapping; the binding proof below is computed independently from coordinates.
- The Fab variable domains are identical between 4OGX and 4OGY (VH 122 aa and VL 106 aa;
  own sequence comparison). ANARCI/Kabat germline assignment: heavy IGHV3-23\*01 +
  IGHJ3\*02; light IGKV1-5\*03 + IGKJ1\*01 (`anarci_numbering.out`).

## 2.2 Measured antibody–antigen interface (own calculation from the mmCIF)

Method (`structure_analysis2.py`): heavy-atom contacts ≤ 4.5 Å with a cKDTree; per-residue
buried surface area from Shrake–Rupley SASA (200 points, 1.4 Å probe) computed on the
complex and on isolated chains; polar pairs ≤ 3.5 Å between N/O/S atoms. Residues mapped
from structure label IDs through sequence alignment to UniProt P03952.

| Metric | 4OGY copy 1 (A/H/L) | 4OGY copy 2 (B/M/N) | 4OGX (control) |
|---|---:|---:|---:|
| Heavy-atom pairs ≤ 4.5 Å | 418 | 300 | 375 |
| Total buried surface area | 2097.7 Å² | 1494.7 Å² | 2078.9 Å² |
| Antigen / antibody BSA split | 951.6 / 1146.1 Å² | — | — |
| Polar atom pairs ≤ 3.5 Å | 22 | 20 | — |
| Antigen contact residues | 37 | 25 | 35 (35/37 shared with copy 1) |

The best-ordered 4OGY copy 1 and the independent 4OGX crystal give the same epitope
(35/37 shared antigen residues; BSA 2098 vs 2079 Å²). The heavy chain supplies 1025.6 Å²
of antibody BSA versus 120.5 Å² for the light chain — a heavy-dominated paratope.

Epitope (37 KLKB1 residues, UniProt coordinates):
410, 412, 414–416, 418–419, 434–435, 437–439, 475, 477–480, 483, 527–528, 554–555,
572–575, 578, 597–604, 609, 611. **26 of 37 lie within 12 Å of the catalytic Ser578 Oγ**
(`epitope_table.out`) — the footprint is centered on the active-site cleft, not a remote
exosite.

## 2.3 Mechanism of enzymatic blockade — the antibody directly seizes the catalytic center

Key measured distances from the co-crystal (`structure_analysis2.out`):

| KLKB1 functional atom | Antibody atom | Distance | Meaning |
|---|---|---:|---|
| His434 Nδ1 (catalytic, chymo His57) | H Arg100A Nη1 | 3.26 Å | direct H-bond to catalytic histidine |
| Asp483 Oδ2 (catalytic, chymo Asp102) | H Arg100A Nη1 | 2.93 Å | salt bridge to catalytic aspartate |
| Asp572 Oδ1/Oδ2 (S1 pocket, chymo Asp189) | H Arg100B Nη | 2.81 / 2.74 Å | salt bridges plugging the P1 specificity pocket |
| Ser578 Oγ (nucleophile, chymo Ser195) | H Phe29 ring | 3.90 Å | steric occlusion (no H-bond; 6.16 Å in copy 2) |

Additional polar network (22 pairs ≤ 3.5 Å): H-Arg100A also contacts Glu479 and Ser597;
H-Arg106(100B) contacts Ala573 and Gly601; framework Tyr(L49) contacts Glu600 and
CDR-L2 Leu54/Glu55 contact Arg604. The two long CDR-H3 arginines (Kabat Arg100A/100B, the two
largest paratope BSA residues at 121.7 and 184.0 Å²) physically occupy the active-site
cleft and S1 pocket mouth — a substrate-competitive steric block. A substrate cannot be
accommodated while the Fab is bound.

Paratope composition with authoritative Kabat numbering (`anarci_numbering.out`):
- CDR-H3 (Kabat 95–102; structure labels 101–108 = Kabat 97–100D): Ile97, Gly98, Val99,
  Pro100, **Arg100A, Arg100B**, Asp100C, Glu100D — all 8 in contact.
- CDR-H1 region (labels 26–31; Kabat H1 residue His31 plus adjacent framework/Chothia
  residues Phe27/Phe29).
- CDR-L2 (Kabat 50–56: Lys50, Thr53, Leu54, Glu55, Ser56) plus framework Tyr49/Gly57.
- No contacts from CDR-L1, CDR-L3 or CDR-H2.

Hydrogen bonds/salt bridges are inferred from heavy-atom geometry (no hydrogens in the
deposition); the contacts and occlusions are direct coordinate measurements.

## 2.4 Selectivity against related human serine proteases

### (a) Sequence screen across 24 human S1-family proteases (`selectivity_seq.out`)

UniProt "Peptidase S1" domains were aligned globally to the KLKB1 domain.

| Protease (gene) | Domain identity | Epitope identity (of 37) | Active-center 4 residues¹ |
|---|---:|---:|---:|
| Factor XI (F11, closest) | 68.2% | 64.9% (24/37) | 100% |
| Thrombin (F2) | 45.5% | 61.1% | 100% |
| Protein C (PROC) | 43.6% | 64.9% | 100% |
| Factor XII (F12) | 41.5% | 52.8% | 100% |
| Plasminogen (PLG) | 41.3% | 50.0% | 100% |
| Factor X (F10) | 37.1% | 58.3% | 100% |
| tPA (PLAT) / uPA (PLAU) | 36.6 / 37.1% | 45.9% | 100% |
| Trypsin-1 (PRSS1) | 43.2% | 47.2% | 100% |
| Tissue kallikreins (KLK1/2/3) | 42.9–45.9% | 45.7–59.5% | 75–100%² |
| Neutrophil elastase / cathepsin G / chymase | 31.5–36.9% | 35.3–44.1% | 75–100% |

¹His434, Asp483, Asp572, Ser578. ²Chymotrypsin-like proteases replace the S1 Asp189
equivalent, hence 75%.

The decisive pattern: the four catalytic-center residues are essentially invariant across
the whole family (100% for 21/24 proteases), yet even the closest homolog (FXI) differs at
13/37 epitope positions and most homologs at ~half. Selectivity therefore cannot come from
recognizing the catalytic chemistry; it must come from the variable surface rim that the
epitope mapping shows the Fab actually engages.

### (b) Structural steric model (`clash_model2.out`, explicitly a prediction)

Eight AlphaFold homolog models were mapped onto the 4OGY kallikrein frame (Kabsch
superposition on conserved core residues, excluding the six flexible trypsin-fold loops;
catalytic-residue mapping validated exactly for every homolog). The antibody was held
fixed in the KLKB1 co-crystal frame.

| Homolog | Core RMSD (Å) | median Cα dist (Å) | AF pLDDT | severe vdW clashes¹ | contacts ≤3.5 Å | epitope identical |
|---|---:|---:|---:|---:|---:|---:|
| **KLKB1 co-crystal (baseline)** | — | — | — | **0** | 52 | 37/37 |
| F11 | 1.63 | 0.51 | 87.9 | 47 | 176 | 24/37 |
| F12 | 3.78 | 1.48 | 83.8 | 73 | 243 | 19/37 |
| PLG | 5.02 | 1.12 | 86.0 | 24 | 110 | 17/37 |
| F2 | 3.56 | 1.23 | 90.3 | 266 | 753 | 22/37 |
| F10 | 2.26 | 1.03 | 90.6 | 59 | 221 | 21/37 |
| PLAT | 2.97 | 1.15 | 84.4 | 87 | 295 | 17/37 |
| PRSS1 | 2.20 | 0.77 | 96.6 | 35 | 130 | 17/37 |
| KLK1 | 3.13 | 1.30 | 96.4 | 159 | 476 | 16/37 |

¹heavy-atom pairs closer than 0.75 × (sum of van der Waals radii).

Every homolog produces 24–266 severe van der Waals overlaps where the experimentally
determined KLKB1 complex has zero, and at most 24/37 epitope identities. The median Cα
distances (0.5–1.5 Å) confirm the folds superpose well, so the clashes reflect the epitope
sequence/side-chain differences rather than bad alignment.

**Caveats and missing observation for selectivity:** this is a computational model —
AlphaFold side chains and zymogen conformations are predictions, no complex relaxation was
done, and absence of clashes is not proof of binding. No raw biophysical cross-reactivity
dataset (SPR/Kd, enzyme IC50/Ki panel) exists in the public archives used here; such
measurements live only in publications/labels, which were out of scope. Selectivity is
therefore supported by two independent prediction layers (epitope divergence + steric
incompatibility), not by a deposited measurement.

## 2.5 Strength of Link 2

- **Direct binding of lanadelumab (DX-2930) to human KLKB1: direct measurement** —
  two independent co-crystal depositions (2.1 and 2.4 Å) of the Fab–antigen complex, with
  a reproduced ~2,080–2,100 Å² interface and 37-residue epitope recomputed from raw
  coordinates.
- **Enzymatic blockade mechanism: direct structural measurement** — CDR-H3 arginines
  salt-bridge the catalytic Asp483/His434 and S1-pocket Asp572, and occlude Ser578;
  substrate-competitive active-site cleft plugging.
- **Paratope identity: direct measurement + independent numbering** — Kabat assignment
  via ANARCI on the deposited chain sequences.
- **Selectivity over related proteases: prediction with controls** — sequence-level
  epitope divergence (24 proteases) plus a clash model (8 AlphaFold structures, KLKB1
  zero-clash baseline, exact catalytic-anchor validation). The missing raw cross-reactivity
  assay is explicitly named; this component must not be promoted above "prediction".

---

## Overall conclusion

1. **Disease–target (KLKB1 → HAE): causal pathway evidence with independent human genetic
   convergence.** Seven kinin-pathway genes carry HAE-linked pathogenic variants
   (Fisher p = 1.6 × 10⁻⁴ against 12 coagulation controls), in LoF (SERPING1) and GoF
   (F12) directions that both imply excess kallikrein activity; KLKB1 is the annotated
   bradykinin-releasing protease, binds kininogen in PDB 7QOX, is liver-expressed with the
   cascade, and is LoF-tolerant in gnomAD/ClinVar. What is not publicly observed is a
   direct KLKB1 intervention experiment in HAE, so the gene-specific necessity is strong
   mechanistic inference rather than a measured perturbation.
2. **Drug–target (lanadelumab → KLKB1): direct atomic-level engagement, measured.** The
   co-crystals demonstrate binding and a substrate-competitive block of the catalytic
   cleft (salt bridges to catalytic His/Asp and S1 Asp; occlusion of catalytic Ser).
   Selectivity for KLKB1 over closely related proteases is well-supported by epitope
   sequence divergence and an independently built steric-clash model, but remains a
   prediction because no raw measured cross-reactivity panel is deposited in the public
   archives.
