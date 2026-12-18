# BCR-ABL1 in chronic-phase CML, and imatinib at the ABL kinase

Two links were rebuilt from primary records. The disease–target link is supported as an association plus a direct fusion-transcript measurement in one BCR-ABL1-positive cell line, not as a causal demonstration that kinase activity is required for the chronic-phase clone. The drug–target link is a direct crystallographic measurement: imatinib occupies the ATP site of the ABL kinase domain in a DFG-out conformation, and the same ligand is also present in crystals of several other kinases. No biochemical selectivity profile (IC50 or percent inhibition across a kinome panel) was measured here, so greater potency against ABL than against the rest of the kinome is not established by these data.

## Data and processing

Sequences and coordinates:

- UniProt P00519 (human ABL1, 1130 aa) and P11274 (human BCR, 1271 aa), REST JSON and FASTA.
- Ensembl canonical transcripts ENST00000305877 (BCR, 23 exons) and ENST00000318560 (ABL1), expanded exon coordinates plus cDNA.
- PDB mmCIF: 1IEP (mouse ABL1 kinase, STI-571, 2.1 Å), 2HYY (human ABL1, STI-571, 2.4 Å), 2GQG (human ABL1, dasatinib, 2.4 Å, active-state reference), 2G2H (human ABL1, src-like state, 2.0 Å), and STI complexes 1T46 (KIT), 2OIQ (chicken SRC), 3GVU (ABL2), 4BKJ (DDR1), 2PL0 (LCK), 1XBB (SYK).
- PubChem CID 5291 for imatinib.

Disease measurements:

- GEO GSE5550 family SOFT: Affymetrix HG-Focus arrays, CD34+ bone-marrow cells, 9 untreated chronic-phase CML versus 8 healthy controls. Sample characteristics include a BCR-ABL/G6PDH ratio.
- ENCODE ENCSR545DKY, file ENCFF059IUV: K562 poly(A)+ RNA-seq. The first 80 MB of the gzipped FASTQ (a truncated gzip member) yielded 1,999,591 reads and 99,979,550 bases. Reads were scanned for 24-nt k-mers, 12 nt on each side of exon junctions.

Processing was local. Heavy-atom distances used Cartesian coordinates in the mmCIF. Mouse-to-human ABL1 numbering is an ungapped identity alignment of the kinase (269/270 identities over the residues aligned from 1IEP; all 21 imatinib-contact residues are identical). DFG state was read from distances after numbering each structure onto human ABL1 by local alignment, and from rigid-core superposition (58 Cα atoms in the β-sheet and C-lobe; activation loop excluded) onto 2GQG. The ligand graph in 1IEP was rebuilt from `_chem_comp_atom` and `_chem_comp_bond` and compared with RDKit to PubChem. Differential expression used Welch t-tests and Mann–Whitney tests with Benjamini–Hochberg FDR across 8,746 shared probes. GEO values behave as log2 intensities (sample range about 3.4–12.1).

## Link 1 — BCR-ABL1 and chronic-phase CML

### What is directly measured

The nine CML samples are annotated chronic phase, previous therapy “no”, and every one has a numeric BCR-ABL/G6PDH ratio: 9.3, 5.4, 9.5, 4.4, 8.2, 7.1, 11.2, 25.8, 5.7 percent. All eight controls are “n.a.” That field is a sample annotation shipped with the array, not a ratio recomputed from the probe intensities. It is consistent with a fusion transcript being present in these chronic-phase specimens and absent from the controls, but the raw qPCR curves are not in the SOFT file.

On the arrays themselves ABL1 (probe 202123_s_at) is higher in CML: mean 7.50 versus 6.81, log2 difference +0.691 (about 1.61-fold), Cohen’s d +5.68, Welch p 1.48×10⁻⁷, Mann–Whitney p 8.2×10⁻⁵, BH FDR 1.17×10⁻⁴, rank 11 of 8,746 probes. The nine CML values are completely above the eight controls (minimum 7.37 versus maximum 7.05). BCR (202315_s_at) moves the other way: log2 difference −0.666, d −3.36, FDR 0.0030. STAT5A, STAT5B and CRKL are modestly higher (log2 differences +0.51, +0.51, +0.51; FDRs 0.0016, 0.00071, 0.0020). Those are pathway-correlated transcripts, not proof that ABL kinase activity caused them. 2,859 of 8,746 probes are FDR < 0.05, so this contrast is a broad expression shift, not a specific BCR/ABL signature.

### Fusion RNA in K562

K562 is a BCR-ABL1-positive CML blast-crisis line, not a chronic-phase patient sample. It was used only to test whether a chimeric BCR–ABL1 RNA can be recovered from reads.

Canonical BCR exon 14 is 75 nt and ABL1 exon 2 is 174 nt; both sit inside the cDNA at the expected offsets (BCR exon 14 at cDNA position 3159, ABL1 exon 2 at 272). The 12+12 junction k-mer `AGCAGAGTTCAAAAGCCCTTCAGC` is the last 12 nt of BCR exon 14 plus the first 12 nt of ABL1 exon 2. It cannot occur in either parental cDNA. In 1,999,591 K562 reads it occurred 3 times (1.50 per million). The b2a2 k-mer (BCR exon 13–ABL1 exon 2) occurred 0 times. Native controls in the same scan: BCR exon 13–14 once, ABL1 exon 2–3 three times.

Each of the three reads is an exact, insertion-free join of the BCR exon 14 3′ end to the ABL1 exon 2 5′ end:

| read (reverse complement) | BCR exon 14 nt | ABL1 exon 2 nt |
| --- | ---: | ---: |
| `TTAAGCAGAGTTCAA\|AAGCCCTTCAGCGGCCAGTAGCATCTGACTTTGAG` | 15 | 35 |
| `CTCAGCCACTGGATTTAAGCAGAGTTCAA\|AAGCCCTTCAGCGGCCAGTAG` | 29 | 21 |
| `GTCCACTCAGCCACTGGATTTAAGCAGAGTTCAA\|AAGCCCTTCAGCGGCC` | 34 | 16 |

This is direct sequence evidence of a b3a2 (e14a2) fusion transcript in that K562 library. It is one cell line, one partial FASTQ, and three junction reads. It does not measure allele fraction in chronic-phase patients.

### The fusion does not rewrite the kinase

CDS accounting: BCR exon 1 contributes 452 nt of 5′ UTR, so the first coding segment of exon 1 is 1,279−452 = 827 nt, and the reading frame entering exon 14 is +1. Translating exon 13’s last nucleotide plus exon 14 plus the start of ABL1 exon 2 gives `DDESPGLYGFLNVIVHSATGFKQSSKALQRPVASD`. The junction codon is AAA (lysine), split across the DNA join (offset 1 within the codon). UniProt BCR through the last complete pre-junction residue is `…SATGFKQSS`, and ABL1 continues `ALQRPVASD…`, which is ABL1 from Glu27 onward (ABL1 exon 2 translation after that junction lysine).

Imatinib contacts (next section) begin at ABL1 Leu248. That residue is 221 amino acids after the first residue of ABL1 exon 2. The kinase domain annotated on UniProt, residues 242–493, therefore lies entirely on the ABL side of p210. Nothing in the contact set is a BCR residue or the junction lysine.

### What this link does not show

No chronic-phase genome or RNA-seq FASTQ was aligned here, so the patient-level fusion is the GEO ratio annotation plus the known translocation biology, not a junction call. No CRISPR, shRNA, or viability experiment was analyzed: DepMap downloads were blocked by a verification page, and the inducible Ba/F3 series GSE1429 is a custom two-color array of parental cells versus p210-transduced cells with or without doxycycline. That series is a real expression perturbation, but probe annotations are not gene symbols in a form that was mapped here, and the recorded endpoint is RNA, not clonal dependence or kinase activity. Expression of ABL1 being higher in CML CD34+ cells is an association. It does not show that the clone dies when BCR-ABL1 kinase activity is removed.

Strength of link 1: association in primary chronic-phase CD34+ cells (fusion-ratio annotation and ABL1 expression), plus direct detection of the fusion transcript in K562. Causal dependence of the chronic-phase clone on BCR-ABL1 kinase activity is not established by the measurements in this analysis. The missing observation is a controlled perturbation in primary chronic-phase cells, or a patient-level genetic experiment, with a viability or clone-size readout and a kinase-dead or drug-resistant control.

## Link 2 — imatinib engages the ABL kinase domain

### The ligand is imatinib

1IEP entity 3 is `4-(4-methyl-piperazin-1-ylmethyl)-N-[4-methyl-3-(4-pyridin-3-yl-pyrimidin-2-ylamino)-phenyl]-benzamide`, formula C29H31N7O, synonyms STI-571 and imatinib, 37 heavy atoms. Rebuilding the heavy-atom graph from the mmCIF bond table, marking aromatic bonds from `pdbx_aromatic_flag`, produces canonical SMILES `Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1`, formula C29H31N7O, InChIKey `KTUFNOKKBVMGRW-UHFFFAOYSA-N`. PubChem CID 5291 has the same SMILES, formula, molecular weight 493.6, and InChIKey. The crystal ligand and imatinib are the same molecule.

### Where it sits in ABL

1IEP is the mouse Abl1 kinase domain (UniProt P00520), not human. Entity residues 7–293 match mouse Abl1 229–515 exactly. Over mouse 229–515 versus human ABL1 there are three substitutions (S336N, R513Q, T515V), none of them in the contact list below. Chain A has 21 residues with at least one heavy atom within 4.0 Å of STI. All 21 are identical in human ABL1 at the same residue numbers:

| human / mouse residue | min distance (Å) | note |
| --- | ---: | --- |
| Leu248 | 3.63 | P-loop |
| Tyr253 | 3.56 | P-loop; folds over the pyridine |
| Val256 | 3.73 | |
| Ala269 | 3.55 | |
| Lys271 | 3.35 | catalytic lysine; NZ is 5.44 Å from STI, not a short H-bond |
| Glu286 | 3.00 | αC; OE2–STI N21 at 3.00 Å |
| Val289 | 3.84 | |
| Met290 | 3.31 | |
| Val299 | 3.25 | |
| Ile313 | 3.45 | |
| Thr315 | 2.88 | gatekeeper; OG1–STI N13 at 2.88 Å |
| Phe317 | 3.33 | |
| Met318 | 2.90 | hinge; backbone N–STI N3 at 2.90 Å |
| Gly321 | 3.81 | |
| Ile360 | 2.67 | backbone O–STI N51 at 2.67 Å |
| His361 | 3.16 | HRD motif |
| Arg362 | 3.66 | |
| Leu370 | 3.80 | |
| Ala380 | 3.33 | |
| Asp381 | 2.90 | DFG; backbone N–STI O29 at 2.90 Å |
| Phe382 | 3.40 | DFG phenylalanine |

2HYY is human ABL1 with the same STI compound. Chain B also has 21 residues within 4 Å, the same set except Ile293 instead of Arg362, and the same two backbone polar contacts: Met318 N at 2.82 Å and Asp381 N at 2.78 Å. Thr315 OG1 is 3.22 Å from the ligand. After superposition on the rigid core, the 37 STI heavy atoms of 1IEP match 2HYY with nearest-atom RMSD 0.24 Å (median 0.21 Å). The mouse complex and the human complex are the same binding mode.

The catalytic HRD aspartate (Asp363) is not a contact: its OD1 is 9.45 Å from STI in 1IEP. Lys271 NZ is 5.44 Å from the ligand. Imatinib is in the ATP cleft, but it is not a mimic sitting on the catalytic base.

### Bound conformation

DFG is Asp381-Phe382-Gly383 in both ABL structures. Distances, human numbering:

| structure | ligand | Lys271–Glu286 salt (Å) | Phe382 CZ to αC Glu286 CA (Å) | Phe382 CZ to hinge Met318 CA (Å) | Phe chi1 (°) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1IEP | imatinib | 3.10 | 13.91 | 8.76 | −51 |
| 2HYY | imatinib | 2.97–3.00 | 14.01 | 8.81 | −52 |
| 2GQG | dasatinib | 3.34 | 8.78 | 12.71 | −56 |
| 2G2H | pyrido-pyrimidine, src-like numbering | 8.47 | 5.80 | 17.55 | −177 |

In the imatinib complexes the αC helix is “in”: Lys271 NZ and Glu286 OE are 3.0–3.1 Å apart, a salt bridge. The DFG phenylalanine is not packed on that helix. Its CZ is about 14 Å from Glu286 CA and about 8.8 Å from the hinge methionine, closer to the ATP site than to αC. In the dasatinib complex the reverse is true: Phe CZ is 8.8 Å from Glu286 CA and 12.7 Å from Met318 CA, which is the DFG-in position, and dasatinib does not approach Asp381 N (minimum 4.01 Å, versus 2.8–3.0 Å for imatinib).

Superposition of 58 rigid-core Cα atoms onto 2GQG gives core RMSD 0.81 Å (1IEP) and 0.82 Å (2HYY). In that frame Phe382 CZ moves 8.51 Å (1IEP) and 8.62 Å (2HYY) relative to the active structure; Asp381 CG moves only 2.5–2.6 Å. The activation loop (residues 384–402, 18 Cα) differs by 19.1 Å RMSD. Placing 2HYY’s imatinib into the 2GQG frame puts 5 of 37 ligand atoms within 2 Å of the active-state Phe382 ring (minimum 0.57 Å) and 9 within 3 Å. The pocket used by imatinib is the volume the DFG phenylalanine occupies in the active kinase. That is a DFG-out, type-II pose: αC-in, Phe swung toward the hinge, ligand H-bonded to the DFG aspartate backbone, activation loop displaced. It is not the fully active DFG-in state, and it is also not the src-like inactive state of 2G2H, where the Lys–Glu salt bridge is broken (8.47 Å) and Phe chi1 is −177° with the ring against the ATP-lysine (Phe CZ–Lys NZ 4.15 Å).

2G2H chain numbering is shifted by 19 relative to UniProt (its DFG aspartate is auth 400); after sequence alignment it is human Asp381. An earlier automated salt-bridge search that picked the nearest Glu in a wide window assigned 1IEP chain A to Glu279 instead of Glu286. The human-numbered alignment, not that window search, is the one used for the conformation call.

### Selectivity, as far as the structures go

These coordinates show binding, not rank-order potency. A search of PDB entries containing chemical component STI returned 29 structures. The kinase complexes examined here all place STI in the ATP site:

| PDB | protein | resolution (Å) | residues ≤ 4 Å | min dist (Å) | DFG Asp N to STI (Å) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1IEP | ABL1 (mouse) | 2.1 | 21 | 2.67 | 2.90 |
| 2HYY | ABL1 (human) | 2.4 | 21–23 | 2.72 | 2.78–2.98 |
| 1T46 | KIT | 1.6 | 21 | 2.85 | 3.08 |
| 2OIQ | SRC (chicken) | 2.07 | 21 | 2.82 | 2.82 |
| 3GVU | ABL2 | 2.05 | 21 (ATP-site copy) | 2.75 | 2.84 |
| 4BKJ | DDR1 | 1.7 | 20 | 2.76 | 2.83 |
| 2PL0 | LCK | 2.8 | 17 | 2.73 | 2.95 |
| 1XBB | SYK | 1.57 | 12 | 3.02 | 4.54 |

KIT, SRC, ABL2, DDR1 and LCK repeat the ABL pattern: a backbone nitrogen of the DFG aspartate within 3.1 Å of STI, and a second backbone nitrogen on the hinge (KIT Cys673, SRC Met341, ABL2 Met364, DDR1 Met704, LCK Met319). SYK is a real STI complex but a different pose: DFG Asp N is 4.54 Å away, Phe CZ is 9.1 Å from the ligand, and the only backbone nitrogen within 3.3 Å is Ala451. A second STI copy in 3GVU sits far from the DFG (Asp N 21.9 Å) and should not be counted as the ATP-site pose.

So imatinib can bind ABL1, ABL2, KIT, SRC, LCK, DDR1 and SYK tightly enough to be captured in a crystal. That directly contradicts an assumption that engagement is unique to ABL1. It does not measure which kinase is inhibited at a lower concentration. No kinome IC50 table, percent-inhibition matrix, or thermal-shift panel was reanalyzed; public ChEMBL and BindingDB activity queries were out of scope, and GEO had no deposited imatinib kinome screen. Cellular killing of BCR-ABL1-positive cells would not fill that gap even if it had been analyzed here.

One structural reason the fusion is unlikely to change this pose: every 4 Å contact is an ABL1 residue at least 221 amino acids downstream of the b3a2 junction, identical between the mouse kinase in 1IEP and human ABL1. The crystal is the isolated kinase domain, not p210. A direct structure of imatinib bound to full BCR-ABL1 was not in the STI entry list.

Strength of link 2: direct measurement of binding pose and contacts, reproduced in an independent human ABL1 crystal. Selectivity versus the kinome is not supported as a potency claim. The structural survey is evidence of additional binding, which is the opposite of a narrow selectivity claim. The missing observation for selectivity is a matched biochemical panel (same ATP concentration, same kinase constructs) with inactive analogs as negatives.

## Conclusions

1. Chronic-phase CML CD34+ cells in GSE5550 are annotated as carrying BCR-ABL RNA, and they overexpress ABL1 relative to healthy CD34+ cells. K562 RNA contains an exact b3a2 BCR–ABL1 junction. The kinase domain and the imatinib site are on the ABL portion of that fusion, unchanged in sequence relative to ABL1. Dependence of the chronic-phase clone on that kinase was not tested. Link strength: association, plus direct fusion-transcript evidence in a cell line.

2. Imatinib (PubChem CID 5291, InChIKey KTUFNOKKBVMGRW-UHFFFAOYSA-N) binds the ABL kinase domain in a DFG-out conformation, with conserved contacts to Thr315, the hinge (Met318), and the DFG backbone (Asp381). The same chemical component is bound in the ATP site of KIT, SRC, ABL2, DDR1 and LCK in a similar DFG-out geometry, and in SYK in a different geometry. Link strength for engagement: direct structural measurement. Link strength for selective inhibition of ABL over the kinome: not established. Do not read cellular BCR-ABL1 addiction, which was also not shown here, as biochemical selectivity.
