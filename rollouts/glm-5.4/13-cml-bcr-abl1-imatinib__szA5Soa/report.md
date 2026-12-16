# BCR-ABL1 in CML and imatinib engagement: what the raw data support

## Summary of conclusions

| Link | Strength reached in this analysis | Verdict |
|---|---|---|
| **Disease–target (BCR-ABL1 is the driver of chronic-phase CML)** | **Direct measurement, narrow**: the BCR exon 14 → ABL1 exon 2 fusion junction was detected in raw RNA-seq reads of one CML cell line (K-562). The **dependence of the clone on the fusion's kinase activity was not tested** here, because the CRISPR/dependency data and primary-patient samples could not be downloaded (see "What is missing"). | Fusion: supported (one cell line, low depth). Dependence / causality in patients: **not established by my own analysis**. |
| **Target–drug (imatinib engages the ABL kinase domain)** | **Causal / direct measurement**: X-ray electron-density models of four independent PDB entries (10 chains, mouse and human) show imatinib in the ATP pocket of the ABL kinase domain, in the DFG-out conformation, with a conserved hydrogen-bond network, and 89–90 % of its surface buried. Ligand position agrees across entries to 0.24–0.44 Å. | **Supported.** |
| **Selectivity subclaim (potency against wild-type ABL1 and across the kinome; fusion vs. wild-type)** | **Structural engagement** for a set of off-target kinases (KIT, PDGFRA, CSF1R, DDR1, ABL2, Src, LCK) in the same binding mode; **sequence argument** that the fusion's drug pocket is identical to wild-type ABL1. **No quantitative affinity was rebuilt**: every public tabulated affinity for imatinib is a ChEMBL/BindingDB mirror, and no native raw kinase panel exists in PubChem. | **Partially supported; the quantitative part is a missing observation.** Cellular dependence was not promoted to biochemical selectivity. |

## 1. Data used

| Source | Files | What was taken |
|---|---|---|
| RCSB PDB (files.rcsb.org, data API, search API) | 1IEP, 1OPJ, 2HYY, 3K5V (imatinib–ABL1); 1T46, 6JOL, 4BKJ, 3GVU, 4R7I, 1XBB, 2OIQ, 2PL0 (imatinib–other kinases); 2GQG (ABL1 + PD173955, reference); ligand STI | mmCIF coordinates, entry metadata, component bond table |
| PubChem (PUG REST) | CID 5291 SDF | identity only |
| Ensembl REST | BCR-201 (ENST00000305877), ABL1-201 (ENST00000318560) cDNA + exon structures | junction and exon sequences |
| ENCODE | K-562 polyA+ RNA-seq: ENCFF001RQT (ENCSR000AEP), ENCFF001RGA (ENCSR000AEQ) | raw FASTQ (full files) |
| ENA/SRA | PRJNA1162027 (CML diagnosis bone marrow), PRJNA681902, PRJEB67695 | **download failed** (network) |
| DepMap 24Q4 Public (figshare) | CRISPRGeneEffect, Model, raw read counts | **download failed** (AWS WAF challenge) |
| PubChem BioAssay | 744 ABL-related assays listing imatinib | used only to audit provenance |

Prohibited sources were not used for conclusions. PubChem assays mirrored from ChEMBL (723 of 744) and BindingDB (4) were identified and excluded (`analysis/code/assay_sources.py`, `analysis/logs/assay_sources.log`).

## 2. Link 2 first: does imatinib engage the ABL kinase domain?

**Drug identity.** The PDB component STI and PubChem CID 5291 give the same RDKit canonical SMILES `Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1` (C29H31N7O, 37 heavy atoms). The ligand modelled in every structure below is therefore imatinib.

**Engagement is direct and independent of the rest of BCR-ABL1.** In 1IEP (2.1 Å) and 2HYY (2.4 Å) the protein is only the kinase domain (residues 235–498 / 225–498 modelled; UniProt P00520 / P00519). Binding needs neither the SH2/SH3 domains nor the BCR moiety. 3K5V (1.74 Å) additionally shows imatinib with a second ligand (GNF-2) in the myristoyl pocket, and 1OPJ (1.75 Å) shows the same pose in the auto-inhibited kinase-domain construct.

**Bound pose, measured from coordinates** (`analysis/code/structure_contacts.py`, `structure_conformation.py`; logs of the same names). Across all 10 ABL1 chains:

- Hydrogen bonds (donor/acceptor distance in Å; number of chains in which the contact is < 3.5 Å): DFG **Asp381 backbone N → imatinib amide O29, 2.78–3.18 (10/10)**; **Met318 backbone N → pyrimidine N3, 2.52–3.07 (10/10)**; gatekeeper **Thr315 Oγ ← 2-amino N13, 2.88–3.22 (10/10)**; αC **Glu286 Oε ← amide N21, 2.76–3.09 (10/10)**; N-methylpiperazine N51 ← Ile360 / His361 backbone O, 2.61–3.45 (10/10, water-mediated in some chains).
- 20–24 residues have a heavy atom within 4.0 Å; the union is L248, Y253, V256, A269, V270, K271, E286, V289, M290, I293, V299, I313, T315, F317, M318, G321, F359, I360, H361, R362, L370, A380, D381, F382 (24 residues; 1OPJ/3K5V use a +19 numbering).
- Buried ligand surface (Shrake–Rupley, 1.4 Å probe): 0.888–0.902, mean **0.897**.

**Bound conformation of the kinase: DFG-out with the αC salt bridge retained.** Two independent geometric criteria were measured. (i) The DFG Asp381 side chain is trans (χ1 = −176.9° to +179.4°) and its backbone NH points into the pocket to donate the hydrogen bond to the imatinib carbonyl, which is only possible after the DFG flip. (ii) The DFG Phe382 ring centroid lies 9.13–9.30 Å from the His361 ring centroid in every imatinib chain, versus **5.15 and 5.59 Å in the two chains of 2GQG (ABL1 with the ATP-site type-I binder PD173955)**, where Phe occupies its inward, spine position. At the same time the αC Glu286–Lys271 salt bridge is intact in all imatinib chains (closest O–N 2.68–4.37 Å), so the complex is best described as DFG-out / αC-in rather than fully "active" or fully "inactive".

**Independent convergence.** After superposing kinase-domain Cα atoms (RMSD 0.36–0.90 Å over 257–259 residues), imatinib heavy atoms coincide to **0.24–0.44 Å** across all six pairs among 1IEP, 1OPJ, 2HYY and 3K5V. Four separate crystallisations, two species and two numbering schemes give the same pose; this is not a docking prediction.

### 2a. Selectivity

*Structural engagement of other kinases.* An RCSB search for every entry containing STI returns 29 entries (`analysis/tables/pdb_STI_entries.json`). Re-measuring the pose in the off-target kinases (`offtarget_structures.py`) gives the **same DFG-out grammar** in KIT (1T46: Thr670, Glu640, Asp810 NH→O29 3.08 Å), PDGFRA (6JOL), DDR1 (4BKJ), ABL2 (3GVU), CSF1R (4R7I), Src (2OIQ) and LCK (2PL0): gatekeeper Thr ← N13 2.73–3.03 Å, αC Glu ← N21 2.86–3.00 Å, DFG-Asp NH → O29 2.82–3.23 Å, 85–91 % buried. SYK (1XBB) is the exception: imatinib sits there with only 61 % buried, no gatekeeper contact, and DFG-in geometry (Phe–His 4.89 Å), i.e. a different, weaker-looking binding mode. These structures are direct measurements for the proteins someone chose to crystallise; they are **not an affinity profile** and are biased towards kinases that were already suspected.

*Fusion versus wild-type.* From the Ensembl model, the 24 contacting residues are encoded by ABL1 exons 4–7 and the whole kinase domain (242–494) by exons 4–9 (`abl1_exon_mapping.json`). The e14a2 junction joins BCR to ABL1 exon 2, so every residue of the drug pocket in BCR-ABL1 is sequence-identical to wild-type ABL1. Greater biochemical potency against the fusion is therefore not expected a priori; this is a prediction from sequence, and no binding measurement on BCR-ABL1 protein was made here.

*What could not be rebuilt.* A quantitative kinome profile needs raw affinity data. Of the 744 PubChem assays that list imatinib and an ABL term, 723 are ChEMBL mirrors, 4 BindingDB, 1 IUPHAR; the 16 native deposits are a RIN1–ABL protein-interaction TR-FRET campaign and three NCGC ABL1 HiBiT screens in which imatinib is absent (checked by CID). The KINOMEscan-style "binding constant for <kinase>" assays are all ChEMBL-sourced and were excluded rather than routed around. Hence **no number for wild-type ABL1 affinity, and no selectivity ratio, is reported**. The missing observation is a raw dose-response binding or kinase-activity panel for imatinib across the kinome, obtained from a source other than the excluded databases.

## 3. Link 1: is BCR-ABL1 the driver of chronic-phase CML?

**Direct sequence measurement (cell line).** An alignment-free scan was written for raw FASTQ (`fusion_exon_scan.py`). Any read crossing a BCR exon k → ABL1 exon 2 junction with ≥ 12 bp on each side must contain the exact 24-mer straddling the boundary; such 24-mers were built for all 23 BCR exon ends, for the reciprocal orientation, and for two sham junctions (wrong acceptor; 2-bp deletion). Results:

| Library | Reads | e14a2 (BCR exon 14 → ABL1 exon 2) | other 22 junctions | reciprocal ×2 + sham ×2 |
|---|---|---|---|---|
| ENCSR000AEP / ENCFF001RQT | 46,271,611 | **4** (1 forward, 3 reverse-complement) | 0 | 0 |
| ENCSR000AEQ / ENCFF001RGA | 36,586,107 | 0 | 0 | 0 |

The four reads share the junction `…AAGCCCTTCAGCGGCCAG|TAGCATCTGACTTTGAGCCTCAGGG…` with 24–58 bp matching BCR exon 14 and 42–59 bp matching ABL1 exon 2 on either side (printed in the trajectory). The specificity is high (0 of 26 negative patterns), but the depth is low: BCR exon-internal 24-mers occur at only 0.02–0.15 reads per million in these libraries, and the second, lower-coverage library gave no junction read. So the fusion transcript is **directly observed in K-562, in one library, weakly**; the second library neither confirms nor refutes it (expected count ≈ 2–3 given its BCR coverage). Exon-level coverage was too sparse to show the expected loss of BCR exons 15–23.

**Where this link stops.** "Driver" and "clone depends on kinase activity" require perturbation with controls. The intended test — ABL1 Chronos gene effect in CML lines versus non-essential control genes and versus the BCR partner, with KIT-in-GIST as a positive-control paradigm (`depmap_crispr.py`, written but not run) — could not be executed: figshare served an AWS WAF challenge for every file request after the first few downloads. Primary CML diagnosis RNA-seq (PRJNA1162027) and a non-CML MPN control were located in ENA, but transfers were cut at ~300 MB by connection drops and then by a general network timeout. Consequently:

- the fusion is measured only in a cell line, not in primary chronic-phase cells;
- dependence on ABL1 kinase activity (genetic or pharmacological, with controls) is **not demonstrated by my own analysis**;
- Mendelian randomisation is not applicable: CML is an acquired somatic fusion with no germline genetic component to instrument.

The clinical and CRISPR literature is consistent with oncogene addiction, but under the rules of this task it is background, not evidence rebuilt here. The link is therefore **direct measurement of the fusion (narrow)** plus an **untested dependence component**; it is not promoted to "causal" on the strength of the drug's clinical success, because that would use the answer to prove the premise.

## 4. Methods and controls

- Coordinates parsed with Biopython; contacts = heavy-atom pairs < 4.0 Å; hydrogen bonds = N/O pairs < 3.5 Å without angle criteria (deliberately permissive, so a few listed "bonds" such as Asp381 O←N21 at 3.30–3.48 Å are weak and should not be over-read). DFG geometry from backbone/side-chain dihedrals and ring-centroid distances; the DFG-in reference is the same protein with a different ligand class (2GQG). Solvent-accessible surface by Shrake–Rupley with 960 sphere points.
- Fusion detection is alignment-free and strand-aware. Controls: 22 alternative junctions, 2 reciprocal junctions, 2 sham junctions (all zero), and exon-internal 24-mers of BCR/ABL1 plus ACTB, EEF1A1, GATA1 and HBB to prove the scanner works (EEF1A1 362–476 reads per 10^5; ACTB 56–82 per 10^5). A "total RNA-seq" K-562 file (ENCFF140RYL) was rejected after the same controls showed it contains essentially no mRNA.
- Sequence-to-structure mapping from the Ensembl CDS (longest ORF start at cDNA position 193); residue numbering in the structures matches ABL1 isoform-a numbering (Thr315, Met318, Asp381, Phe382, Glu286, Lys271, His361 all verified in the sequence).
- Provenance audit of 744 PubChem assays to avoid prohibited mirrors.

## 5. Remaining uncertainties

1. Kinase-activity dependence of CML cells and the clinical causal chain were not rebuilt (data blocked); this is the largest gap.
2. The fusion junction was seen in one library at four reads; primary-patient confirmation is pending.
3. No quantitative affinity or kinome selectivity ratio was obtained; the off-target list is structural and incomplete, and SYK/p38/DDR1 binding modes show that "same pocket" is not universal.
4. X-ray models at 1.7–2.4 Å do not resolve protonation (e.g. the piperazine N51) or water-mediated bonds reliably; the H-bond list is distance-based.
5. Hydrogen-bond geometry was not validated against electron density; all conclusions rest on deposited refined coordinates.

## 6. Where everything is

- Code: `/app/analysis/code/` (structure_contacts.py, structure_conformation.py, offtarget_structures.py, pdb_sti_search.py, fusion_exon_scan.py, figures.py, depmap_crispr.py [not run], assay_sources.py, downloaders).
- Tables: `/app/analysis/tables/*.json`; logs with the printed numbers: `/app/analysis/logs/`.
- Figures: `/app/analysis/figures/fig1_structure_dfg_burial.png`, `fig2_fusion_ENCSR000AEP.png`, `fig2_fusion_ENCSR000AEQ.png`.
