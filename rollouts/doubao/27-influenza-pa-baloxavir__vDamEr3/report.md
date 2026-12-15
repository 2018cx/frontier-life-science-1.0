# PA endonuclease as an anti-influenza target and baloxavir engagement — evidence rebuilt from raw data

Date of data retrieval: 2026-12-14. All numerical claims below were produced by commands run in this workspace; scripts and raw outputs are under `/app/analysis/`. No curated target/activity databases, literature abstracts, or precomputed mechanism conclusions were used. Protein structures (RCSB PDB mmCIF), sequences (NCBI Entrez protein FASTA, UniProt FASTA), and drug structures (PubChem SDF) were re-analyzed from primary records.

## 1. Data used and processing

**Drug (PubChem PUG REST; `analysis/pubchem/`).**
- Baloxavir marboxil: CID 124081896, formula C27H23F2N3O7S, MW 571.56 (2D/3D SDF downloaded).
- Baloxavir acid: CID 124081876, formula C24H19F2N3O4S, MW 483.5 (2D/3D SDF downloaded).
- RDKit (`analysis/pubchem` analysis): acid HBD = 1, HBA = 7; marboxil HBD = 0, HBA = 10, 5 rotatable bonds; the acid scaffold is a substructure of the marboxil molecule (`HasSubstructMatch = True`); an oxymethyl-carbonate group (SMARTS `OCOC(=O)OC`) is present only in marboxil, and marboxil has zero free `[OH]` groups versus one in the acid. This independently reconstructs the prodrug relationship from raw structures: marboxil chemically masks the chelating hydroxyl that is free in baloxavir acid.

**Structures (RCSB search + data API; `analysis/pdb/`).** A text query on `chem_comp.name contains "baloxavir"` returned 14 entries. Nine are influenza PA N-terminal endonuclease complexes and were downloaded as mmCIF: 6FS6 (A/California/04/2009 H1N1 WT), 6FS7 (same construct, I38T), 6FS8 (B/Memphis/13/2003 WT), 6FS9 (B I38T), 8T5V (A A36V), 8T5W (A I38T), 7K0W (A WT, loop-truncated construct), 7KAF (A I38T, loop-truncated), 7KBC (A E119D, loop-truncated). The other five entries are non-influenza cap-snatching endonucleases (Lassa, Kasokero, La Crosse) and were not used for influenza claims. In every influenza entry the bound ligand is chemical component **E4Z = "Baloxavir acid", formula C24 H19 F2 N3 O4 S** — an exact formula match to PubChem CID 124081876. The second non-polymer component in 7KAF/7KBC (QQ4) is polyvinylpyrrolidone excipient.

**Sequences (NCBI Entrez; `analysis/sequences/`).**
- Influenza A: esearch `Influenza A virus[Organism] AND polymerase acidic protein[Protein Name] AND 700:770[SLEN]` → 1,407 records, all efetched as FASTA → length/ambiguity filtering and exact-sequence deduplication → **809 unique full-length PA proteins**.
- Influenza B: 56 exact protein-name records plus 1,200 records from `PA[Gene Name] AND 700:780[SLEN]`, filtered to PA descriptions → **302 unique full-length PA proteins** (1,111 unique sequences combined).
- UniProt anchors: C3W5S0 (A/California/04/2009 PA) and Q5V8Z9 (B/Memphis/13/2003 PA), also used in the PDB constructs.
- Multiple sequence alignments: FAMSA (`pyfamsa` 0.7.0), separate A (width 717), B (width 737), and combined A+B (width 737) alignments (`align_seqs.py`). Per-column frequencies, Shannon entropy, reference identity, and pairwise identities were computed in `conservation.py`; structure–sequence numbering was validated by aligning each structure's polypeptide sequence to its UniProt reference.

**Structural calculations (`contacts2.py`).** Biopython mmCIF parsing with alt-loc handling; cutoffs: pocket ≤ 5.0 A (protein–ligand heavy atoms), metal coordination ≤ 2.8 A (plus a 3.2 A check), hydrogen-bond candidates N/O ≤ 3.5 A, hydrophobic C–C ≤ 4.0 A. Cross-structure ligand pose RMSD after Cα superimposition (`ligand_rmsd.json`).

## 2. Link 1 — disease–target: is the PA N-terminal endonuclease an essential, conserved target across influenza A and B?

### 2.1 The domain and its catalytic architecture exist in both species (direct structural measurement)
All nine structures resolve a two-Mn2+ catalytic center in PA-N (Mn–Mn 3.72–3.85 A). The protein-derived metal ligands observed are:
- influenza A: His41 NE2, Glu80 carboxylate, Asp108 (both carboxylate O atoms), Glu119 carboxylate, and the Ile120 backbone carbonyl;
- influenza B: the same chemistry at His41, Glu81, Asp109, Glu120, Val121 backbone — i.e., a one-position register shift after residue 80, confirmed through the combined A/B alignment.

This is a measured bimetallic nuclease architecture present in independently crystallized influenza A and influenza B PA-N, not a model.

### 2.2 The catalytic residues are invariant across 1,111 natural isolates (direct sequence measurement)
Frequency of the A/California reference amino acid at the five catalytic positions across all unique sequences (A and B pooled, A numbering; `results/conservation.json`):

| Position | Residue | Identical / total | Percent |
|---|---|---|---|
| 41 | His | 1111/1111 | 100.00 |
| 80 (B: 81) | Glu | 1111/1111 | 100.00 |
| 108 (B: 109) | Asp | 1109/1111 | 99.82 |
| 119 (B: 120) | Glu | 1111/1111 | 100.00 |
| 134 (B: 135) | Lys | 1110/1111 | 99.91 |

Within influenza B alone (n = 302) all five positions are 100% invariant (entropy 0). The only exceptions are three singleton avian influenza A records, verified in the raw FASTA windows (not alignment artifacts): Asp108→Asn (A/chicken/Egypt/1/2009 H5N1, CBW54838.1), Asp108→Gly (A/chicken/Korea/S1/2003 H9N2, AAV65822.1), Lys134→Gln (A/mute swan/Hyogo/2017 H5N6, BBB38581.1). Whether these are viable enzymes or annotation/sequencing errors cannot be resolved from sequence data alone.

### 2.3 The binding pocket is more constrained than the rest of the domain (statistical test)
Average pairwise sequence identity: within A, 96.73% over the N-terminal domain (residues 1–197) and 96.58% over the full protein; within B, 99.32% and 98.90%. The A and B reference proteins share only **34.36% identity over the N-terminal domain** (195 aligned positions; 36.88% over 705 full-length positions) — strong background divergence against which motif conservation stands out.

Structure-defined pocket residues (the 17 positions within 5 A of E4Z in 6FS6) versus the other ~180 N-domain positions, one-sided Mann–Whitney U tests:
- influenza A: pocket median entropy 0.014 vs 0.027 elsewhere (p = 0.0496); median reference identity 99.88% vs 99.75% (p = 0.0514, borderline);
- influenza B: pocket median entropy 0.000 vs 0.032 (p = 0.0125); identity 100.00% vs 99.67% (p = 0.0123).

### 2.4 Evidence against, and what is not established
No sequence in either species lacks the domain or the motif (zero gaps at motif columns), and only three of 5,555 catalytic-position calls deviate. The weakness is epistemic, not contradictory: **no perturbation was executed here**. Complete natural conservation is evidence of intense purifying selection and is consistent with essentiality, but it is not a causal test. The missing observation is an isogenic catalytic-dead PA (e.g., H41A/E119D) in a virus or mini-genome replication assay with matched WT control, plus a biochemical endonuclease activity assay. Without it, the "essential" claim is supported by direct structural + population-level constraint evidence, not by a measured loss-of-function.

**Link 1 verdict:** target identity, architecture, and cross-species conservation = **direct measurement**; essentiality = strong evolutionary/structural inference (association-level logic), with the perturbation experiment explicitly missing.

## 3. Link 2 — target–drug: does baloxavir acid directly engage PA endonuclease, and how?

### 3.1 Direct, well-ordered binding in nine co-crystals (direct measurement; independent convergence)
E4Z has occupancy 1.0 in every chain of every structure (mean ligand B-factors 17.1–60.7 A², comparable to surrounding protein). The same pose is recovered across nine independent crystals spanning two viral species, WT and three engineered mutants, and different loop constructs: ligand heavy-atom RMSD after protein alignment is 0.17–0.60 A among influenza A structures, 0.35 A for the B I38T vs B WT pair, and 0.94 A between influenza A and B (`results/ligand_rmsd.json`).

**Binding pocket (A numbering; B equivalents in parentheses).** Residues within 5 A in 9/9 structures: 20, 21, 24, 26, 34, 37, 38, 41, 120 (B 121), 121 (B 122); plus the species-mapped catalytic residues 80 (B 81), 108 (B 109), 119 (B Glu120), 134 (B 135). The 16–17-residue contact set reproduces across all six crystallographic chains of 6FS6 and both chains of 6FS8 (internal crystallographic control).

**Interaction mode — bimetal chelation.** In all nine structures the same four ligand-to-metal contacts are observed (range across structures in A):
- O1–Mn1 1.98–2.25 A, O2–Mn1 2.14–2.49 A, O2–Mn2 2.06–2.26 A, O3–Mn2 1.91–2.46 A.
O2 bridges both Mn ions; O1 and O3 each cap one. These distances are in the normal metal–oxygen coordination range, and the protein retains its native metal ligands (Section 2.1) alongside the inhibitor.

**Hydrogen-bond/polar network (N/O ≤ 3.5 A).** His41 contacts ligand oxygen in 9/9 structures; Glu80/Glu81–O3 (as short as 2.55 A), Asp108/Asp109–O2, Glu119/Glu120–O1/O2, the Ile120/Val121 backbone carbonyl–O1, and Lys134/Lys135 NZ–O1 (2.60–3.22 A) recur in 6–7/7 A structures and 2/2 B structures. Hydrophobic wall: Tyr24/Phe24, Lys34/Met34, Ala37/Asn37, Ile38, and His41 carbons within 3.3–4.0 A in every structure.

### 3.2 Structural sensitivity to variants — matched WT/mutant co-crystals (perturbation with controls)
- **I38T (treatment-emergent; structures 6FS7, 8T5W, 7KAF for A; 6FS9 for B).** The chelation geometry and overall pose are essentially unchanged (pose RMSD 0.17–0.35 A; four O–Mn contacts retained). What changes is the hydrophobic wall: sidechain-only ligand contacts ≤ 4.0 A at position 38 drop from 9–10 (Ile, A WT) to 6 (Thr) in A, and from 8 (Ile) to 3 (Thr) in B; Ile's branched double-methyl packing (CD1 as close as 3.58–3.73 A) is replaced by a single Thr methyl plus a polar hydroxyl. Natural background: Ile38 is present in 99.63% of unique A sequences (Val 0.37%) and 100% of B sequences.
- **E119D (7KBC).** Glu119 makes 4–7 direct sidechain contacts to E4Z in WT structures (OE2–O1 as close as 2.60 A) and coordinates Mn1 at 2.12–2.31 A. In 7KBC, Asp119 has **zero** sidechain atoms within 4.0 A of the ligand (nearest OD1–O1 = 4.11 A) and its Mn1 distance lengthens to 3.16 A — a direct, measured disruption of a catalytic/contact residue. Notably the ligand still chelates both Mn ions (pose RMSD 0.42 A), showing this mutant remodels the protein side of the site rather than ejecting the drug. Glu119/Glu120 is 100% conserved in both sequence sets, i.e., this variant is not part of sampled natural diversity.
- **A36V (8T5V).** Residue 36 is 8.0–8.93 A from the ligand (sidechain) in every structure, including the V36 mutant — it does **not** contact the drug directly; any effect must be allosteric/conformational. Natural A36 is Ala in 99.51% of A sequences (Thr 0.49%); position 36 is Phe in B and likewise non-contacting.
- Other monitored positions from the sequence side: E23 is 100% conserved in both species; A37 tolerates Ser in 6.06% of A sequences (B: Asn 99.34%); the E119-equivalent glutamate is invariant.

### 3.3 Controls and negative findings
- Numbering control: structure-derived sequences were aligned to the UniProt reference constructs; key residues match expected identities, and engineered substitutions read out correctly (Thr38 only in I38T entries, Asp119 only in 7KBC, Val36 only in 8T5V), ruling out register errors.
- 8T5W contains a second E4Z molecule whose centroid is 17.5 A from the nearest Mn — a crystal-packing site, correctly excluded; the active-site E4Z (5.6 A centroid-to-Mn) was used.
- No docking was performed and no predicted pose is reported; all contacts are measured from deposited coordinates. The prodrug marboxil itself is not the bound species: the PDB component formula matches the acid, and marboxil's carbonate mask removes the free chelating OH (HBD 0 vs 1) required for the observed O3–Mn2 contact.

### 3.4 What remains unmeasured
Co-crystallography demonstrates occupancy and geometry, not affinity. This analysis produced no Kd/ITC/SPR, no endonuclease IC50, and no viral-resistance fitness measurement; therefore the *magnitude* by which I38T/E119D weaken baloxavir acid cannot be quantified here (the structures show contact loss but retained bimetal chelation, so visual inspection alone cannot predict the resistance fold-change). Missing observations: (i) quantitative binding/enzymology on WT vs mutant PA-N with matched controls; (ii) a hydrolysis/activation assay for marboxil (only the structural chemistry of the mask was demonstrated); (iii) time-resolved data on treatment-emergent variant frequencies.

**Link 2 verdict:** physical engagement, pocket, interaction mode, and residue contacts = **direct measurement**, strengthened by **independent convergence** across nine A/B WT/mutant co-crystals; variant structural sensitivity = **perturbation with controls** (engineered mutants vs matched WT structures); affinity-level consequences remain unmeasured.

## 4. Bottom line
- **Link 1 (disease–target):** the PA-N endonuclease with its two-Mn His41/Glu80/Asp108/Glu119/Lys134 catalytic center is directly observed in influenza A and B structures and its catalytic residues are 99.82–100% invariant across 1,111 unique natural PA sequences despite only ~34–37% A-vs-B background identity; the pocket is statistically more conserved than the surrounding domain. Essentiality is strongly implied by constraint and architecture but was not causally tested here.
- **Link 2 (target–drug):** baloxavir acid (not the marboxil prodrug) is directly observed at full occupancy in the PA-N bimetal site in nine structures, chelating both Mn ions through O1/O2/O3 with a reproducible H-bond and hydrophobic network; engineered I38T and E119D measurably erode pocket contacts while A36V never contacts the ligand. The binding claim is direct and independently converged; the quantitative resistance effect is the remaining unmeasured quantity.
