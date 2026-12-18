# AAK1 in SARS-CoV-2 infection, and baricitinib at the kinase domain

Two separate claims were tested from primary records. The disease–target link was tested with raw CRISPR guide counts and RNA-seq counts. The target–drug link was tested with the PubChem structure of baricitinib, the AAK1 kinase-domain crystal structures, and the only baricitinib co-crystal structures in the PDB. No binding constant and no AAK1–baricitinib complex were available, so the second link stops at structural compatibility.

## Data and processing

Protein identity. UniProt Q2M2I8 (AAK1_HUMAN) is a 961-residue protein. The kinase domain is annotated as residues 46–315, with the proton-acceptor active site at Asp176. PDB entries mapped to this accession and used here are 4WSQ (1.95 Å, Rwork 0.181, Rfree 0.208, chains cover 29–345, ligand KSA) and 5L4Q (ligand LKB). 8GMC, 8GMD and 9QB5 were inspected only to list their ligands (YFV, ZRR, F7I).

Drug identity. PubChem CID 44205240, title Baricitinib. Formula C16H17N7O2S, InChIKey XUZMWHLSFXCVMG-UHFFFAOYSA-N. The 3D SDF was used for chemistry. An RCSB text search for the string “baricitinib” returned three entries: 6VN8 (JAK2 JH1, ligand 3JW, 1.90 Å, Rfree 0.215), 6WTO (also JAK2), and 4W9X (BMP2K, ligand 3JW, 2.14 Å, Rfree 0.229). The ideal SDF of chemical component 3JW has the same InChI as PubChem baricitinib, so 3JW is baricitinib, not a look-alike. None of the six AAK1 entries contains 3JW.

Disease–target counts. Raw sgRNA count matrices:

- GSE197962, GeCKO, Calu-3, columns WT, Alpha_1/2, Beta_1/2, Uninfected_1/2, Input_1/2. AAK1 has four guides; one (AAK1_4) is zero in every selected and uninfected column and was dropped by the count filter.
- GSE177543 and GSE177537, Brunello, HEK293-hACE2, SARS-CoV-2 strong and no-drug selections versus day-15 or T0 controls.
- GSE177541, vervet library, Vero E6, SARS-CoV-2 versus T0.
- GSE206996, three parallel count tables (Spike-mNeonGreen, VSVG-mNeonGreen, VSVG-Cre), Low versus High sorted populations.

Expression counts, used only as a regulation check: GSE147507 human raw counts (NHBE, A549, A549-ACE2, Calu-3, and two COVID-19 lung biopsies).

Scoring. For each guide, log2 fold change was log2(mean CPM_selected + 1) − log2(mean CPM_control + 1), after dropping guides whose total counts across the two conditions were below 20. The gene score is the median across guides. Rank is among genes with at least three guides. In a survival screen, knockout of a proviral gene enriches guides in the infected population, so the proviral direction is positive log2 fold change. GSE206996 is sorted the other way: ACE2 is strongly depleted in the Spike High bin relative to Low, so the proviral direction there is negative High−Low. A 20,000-draw permutation of guide fold changes supplied a null for the Calu-3 Alpha contrast. Wilcoxon tests on three or four guides are reported only as descriptive consistency checks; with n = 4 the smallest two-sided p is 0.125, so they cannot establish a hit.

Structures. Kinase sequences from chain A of 4WSQ, 4W9X and 6VN8 were aligned globally (match 1, mismatch −1, gap open −2, extend −0.5). Cα atoms of aligned pairs lying between 40 residues before the HRD motif and 20 residues after DFG were superimposed with Bio.PDB `Superimposer`. Baricitinib coordinates were moved with `Atom.transform(rot, tran)`, which is the convention that recovers a known rigid transform. Pocket contacts are heavy-atom distances.

## Link 1. Is AAK1 a host dependency in SARS-CoV-2 infection?

**Strength: not supported as a dependency. The public count matrices give an association-level negative result, with one non-significant trend in the right direction. This is not a causal or perturbation-with-controls demonstration that AAK1 is required.**

Positive controls behaved as a proviral gene should, which is what makes the AAK1 result interpretable.

| Screen | Contrast | ACE2 median log2FC | ACE2 rank | AAK1 median log2FC | AAK1 guides | AAK1 rank (fraction) |
|---|---|---:|---:|---:|---:|---|
| GSE197962 Calu-3 | WT vs uninfected | +3.34 | 2 / 17,514 | −2.29 | 3 | 14,086 (0.80) |
| GSE197962 Calu-3 | Alpha vs uninfected | +1.79 | 57 / 17,871 | +0.53 | 3 | 2,563 (0.14) |
| GSE197962 Calu-3 | Beta vs uninfected | +1.66 | 137 / 17,572 | +0.65 | 3 | 2,158 (0.12) |
| GSE177543 HEK-ACE2 | strong selection vs day 15 | +2.44 | 4 / 19,103 | −0.45 | 4 | 18,375 (0.96) |
| GSE177543 HEK-ACE2 | no-drug vs day 15 | +4.53 | 1 / 19,103 | −0.31 | 4 | 16,919 (0.89) |
| GSE177537 HEK-ACE2 | strong selection vs T0 | −0.16 | 14,841 / 19,108 | −0.05 | 4 | 11,684 (0.61) |
| GSE177537 HEK-ACE2 | low-MOI vs T0 | −0.37 | 16,017 / 19,108 | −0.14 | 4 | 12,208 (0.64) |
| GSE177541 Vero E6 | SARS-CoV-2 vs T0 | +4.15 | 1 / 18,336 | −0.42 | 4 | 7,091 (0.39) |
| GSE206996 Spike sort | High − Low | −2.32 | 1 / 19,035 (proviral direction) | +0.67 | 4 | 18,639 (0.98; opposite of proviral) |

AP2M1, the AP-2 subunit that AAK1 phosphorylates, was enriched in Calu-3 (rank 606/17,514 in the WT contrast, fraction 0.035; Alpha fraction 0.051) and depleted in the Spike High bin (fraction 0.020), so the endocytic adaptor scores as proviral where the screen works. AAK1 does not follow it. GAK, the closest paralogue, is also null in these contrasts except a modest enrichment in GSE177543 no-drug (fraction 0.027) that is not repeated in the strong-selection arm.

The Calu-3 Alpha contrast is the only one in which all retained AAK1 guides move slightly positive (guide log2 fold changes 0.11, 0.53, 0.63). A permutation null of random 3-guide medians from that screen puts the AAK1 median at empirical p = 0.17 (null 95th percentile 1.00; ACE2’s median has empirical p = 0.006). The WT contrast goes the other way, and the fourth AAK1 guide is absent from the infected and uninfected counts, so the gene is not robust inside this one experiment. GSE177537 does not recover ACE2 either (ACE2 fraction 0.78), so that screen is not evidence against AAK1; it is an uninformative contrast. The screens that do recover ACE2 (Calu-3 Alpha/Beta aside, Vero, HEK day-15, Spike sort) place AAK1 in the middle or in the antiviral direction.

Expression does not rescue a dependency claim. In GSE147507, AAK1 is expressed (log2 CPM about 4.5–6.7 in mock NHBE, A549 and Calu-3). Infection changes it little: Calu-3 log2 fold change +0.77 (Welch p = 0.016), A549-ACE2 series 16 +0.40 (p = 0.035), NHBE −0.34 (p = 0.074), other A549 series between −0.18 and +0.25. ISG15, the interferon control, moves by +2.5 to +4.3 in the same Calu-3 and A549-ACE2 series. Two COVID-19 lung biopsies versus two healthy biopsies show lower AAK1 counts, but n = 2 and the biopsies are not matched cell compositions, so that contrast is descriptive only.

What is missing for a stronger claim. A dependency would need a focused perturbation with controls: AAK1 knockout or catalytic-dead knock-in versus non-targeting and versus AP2M1, in a cell that supports authentic SARS-CoV-2, with a measured effect on entry or yield, and a rescue by an AAK1 cDNA that is not itself a guide target. The genome-wide counts do not show that phenotype. They show the opposite of the positive controls in the screens that are internally valid.

## Link 2. Does baricitinib engage the human AAK1 kinase domain directly?

**Strength: direct engagement is not measured. What the coordinates support is structural compatibility by homology transfer from a paralogue co-crystal, which is a prediction, not a binding measurement.**

Direct observations.

- Baricitinib (PubChem CID 44205240) and PDB component 3JW are the same molecule (identical InChI, Morgan fingerprint Tanimoto 1.0).
- 3JW is built into the ATP site of BMP2K (4W9X) and of JAK2 (6VN8). It is not built into any AAK1 crystal in this set.
- AAK1 and BMP2K kinase domains share 232/300 aligned residues (identity 0.773). AAK1 and JAK2 share 105/250 (identity 0.420).
- Superposition of the ATP-site core (80 Cα pairs around HRD/DFG) puts BMP2K onto AAK1 with RMSD 1.30 Å. The same core for JAK2 is 5.66 Å over 56 pairs, so JAK2 is a poorer structural template.
- After that transform, the baricitinib centroid from 4W9X lies 1.29 Å from the centroid of the AAK1 co-crystal ligand KSA in 4WSQ. Twenty-four of 26 baricitinib heavy atoms (0.92) fall within 3 Å of some KSA atom; the median nearest-atom distance is 0.97 Å. The same transfer of LKB from 5L4Q onto KSA gives a centroid shift of 1.10 Å, so two real AAK1 ligands agree at about the same tolerance as the transferred baricitinib. The JAK2-derived pose is looser (centroid 2.35 Å from KSA, 0.81 of atoms within 3 Å).
- Of 19 BMP2K residues with a heavy atom within 4 Å of baricitinib, 15 are identical in AAK1. The 5 Å shell around the transferred pose is 20/24 identical. The four substitutions are AAK1 Ala58/Ile59/Asp127/Phe128 versus BMP2K Ser63/Thr64/Glu131/Tyr132. Asp versus Glu is the hinge carbonyl that accepts the ligand hydrogen bond; Phe versus Tyr is the gatekeeper-adjacent residue.
- In the experimental BMP2K complex the hinge contacts are short: pyrrolopyrimidine N (atom NAT) to Glu131 O at 2.77 Å, and N1 to Cys133 N at 3.15 Å. After rigid transfer onto AAK1 those become 3.51 Å (Asp127 O) and 3.50 Å (Cys129 N). They are in the right place and the right residue types, but they are longer than hydrogen-bonding distance. Five baricitinib atoms also sit within 2.0 Å of an AAK1 heavy atom (closest approach 1.61 Å, to Asn181). Zero atoms of the experimental KSA ligand are that close to the protein (KSA minimum 2.85 Å). A rigid pose copied from BMP2K therefore clashes and does not satisfy the hinge geometry without local adjustment.

Chemistry does not add an independent line. Morgan Tanimoto of baricitinib versus the AAK1 co-crystal ligands is 0.10–0.18 (KSA 0.106, LKB 0.182, XIN 0.102, YFV 0.144, ZRR 0.131, F7I 0.135). None of those ligands contains the pyrrolopyrimidine of baricitinib. Similarity to known AAK1 ligands is not evidence of binding.

What would be required to call this direct engagement. A co-crystal or cryo-EM complex of baricitinib in the AAK1 kinase domain, or a biophysical measurement on purified AAK1 kinase domain (enzymatic IC50, SPR, or ITC) with an inactive-site control and a JAK2 or BMP2K positive control run in the same assay. Docking or this homology transfer cannot supply that number. The rigid transfer already shows the unrefined pose is not a fit: hinge distances near 3.5 Å and five atoms inside 2 Å of the protein.

## Conclusion

The two links are not equally supported, and they do not form an evidenced chain.

AAK1 is expressed in the airway and intestinal cell models used for SARS-CoV-2, and its kinase domain is real and phosphorylated at the annotated active site. Across raw genome-wide knockout counts in which ACE2, and where relevant AP2M1 or CTSL, move as proviral genes, AAK1 does not. The best single contrast (Calu-3, Alpha) is a rank of about the 14th percentile and is not distinct from a guide-level null (permutation p = 0.17). Other valid contrasts put AAK1 at the null or in the wrong direction, including a Spike-versus-VSVG entry sort where ACE2, CTSL, AP2M1 and GAK are proviral and AAK1 is not. That is evidence against AAK1 being a strong, general host dependency in these models. It does not exclude a cell-type-specific or catalytic role that these dropout screens are underpowered to see.

Baricitinib is, as a chemical fact, the ligand in the BMP2K and JAK2 crystal structures. AAK1’s kinase domain is close enough to BMP2K (77% identity, 1.3 Å core RMSD) that the baricitinib pose lands in the AAK1 ATP site, on top of the experimental ligand KSA, with 15 of 19 contact residues conserved. That is a specific structural prediction of engagement. It is not engagement. The transferred coordinates clash, the hinge hydrogen bonds lengthen past 3.5 Å, and no AAK1–baricitinib complex or affinity measurement was in the public structures used here.

The chain as usually stated therefore has a weak, currently negative disease–target link and a predictive, not direct, target–drug link. Neither link was upgraded to compensate for the other.
