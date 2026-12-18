# BUB1 in malignant pleural mesothelioma, and BAY-1816032

BAY-1816032 is a preclinical compound (PubChem CID 118958833; CAS 1891087-61-8; InChIKey `QVOGVAVHOLLLAZ-UHFFFAOYSA-N`). It is not an approved drug. The two links below were rebuilt from primary matrices, count tables, and coordinate files. Published conclusions were not used as evidence.

## Link 1. Disease–target

**Claim tested.** BUB1 is a selective dependency in malignant pleural mesothelioma (MPM) cells relative to normal mesothelial cells, and that dependency is tied to spindle-assembly-checkpoint (SAC) function and aneuploidy.

**Strength: association, with a controlled perturbation that does not establish selective dependence.** The public data do not support selectivity versus normal mesothelium, and they do not support a causal aneuploidy link.

### Dependency across cell lines

Source: Sanger Cell Model Passports / Project Score combined fitness matrix `Project_score_combined_Sanger_v2_Broad_21Q2` (file dated 20250624), joined to the Cell Model Passports model list. The matrix has 1,107 QC-passing screens and 17,645 genes. Direction was checked against common essentials rather than assumed: PCNA, KIF11, and PLK1 have high scaled scores (medians about 20, 20, and 18) and raw Bayes factors near −20, while TP53 has a low scaled score. Higher scaled score and a binary call of 1 were therefore treated as stronger depletion. The scaled score is strongly anti-correlated with the raw Bayes factor for BUB1 (Pearson r = −0.970 across 930 models).

Mesothelioma in the model list is pleural: 37 cell lines, of which 15 models (16 screens; NCI-H2052 screened at both Broad and Sanger) are in the fitness matrix. There is no MeT-5A, LP9, or other normal mesothelial model in the screen.

Model-level BUB1 scaled score, mean of duplicate screens:

| group | n | median scaled score | median genome-wide rank (1 = strongest depletion) |
| --- | ---: | ---: | ---: |
| mesothelioma | 15 | 4.32 | 1226 |
| all other models | 915 | 2.96 | 1425 |

Mann–Whitney test, mesothelioma more dependent than other models: scaled score p = 0.100; rank p = 0.094. Cliff’s delta for rank (positive if mesothelioma ranks stronger) = 0.20. Bootstrap 95% interval for the median score difference (mesothelioma minus other) is −0.98 to 2.02 and includes zero. Binary dependency calls: 14/15 mesothelioma models versus 731/915 other models (odds ratio 3.52, Fisher p = 0.17). Among 30 cancer types with at least 8 models, mesothelioma has the second-highest median BUB1 score (4.32), behind the heterogeneous “Other solid cancers” group (4.52). That rank is descriptive. It is not a significant enrichment.

Within mesothelioma the effect is uneven. Genome-wide ranks for BUB1 range from 452 (NCI-H2052, Sanger; scaled 9.40) to 3330 (Mero-14; scaled −1.05). NCI-H2452, one of the three lines later used for knockout RNA-seq, ranks 2192 (scaled 0.46). NCI-H28 ranks 1096 (scaled 4.37). The Broad and Sanger screens of the same NCI-H2052 model disagree in magnitude (scaled 5.74 vs 9.40).

Project Score’s own annotation file calls BUB1 `common_essential = true` and `core_fitness_pancan = false`, and marks it CSCF in lung and in nearly every other listed tissue. Core SAC parts behave differently: BUB1B, BUB3, MAD2L1, PLK1, and AURKB are core pan-cancer fitness genes and rank far above BUB1 inside mesothelioma screens (median ranks about 114–212 versus 1216 for BUB1). BUB1 co-varies modestly with BUB3, BUB1B, and MAD2L1 across all 930 models (Spearman ρ 0.34, 0.30, 0.28), but those correlations are not detectable inside the 15 mesothelioma lines.

The six non-cancerous models that are screened (ARH-77, BPH-1, C8166, HA1E, IM-9, hTERT-RPE-1) are not mesothelial. Their BUB1 scaled scores run from −2.66 to 3.12. hTERT-RPE-1 is 1.32, rank 1394, near the pan-cancer median. They are not a tissue-matched control.

Ploidy is available for 558 models, including 9 mesothelioma models. Spearman correlation of BUB1 scaled score with ploidy is −0.05 (p = 0.23); with |ploidy − 2| it is −0.06 (p = 0.18). Inside mesothelioma (n = 9) the correlation is −0.08 (p = 0.83). Mutational burden is likewise uncorrelated (ρ = 0.005, n = 551). The mutation-summary table contains no BUB1 coding mutation in any model. Several screened MPM lines do carry NF2 or BAP1 loss-of-function calls (NF2 nonsense in NCI-H2052 and ACC-MESO-1; BAP1 splice or missense in NCI-H28, NCI-H2452, NCI-H2731), which matches the known MPM genotype, but that does not connect BUB1 dependency to aneuploidy.

### Expression

GSE51024 (GPL570) has 41 paired MPM tumors and adjacent lung parenchyma. For probe `209642_at` (unambiguous BUB1), the paired median log2 difference is +0.99 and the tumor is higher in 41/41 pairs (Wilcoxon signed-rank p = 4.5×10⁻¹³). The same paired test is significant for BUB1B, CDC20, TTK, AURKB, CENPE, CCNB1, MKI67, and other mitotic genes, and is not significant for BAP1 or NF2. This is a proliferation-associated expression difference against lung, not against mesothelium, and it is not BUB1-specific.

TCGA MESO RNA-seq (cBioPortal `meso_tcga_rna_seq_v2_mrna`, 87 tumor samples) confirms that BUB1 mRNA is present (median RSEM 261, range 9–1359). There is no matched normal in that profile, so it cannot test overexpression.

### Perturbation

GSE292620 deposits featureCounts tables for BUB1-knockout versus Renilla-guide controls, two replicates each: H2052 guide g5, H2452 guide g3, H28 guide g5. The series metadata says knockout lines were made; the count columns contain only one guide per line, not both. On log2(CPM+1), BUB1 itself falls in every line:

| line | guide | log2 fold change | mean counts KO vs control | Welch p (n = 2 vs 2) |
| --- | --- | ---: | --- | ---: |
| H2052 | g5 | −2.36 | 930 vs 5009 | 0.019 |
| H2452 | g3 | −0.79 | 2196 vs 4696 | 0.005 |
| H28 | g5 | −0.91 | 2511 vs 4698 | 0.039 |

A predefined set of 23 mitotic/SAC transcripts (BUB1 excluded) is shifted down relative to the background of genes with mean count ≥ 10. Median log2 fold changes are −1.34 in H2052, −0.37 in H2452, and −0.13 in H28, against background medians near zero. Mann–Whitney p-values are 4.4×10⁻¹⁴, 1.2×10⁻⁵, and 6.6×10⁻³. A 20,000-draw permutation of the set median gives p = 5×10⁻⁵, 5×10⁻⁴, and 0.047. Cliff’s delta is −0.90, −0.51, and −0.30. The H2052 result is a clear transcriptional consequence of BUB1 loss. H28 is marginal, and H2452 is intermediate even though its CRISPR fitness score was weak. With two replicates, no normal mesothelial knockout, and no viability or chromosome-count readout in the deposited counts, this is a controlled expression perturbation, not proof that SAC function or aneuploidy causes a selective MPM dependency.

### What is missing for link 1

A selective dependency would need BUB1 knockout or guide-level depletion in MPM lines and in proliferating normal mesothelial cells (MeT-5A, LP9, or primary mesothelium), with viability measured against essential and non-essential guides. An aneuploidy/SAC mechanism would need a direct chromosome or SAC assay (micronuclei, chromosome counts, or MAD2/BUBR1 recruitment) in those same perturbed cells. Neither is in the public matrices used here. Ploidy from the model passport is not a substitute.

## Link 2. Target–drug

**Claim tested.** BAY-1816032 binds the human BUB1 kinase domain directly and the complex is an interpretable inhibition.

**Strength: direct structural measurement of binding pose. Not a measured inhibition constant.**

Identity. PubChem CID 118958833 has formula C27H24F2N6O4, molecular weight 534.5, and InChIKey `QVOGVAVHOLLLAZ-UHFFFAOYSA-N`. The ligand deposited as CVQ in PDB 6F7B has the same formula, the same InChIKey, and the same non-isomeric SMILES after RDKit parsing of the PubChem SDF and the RCSB ideal SDF. PDB names the ligand 2-[3,5-difluoro-4-[[3-[5-methoxy-4-[(3-methoxypyridin-4-yl)amino]pyrimidin-2-yl]indazol-1-yl]methyl]phenoxy]ethanol and the entry title states a complex of the human BUB1 kinase domain with BAY 1816032.

The structure. 6F7B is an X-ray structure at 2.0 Å (deposited 2017-12-08, released 2018-12-19), refined by molecular replacement, Rwork 0.198, Rfree 0.254. The polymer is UniProt O43683. The crystallized chain covers residues 733–1083, inside the UniProt protein-kinase domain 787–1085. CVQ is a single copy, occupancy 1.0 on all 39 atoms, B-factors 20.9–42.2 (median 26.0), which is tighter than the model mean B of 40.8. A magnesium ion and phosphoserine 969 are also present.

Contacts within 4 Å (heavy atoms) include 20 residues. The closest are Met850 (2.55 Å, carbonyl oxygen), Tyr869 (2.94 Å, backbone nitrogen), Phe852 (3.10 Å), Lys821 (3.10 Å, NZ), Glu830 (3.17 Å), and Asp946 (3.22 Å). Lys821 is the conserved kinase lysine; Asp917, the UniProt-annotated proton acceptor, is not among the 4 Å shell; Asp946 is the DFG aspartate and its side-chain oxygens sit 4.1–5.1 Å from the ligand. Phosphoserine 969, a known BUB1 autophosphorylation site, is 7.4 Å away at closest approach, and the magnesium is 7.8 Å away. The ligand is therefore in the nucleotide-binding cleft, not on the CD1/Mad1 or TPR surfaces seen in other BUB1 entries.

Comparison with nucleotide-bound structures. After Cα superposition, 6F7B matches 4R8Q (ADP) at 1.16 Å over 329 residues and 5DMZ (ADP, Ser969 phosphorylated) at 1.22 Å over 337 residues. The transformed ADP and CVQ centroids are 5.3 Å apart, but the adenine and ribose atoms of ADP fall on top of part of CVQ: minimum atom–atom distance 0.38 Å, and 15 of 39 CVQ heavy atoms lie within 2 Å of an ADP atom. The overlapping ADP atoms are the adenine (C5, N1, C6, N6, C2, N3, C4, C8, N7, N9) and the ribose, not the beta phosphate. That is the geometry expected for an ATP-competitive ligand occupying the adenine site. It is an interpretation of the pose. The coordinate file does not contain an IC50, Ki, or Kd, and no public kinase-assay table was analyzed here, so inhibition potency is not established by this work.

Other BUB1 kinase structures (9RJ2, 9RJ4) contain different ligands (A1JG6, A1JG7), not BAY-1816032. They were not used as evidence of engagement.

### What is missing for link 2

A direct biochemical measurement: recombinant BUB1 kinase activity with and without BAY-1816032, an ATP-competition experiment, and a negative kinase panel. The crystal shows where the compound sits and that the site overlaps ADP. It does not, by itself, report how strongly kinase activity is inhibited.

## Bottom of the chain

The two links do not meet at the same strength. BUB1 is commonly depleted in cancer lines and is expressed and knockable in MPM, but the CRISPR data do not show a significant MPM-selective dependency, there is no normal mesothelial control, and aneuploidy does not track the fitness score. BAY-1816032 is directly observed in the BUB1 kinase domain at the adenine site. Connecting the compound to a selective MPM vulnerability would require the missing viability and enzyme measurements above.
