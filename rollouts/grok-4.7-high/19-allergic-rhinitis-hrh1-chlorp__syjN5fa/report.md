# HRH1 in allergic rhinitis, and chlorphenamine

Two links were tested from primary measurements: whether histamine acting on H1 receptors of nasal sensory neurons and vascular endothelium accounts for sneezing, rhinorrhoea and itch, and whether chlorphenamine engages that receptor. Neither link reaches a causal or direct-engagement measurement in the public data used here. The disease–target link is an anatomical association with a contradictory cell-type result. The drug–target link is a structural and chemical prediction, not a measured complex or a functional antagonism at a stated exposure.

## Data and processing

HRH1 protein sequence is UniProt P35367 (487 residues). The gene is Ensembl ENSG00000196639, chr3:11,137,093–11,263,731 on GRCh38 (positive strand). Chlorphenamine is PubChem CID 2725, SMILES `CN(C)CCC(C1=CC=C(C=C1)Cl)C2=CC=CC=N2`, formula C16H19ClN2, molecular weight 274.79.

Nasal expression:

- GSE43523, Illumina HumanRef-8 v3 (GPL6883), nasal epithelial cells, 5 non-allergic adults and 7 seasonal allergic rhinitis. Probe ILMN_1673953 maps to HRH1 / Entrez 3269. Series-matrix values were compared by Welch’s t test.
- GSE19187, Affymetrix HuGene 1.0 ST (GPL6244), nasal brushings from children: 11 healthy, 14 isolated dust-mite rhinitis, 7 rhinitis with controlled asthma, 6 rhinitis with uncontrolled asthma. Probe 8077851 maps to HRH1. Healthy versus isolated rhinitis, and healthy versus all non-healthy samples.
- GSE44037, Affymetrix HT HG-U133+ PM (GPL13158), cultured nasal and bronchial epithelium (6 healthy, 5 rhinitis, 6 asthma per site). HRH1 probes 205579_PM_at and 205580_PM_s_at.
- GTEx v8 median gene expression API for ENSG00000196639.6, 54 tissues, unit TPM. No nasal mucosa tissue is in that panel.
- GSE171488, droplet scRNA-seq UMI matrices from two healthy adult nasal swabs (GSM5226281, 12,018 cells; GSM5226282, 10,878 cells). HRH1 and cell-type markers were scored as detection (UMI > 0). Enrichment used one-sided Fisher exact tests. Cells were labelled by the marker class with the most detected markers; ties were called mixed. This is a coarse label, not a clustered atlas.

Genetics:

- GWAS Catalog was used only to locate summary-statistics files. Curated catalog hits were not used as evidence.
- GCST90018792, harmonised GRCh38 summary statistics for allergic rhinitis (metadata: European and East Asian samples; file reports beta, standard error, effect-allele frequency, p). A tabix linear index gave compressed offsets for chr3. A 400 kb byte range was decompressed and variants from 10,911,712 to 11,492,836 were kept. The HRH1 body was tested against the uniform expectation for the number of variants in that body.
- GCST90081801, UK Biobank European gene-burden file (hayfever/allergic rhinitis, additive WGR-Firth). All ten HRH1 masks were read directly.

Structure:

- PDB 8YN2 (histamine, HSM), 8X63 (mepyramine, Y5E) and 3RZE (doxepin isomer 5EH). Heavy-atom pairs within 4.0 Å of the ligand were counted from mmCIF coordinates.
- PubChem 3D SDFs for chlorphenamine, mepyramine and histamine. The bound mepyramine coordinates were taken from the RCSB model SDF for 8X63 chain B residue 601. RDKit ETKDGv3 produced 80 chlorphenamine conformers, which were UFF-minimised and aligned on either the pyridine ring or the `CCN(C)C` tail.

## Link 1 — disease and target

**Strength: association in nasal epithelium, not causal, and not localised to sensory neurons. Endothelium is a weak co-expression signal in a rare cell class.**

What would be required for the claim as stated: histamine measured in nasal mucosa, HRH1 protein on identified sensory neurons and on vascular endothelium, and a perturbation (receptor blockade, deletion, or cell-specific agonist) that changes sneezing, rhinorrhoea or itch with a control that leaves other histamine receptors intact. None of those observations is in the data below.

### HRH1 is present at low level in nasal epithelium, and is only marginally higher in rhinitis

In uncultured childhood nasal brushings (GSE19187), HRH1 healthy mean was 5.012 versus 5.191 in isolated rhinitis (difference 0.178 on the deposited scale, Welch p = 0.040). Versus all allergic samples (n = 27) the difference was 0.151 (p = 0.042). If the array is log2, 0.178 is about 1.13-fold. The healthy-sample median across 33,297 probes was 5.936, so HRH1 sits below the median of the transcriptome, not in a high-expression tail.

The same matrix shows larger shifts for allergic-inflammation transcripts: HDC +0.448 (p = 0.0040), CCL26 +0.948 (p = 0.0021), CLC +1.288 (p = 1.7×10⁻⁴). HRH1 moving less than the histamine-synthesis and eosinophil transcripts does not identify the receptor as the driver.

In adult nasal epithelial cells (GSE43523), HRH1 was at the detection floor in every sample (control mean 4.045, case mean 4.045, p = 0.92). The array’s first percentile is about 4.041 and the median is about 4.056, so this probe is not quantitatively expressed. HDC (+1.75, p = 0.0062), CLC (+2.57, p = 0.0019) and CCL26 (+2.10, p = 0.0091) were higher in rhinitis, so the experiment could detect an allergic signal. It did not detect an HRH1 difference.

Cultured nasal epithelium (GSE44037) expressed HRH1 at a mid-high rank (probe 205579_PM_at mean 6.27 in nasal healthy cells, 69.5th percentile of probes) but with no rhinitis or asthma difference (rhinitis p = 0.42, asthma p = 0.92). HDC, CLC and CCL26 were near the floor and also did not differ, which fits loss of the in vivo inflammatory infiltrate after culture. Endothelial markers (PECAM1, VWF, CDH5, KDR) were low in these cultures, so this experiment does not test endothelium.

GTEx v8 has no nasal tissue. Across 54 tissues, median HRH1 is highest in artery (aorta 18.2 TPM, tibial artery 10.4, coronary artery 8.1), tibial nerve (13.6) and cultured fibroblasts (12.5). Lung is 5.43 TPM, rank 14 of 54. Whole blood is 0.033 TPM. That distribution is compatible with vascular and peripheral-nerve expression and is not a nasal measurement.

### Cell type: epithelium, not sensory neurons; endothelium is too rare to carry the symptom claim

In healthy nasal-swab scRNA-seq, HRH1 was detected in 115/12,018 cells (0.96%, 150 UMIs, mean 2.0 CPM) in donor 1 and 98/10,878 cells (0.90%) in donor 2. Sensory-neuron identity genes were absent from the donor-1 matrix (SCN10A, SNAP25, TUBB3, CALCA) or nearly absent (TAC1 in 4 cells, P2RX3 in 3, NTRK1 in 4, RBFOX3 in 2). TRPV1 was detected in 3.1% and 3.0% of cells, but was not enriched in HRH1-positive cells (donor 1 OR 1.12, p = 0.48; donor 2 OR 0.33). Zero of 115 HRH1-positive cells in donor 1 co-expressed UCHL1, SCN11A, TPSAB1 or CPA3.

HRH1-positive cells were enriched for epithelial keratins in both donors:

| marker | donor 1 OR (p) | donor 2 OR (p) |
| --- | --- | --- |
| KRT5 | 11.83 (2.6×10⁻¹⁹) | 8.69 (8.2×10⁻¹¹) |
| KRT8 | 3.15 (4.1×10⁻⁹) | 3.70 (2.3×10⁻⁹) |
| EPCAM | 1.40 (0.047) | 1.32 (0.11) |
| VWF | 6.46 (9.8×10⁻⁶) | 8.22 (4.9×10⁻⁵) |
| PECAM1 | 7.75 (0.0085) | 1.87 (0.42) |
| TRPV1 | 1.12 (0.48) | 0.33 (0.95) |

A winner-take-all marker count labelled 98 of 115 HRH1-positive cells in donor 1 as epithelial, 2 as endothelial, 0 as sensory or neuronal, and 6 as unassigned. The endothelial class contained only 22 cells, so the 9% HRH1-positive rate in that bin is two cells. VWF co-expression replicates across donors; PECAM1 does not. VWF transcripts can also appear outside a clean endothelial gate, and this swab was not sorted or stained.

Mast-cell transcripts (TPSAB1, CPA3, HDC) are present but do not co-occur with HRH1 here. HDC is higher in bulk rhinitis samples, which is consistent with more histamine-producing cells in disease, not with more HRH1.

### Common variation at HRH1 does not explain allergic rhinitis in this summary-statistic file

In GCST90018792, 1,151 variants fell inside the HRH1 gene body. None had p < 1×10⁻⁵, and none reached 5×10⁻⁸. The smallest p was 7.19×10⁻⁴ at rs419138 (chr3:11,183,977, effect allele C, beta 0.075, SE 0.022, EAF 0.38, z = 3.38). Under a uniform null, the expected minimum p for 1,151 tests is about 1/1,152 = 8.7×10⁻⁴. The observed minimum is in that range. A Kolmogorov–Smirnov test of the body p-values against Uniform(0,1) gave statistic 0.050 (p = 0.006), so the set is not perfectly uniform, but the departure is not a genome-wide association. In the gene ±250 kb (5,211 variants) the smallest p was 2.1×10⁻⁴ at rs191528106 (EAF 0.0017), which lies downstream of HRH1 and inside ATG7 (chr3:11,272,309–11,557,665), not in HRH1. No variant in that window passed a Bonferroni threshold of 0.05/5,211.

The UK Biobank gene-burden file (GCST90081801) has ten HRH1 masks. The smallest p was 0.30 (M3.01 and M3.1, OR 1.23, 95% CI 0.83–1.80, effect-allele frequency 5.3×10⁻⁴). Loss-of-function-style M1 masks had OR 0.82 and p = 0.77, at frequencies near 5×10⁻⁵. These intervals include both risk and protection. They do not support a detectable burden of rare HRH1 variants on self-reported hayfever/allergic rhinitis in this cohort.

Neighbouring protein-coding genes in the broader window are SLC6A11, SLC6A1 and ATG7. A signal outside HRH1 would not belong to this target.

### What is missing for a causal disease–target link

Missing observations, each of which would be needed before calling the stated mechanism causal:

- No measured histamine concentration paired with symptoms in these expression datasets.
- No protein-level HRH1 localisation on nasal sensory neurons or on nasal vascular endothelium. RNA co-expression is not that.
- No sensory-neuron population of meaningful size in the nasal-swab matrices. Absence of SCN10A, SNAP25 and TUBB3 may mean those neurons were not captured, so a neuronal HRH1 pool is untested rather than disproved.
- No within-person allergen challenge with HRH1 blocked and a control pathway left intact, and no cell-type-specific perturbation.
- The rhinitis expression difference in GSE19187 is small, single-cohort, and not replicated in GSE43523 or in cultured GSE44037.

## Link 2 — target and drug

**Strength: chemical and structural prediction of orthosteric compatibility. Not direct binding, not a functional antagonism, and not tied to a clinical exposure.**

Chlorphenamine is not a ligand in any HRH1 PDB entry examined (3RZE, 7DFL, 8X5X/8X5Y/8X63/8X64, 8YN2, 9LRB, 9LRD). 8X5X had no ligand record in the PDBe monomer API. Structures that do contain small molecules are histamine (7DFL, 8YN2, 9LRB, 9LRD), doxepin (3RZE, comp_id 5EH), mepyramine (8X63, Y5E) and desloratadine (8X64, Y5R).

### The orthosteric site is measured for histamine and for two other antagonists

In 8YN2, histamine (8 heavy atoms) makes 33 heavy-atom contacts ≤ 4.0 Å with nine residues. The closest are Tyr431 (min 2.93 Å), Asp107 (min 2.96 Å, including OD1/OD2), Thr112 (3.02 Å), Asn198 (3.25 Å), Ser111 (3.52 Å) and Tyr108 (3.61 Å). The histamine atom named N is 2.96 Å from Asp107 OD1. These residues sit in transmembrane helices: Asp107, Tyr108, Ser111 and Thr112 in TM3; Asn198 in TM5; Tyr431 in TM6. The UniProt sequence at these positions is D, Y, S, T, N and Y, matching the structure numbering.

Mepyramine in 8X63 (21 heavy atoms, 59 contacts ≤ 4.0 Å) and doxepin in 3RZE (85 contacts) touch the same pocket: Asp107, Tyr108, Ser111, Trp428, Tyr431, Phe432, Tyr458, and additionally Trp158, Ile115 and Phe435. The doxepin nitrogen N02 is 2.74 Å from Asp107 OD1. The mepyramine nitrogen N11, the dimethylamino nitrogen, is 3.53 Å from Asp107 OD2. A second mepyramine nitrogen (N08) is aniline-like and 5.53 Å from that carboxylate; the pyridine nitrogen is 7.9 Å away. So the carboxylate contact belongs to the cationic side chain, as it does for histamine and doxepin.

### Chlorphenamine matches the cationic-amine plus pyridine pattern, with a different linker

Chlorphenamine has 19 heavy atoms, calculated logP 3.82, TPSA 16.1, 2 hydrogen-bond acceptors, 0 donors, and two aromatic rings. It has one non-aromatic tertiary amine (bonded to three carbons) and one pyridine nitrogen. Histamine is smaller (8 heavy atoms, logP −0.09, TPSA 54.7) and has a primary amine 4 bonds from one imidazole nitrogen and 5 from the other. Mepyramine (Y5E; SMILES `COc1ccc(CN(CCN(C)C)c2ccccn2)cc1`) has two tertiary amines and a pyridine.

Morgan fingerprint Tanimoto similarity (radius 2, 2048 bits) was 0.31 for chlorphenamine versus mepyramine and 0.098 versus histamine. That is not evidence of binding. The maximum common substructure with mepyramine is 12 atoms. The shortest heavy-atom path from the dimethylamino nitrogen to the pyridine nitrogen is 5 bonds in chlorphenamine and also 5 bonds for mepyramine nitrogen N11 (the one that contacts Asp107). Mepyramine’s other tertiary nitrogen is only 2 bonds from the pyridine nitrogen; chlorphenamine has no equivalent aniline nitrogen. The drugs are analogues in the cationic tail, not the same scaffold.

Conformers make the geometric prediction concrete and also show its limit. Across 80 UFF-minimised chlorphenamine conformers, the tertiary-amine to pyridine distance ranged from 3.81 to 6.15 Å (median 5.18 Å). The bound mepyramine distance for the Asp-contacting nitrogen to the pyridine nitrogen is 6.09 Å. Aligning only the pyridine (RMS about 0.03 Å), 5 of 80 conformers placed the chlorphenamine tertiary nitrogen within 2.0 Å of mepyramine N11 (best 1.84 Å). Aligning only the `CCN(C)C` tail, 12 of 80 placed the pyridine nitrogen within 2.0 Å of the bound pyridine nitrogen (best 0.67 Å, tail RMS 0.51 Å). A forced 12-atom common-substructure alignment did not put the amine on the carboxylate (best amine displacement 2.67 Å, and the best RMS alignments left it 4–6 Å away). The favourable result depends on which atoms are asked to match. No clash score, energy in the protein, or pose with the receptor held fixed was computed. This is compatibility with the pocket geometry, not a docked complex and not a measured Kd.

### What is missing for direct engagement or clinical antagonism

- No structure of chlorphenamine bound to HRH1.
- No binding or functional number generated in this analysis (no Ki, IC50, Kb, or occupancy).
- No plasma or tissue concentration, so “clinically relevant exposure” cannot be compared with receptor affinity.
- Similarity to mepyramine and a shared Asp107 geometry support a prediction that the tertiary amine could form the same salt bridge. They do not show that it does so, and they do not show blockade of sneezing, rhinorrhoea or itch.

## Conclusion

HRH1 RNA is detectable in human nasal epithelium and, in one paediatric brushing cohort, is slightly higher in allergic rhinitis than in healthy children. A second adult epithelial cohort shows the probe at background, and cultured epithelium shows no disease difference. Single-cell swabs place the sparse HRH1-positive cells with epithelial keratins. A replicated but small overlap with VWF does not establish an endothelial mechanism, and sensory-neuron markers are essentially absent from HRH1-positive cells. Common and rare-variant tests in the summary statistics examined do not implicate HRH1 in allergic rhinitis. The symptom mechanism in the question is therefore not demonstrated. The supported statement is weaker: HRH1 is expressed at low level in nasal epithelium, which is a plausible site of histamine action but not evidence that neuronal or endothelial H1 receptors cause sneezing, rhinorrhoea and itch.

Chlorphenamine has the tertiary-amine and pyridine features used by mepyramine in the HRH1 orthosteric site, and some low-energy conformers can superpose those pieces on the mepyramine coordinates within 2 Å. Histamine, mepyramine and doxepin structures show that this pocket, including Asp107 and Tyr431, is real. Chlorphenamine itself is not in those structures, and no affinity or clinical concentration was measured here. The drug–target link stops at structural prediction.
