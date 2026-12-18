# SLC5A2 in HFrEF, and dapagliflozin engagement

The two links are not the same strength. Dapagliflozin is directly observed in the substrate-facing pocket of human SGLT2. Human genetic and expression data do not support SLC5A2 as a gene acting in the failing left ventricle. A clinical effect of the drug in HFrEF therefore cannot be read back as evidence that the target is expressed or genetically causal in that tissue.

## Link 1 — SLC5A2 and HFrEF

**Strength: association of the transcript with kidney, not with ventricular myocardium. No genetic association with non-ischemic HFrEF at the locus. Not causal, and not a perturbation of the target in heart.**

### Where the transcript is

GTEx v8 median TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz`, 56,200 genes, 54 tissues) places SLC5A2 (`ENSG00000140675.12`) in kidney and almost nowhere else that is relevant to HFrEF:

| Tissue | SLC5A2 median TPM | SLC5A1 median TPM |
| --- | ---: | ---: |
| Kidney cortex | 36.01 | 0.21 |
| Kidney medulla | 25.33 | 0.45 |
| Testis | 16.03 | 6.14 |
| Small intestine, terminal ileum | 0.74 | 97.91 |
| Heart, left ventricle | 0.023 | 45.42 |
| Heart, atrial appendage | 0.040 | 24.01 |
| Liver | 0.094 | 1.04 |
| Whole blood | 0.14 | 0.016 |
| Skeletal muscle | 0.025 | 0.040 |

The same file shows the heart markers behaving as expected: NPPA median 28,754 TPM in atrial appendage and 35.8 in left ventricle; TNNT2 2,786 TPM in left ventricle; MYH7 4,514 TPM in left ventricle. SLC5A2 is not co-expressed with those markers.

Sample-level gene counts from `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz`, joined to RNA-seq rows in `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt`:

| Tissue | Gene | n | Median counts | Fraction zero | Fraction ≥10 |
| --- | --- | ---: | ---: | ---: | ---: |
| Left ventricle | SLC5A2 | 432 | 1 | 0.322 | 0.009 |
| Left ventricle | SLC5A1 | 432 | 8,984 | 0 | 1.000 |
| Atrial appendage | SLC5A2 | 429 | 2 | 0.219 | 0.033 |
| Atrial appendage | SLC5A1 | 429 | 4,400 | 0 | 1.000 |
| Kidney cortex | SLC5A2 | 85 | 1,833 | 0 | 1.000 |
| Kidney cortex | SLC5A1 | 85 | 49 | 0 | 0.918 |

In every one of 432 left-ventricle samples, SLC5A1 counts exceeded SLC5A2 counts. The median ratio (SLC5A2+1)/(SLC5A1+1) was 0.0003. In kidney cortex the direction reversed in 79 of 85 samples (median ratio 52.8). Kidney medulla has only four RNA-seq samples, so that tissue is not a stable contrast.

An independent bulk panel, Human Protein Atlas `rna_tissue_consensus.tsv`, gives SLC5A2 52.2 nTPM in kidney and 0.0 nTPM in heart muscle, liver, and skeletal muscle. SLC5A1 is 70.5 nTPM in heart muscle and 497.5 nTPM in duodenum. The HPA single-cell table `rna_single_cell_type.tsv` puts SLC5A2 at 143.4 nCPM in proximal tubule cells, with the next renal epithelial types far lower, and puts SLC5A1 at 1,438 nCPM in enterocytes and 243 nCPM in cardiomyocytes. These are normalized summaries from HPA, not raw count matrices, so they corroborate tissue rank rather than add a second raw measurement.

The expression result is tissue specificity of the transcript. It is not a measurement in failing hearts, and GTEx donors are not an HFrEF cohort. The subject phenotype file used here only carries sex, age bin, and Hardy score.

### Human genetics

gnomAD v4.1 constraint (`gnomad.v4.1.constraint_metrics.tsv`, MANE-select ENST00000330498 / NM_003041.4, CDS 2,016 bp, 14 coding exons):

| Gene | LoF observed | LoF expected | LoF oe (lower–upper) | pLI | Missense z | Synonymous z |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| SLC5A2 | 69 | 69.67 | 0.990 (0.815–1.210) | 1.1×10⁻²³ | −0.73 | −1.56 |
| SLC5A1 | 36 | 67.40 | 0.534 (0.408–0.705) | 1.3×10⁻⁵ | +3.14 | +1.01 |

SLC5A2 is not loss-of-function constrained. Heterozygous loss is tolerated at the population level. That does not prove loss is harmless in every context; it does remove the usual human-genetic signal that the gene is intolerant to dosage change. SLC5A1 is only moderately depleted for loss-of-function variants and is missense-constrained, which is a different gene.

Common-variant association was tested in the non-ischemic HFrEF summary statistics GCST90726620 (GWAS Catalog metadata: trait “Non-ischemic heart failure with reduced ejection fraction”, GRCh37, 1-based, not harmonized, not sorted in the metadata sense but observed sorted by chromosome and position). The file header is `chromosome, base_pair_location, effect_allele, other_allele, beta, standard_error, effect_allele_frequency, p_value, rsid, logP, n_case, N_total, isq_het, p_het`. Metadata sample sizes are 940,805 European and 4,232 African unspecified. Per-variant `n_case` in the extracted window has median 4,307 (range 599–5,406) and `N_total` median 909,780 (range 8,031–931,611). The metadata total and the per-variant N are not the same quantity; tests below use the per-variant N.

Ensembl GRCh37 places SLC5A2 at chr16:31,494,323–31,502,181 (lifted from GRCh38 chr16:31,483,002–31,490,860). From the summary-statistic file, 2,156 variants were kept in chr16:30,995,528–32,002,015, a ±500 kb window. Variants with minor-allele frequency at least 0.01 and N at least 400,000:

| Window | Variants tested | Minimum p | Bonferroni | ACAT p | Genomic lambda |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gene body | 7 | 0.098 (rs144413428) | 0.69 | 0.92 | 0.27 |
| ±10 kb | 19 | 0.081 | 1 | 0.84 | 0.27 |
| ±50 kb | 230 | 0.0091 (rs146072049) | 1 | 0.80 | 0.44 |
| ±250 kb | 1,244 | 3.3×10⁻⁴ | 0.42 | 0.66 | 0.66 |
| ±500 kb | 2,023 | 1.90×10⁻⁵ (rs11645814) | 0.038 | 0.010 | 1.04 |

No variant in the gene body or within 50 kb reaches a Bonferroni threshold of 0.05. The gene-body lambda is below 1, with only seven variants, so it is not evidence of inflation; it is a small, null set. ACAT was used because Fisher’s combination treats variants as independent and is misleading in linkage disequilibrium. The ±500 kb ACAT p of 0.010 and Bonferroni p of 0.038 come from rs11645814 (beta 0.110, SE 0.0257, effect-allele frequency 0.339, z 4.28, N 726,680, 4,333 cases). That position is 347 kb proximal to SLC5A2. On GRCh37 it is not inside SLC5A2. The nearest protein-coding transcription start sites are PRSS8 (179 bp; the variant is just outside the annotated gene), PRSS36, KAT8, and BCKDK. It does not reach 5×10⁻⁸. A window-level p-value at this distance is not an SLC5A2 association.

Stricter filters (MAF ≥0.05 and N ≥700,000) leave the gene body null: five variants, minimum p 0.41 at rs9934336. The same rs11645814 remains the best hit in the ±500 kb window.

This is one HFrEF definition (non-ischemic reduced ejection fraction) and one summary-statistic file. It is not a rare-variant burden test in HFrEF cases, not a coding-variant PheWAS, and not colocalization with a kidney eQTL. Those are the missing observations that would be required to move this link from “no common-variant signal at the gene” to a positive or a firmly excluded genetic effect.

### Mechanism, kept separate from the drug result

The sequence and the structure say SLC5A2 is a sodium-glucose cotransporter, not a ventricular contractile protein. The canonical protein is 672 amino acids (ENSP00000327943). In the 8HEZ model a sodium ion sits against Ala73, Ile76, Ala389, Ser392, and Ser393, 10.0 Å from the nearest dapagliflozin heavy atom. That geometry is a transporter site. It does not show that inhibiting the transporter changes ejection fraction, and it does not show a cardiac site of action.

What would be needed for a disease–target causal claim, and is not in these data: SLC5A2 protein in human left-ventricular myocytes from HFrEF hearts; a controlled perturbation of SLC5A2 in a heart preparation with an ejection-fraction or load-independent contractile readout; or human alleles that alter SLC5A2 function and track HFrEF after accounting for the renal phenotype. None of those were produced here.

## Link 2 — dapagliflozin and human SGLT2

**Strength: direct measurement. The ligand in the experimental human SGLT2 map is dapagliflozin, and its heavy atoms contact a defined pocket. Selectivity versus SGLT1 is not established by a bound structure of this ligand on SGLT1; the pockets are highly similar.**

### Identity of the complex

RCSB 8HEZ is a cryo-EM model, resolution 2.8 Å by the FSC 0.143 criterion, associated with EMDB EMD-34705, deposited 2022-11-09. Entity 1 is human SLC5A2, chain A. Entity 2 is human MAP17 (PDZK1IP1), chain B. The non-polymer description of component LE6 is the IUPAC name of dapagliflozin, `(2S,3R,4R,5S,6R)-2-[4-chloranyl-3-[(4-ethoxyphenyl)methyl]phenyl]-6-(hydroxymethyl)oxane-3,4,5-triol`.

The construct sequence is the canonical 672-residue protein plus an N-terminal `GPGS` extension. Author residue numbers in the model match the canonical sequence: residue 75 is Asn, 287 is Ser, 457 is Gln. Chain A contains residues 21–672 with 582 modeled amino acids, so the N-terminal tail and some loops are unmodeled. MAP17’s nearest heavy atom to LE6 is 18.3 Å (Phe40), so the ligand is on SGLT2, not on MAP17.

PubChem CID 9887712 (dapagliflozin) is C21H25ClO6, InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`, with the same isomeric SMILES stereo descriptor `/t17-,18-,19+,20-,21+/m1/s1`. LE6 in 8HEZ has 28 heavy atoms (21 C, 6 O, 1 Cl) and 30 bonds. Bond orders were assigned from the PubChem template and stereochemistry was perceived from the deposited coordinates. The resulting InChI is identical to CID 9887712, including the five stereocenters. That is a chemical identity check, not a docking pose. After Kabsch alignment the PubChem 3D conformer differs from the bound conformer by 1.98 Å heavy-atom RMSD, which is expected for a free conformer versus a bound one.

### Pocket and conformation

Twenty chain-A residues have at least one heavy atom within 4.0 Å of LE6. Thirteen are within 3.5 Å. Twenty-seven of 28 ligand heavy atoms have a protein neighbor within 4.0 Å, so the ligand is enclosed rather than a crystal-packing contact. Polar pairs at ≤3.5 Å:

| SGLT2 atom | Ligand atom | Distance (Å) |
| --- | --- | ---: |
| Gln457 OE1 | O6 | 2.64 |
| Ser287 OG | O4 | 2.68 |
| Asn75 ND2 | O5 | 2.80 |
| His80 NE2 | O5 | 2.87 |
| Glu99 OE2 | O5 | 3.05 |
| Lys321 NZ | O5 | 3.14 |
| Trp291 NE1 | O4 | 3.24 |
| Lys321 NZ | O3 | 3.30 |
| Phe98 O | O3 | 3.31 |
| Gln457 NE2 | O2 | 3.36 |
| Trp291 NE1 | O3 | 3.36 |
| Thr87 OG1 | O1 | 3.45 |

O2–O6 are the pyranose hydroxyls and ring oxygen. The aglycone (chlorophenyl, ethoxyphenyl) extends toward Phe98, Phe453, Asp454, Thr87, Leu84, Gly83, and Tyr526. Ordered water 902 is 2.49 Å from the ligand; waters 901 and 904 are 3.77 and 3.17 Å. At 2.8 Å these are distance contacts, not assigned hydrogen bonds with resolved protons. No occupancy refinement or interaction energy was computed.

The same pocket overlaps the glucose site. Human SGLT1–MAP17 with the fluorinated sugar KQC (PDB 7YNI, 3.26 Å) was superimposed on 8HEZ using Cα atoms of the 19 mapped pocket residues (Kabsch RMSD 0.90 Å). All 12 KQC heavy atoms fall within 3.5 Å of LE6. The sugar atoms of LE6 lie on KQC: C20 0.14 Å, C19 0.32 Å, C16 0.52 Å, O5 0.61 Å. The distal aglycone does not: the ethoxy atoms C14, C15, and O1 are 8.3–9.2 Å from KQC. The bound state is therefore the substrate site occupied by a glucoside, with an aromatic extension outside the sugar volume. It is an outward-to-occluded inhibitor-bound transporter conformation in the sense that the sugar pocket is closed around the glucoside; a second SGLT2 conformation with and without ligand was not compared here, so the conformational label should not be pushed past what one map shows.

### Selectivity against SGLT1

Canonical SLC5A2 and SLC5A1 (664 amino acids, ENSP00000266088) align at 62.1% identity over 652 non-gap columns (32 gapped positions in a global alignment). Of the 19 residues used as the contact set, 15 are identical. The four substitutions are SGLT2 Val95 / SGLT1 Ile98, Val157 / Ala160, Val286 / Leu286, and Ser287 / Thr287.

Human SGLT1–MAP17 bound to the inhibitor component 1YI (PDB 7WMV, 3.2 Å; title records LX2761) was superimposed on the same 19 Cα atoms (RMSD 0.71 Å, maximum Cα error 1.34 Å at Phe98/Phe101). After that transform, all 28 LE6 heavy atoms lie within 2.0 Å of some 1YI heavy atom (median nearest distance 0.57 Å, maximum 1.66 Å). The sugar atoms sit within 0.45–0.69 Å of 1YI. 1YI is not dapagliflozin: it has 37 heavy atoms (28 C, 6 O, 2 N, 1 S) rather than 28 (21 C, 6 O, 1 Cl). The overlay says the two inhibitors occupy the same volume in two homologous pockets. It does not measure a selectivity ratio.

Side chains at the four substitutions, after the same transform, remain close to the ligand: SGLT1 Ile98 CD1 is 2.71 Å from LE6 versus SGLT2 Val95 CG1 at 3.90 Å; SGLT1 Thr287 OG1 is 2.89 Å versus SGLT2 Ser287 OG at 2.68 Å; SGLT1 Leu286 CD1 is 3.70 Å versus Val286 CG1 at 3.43 Å; SGLT1 Ala160 CB is 4.69 Å versus Val157 CG2 at 3.50 Å. These are consistent with a tighter aliphatic contact at the SGLT1 equivalent of Val95 and a preserved hydrogen-bond geometry at Ser/Thr287. They are not an affinity measurement. No dapagliflozin-bound SGLT1 structure was in the RCSB entry set retrieved by title search (7SL8, 7SLA, 7WMV, 7YNI). A selectivity claim would need a binding or transport assay with a matched SGLT1 control, or a dapagliflozin–SGLT1 complex. That observation is missing.

Global Cα superposition of 375 identical residues gives RMSD 1.59 Å (median error 0.76 Å, 90th percentile 2.09 Å). The pocket is more conserved in geometry than the whole protein, which is why a whole-chain fit is the wrong frame for comparing ligands.

## What the chain does and does not say

Dapagliflozin engages human SGLT2 directly: same InChI as PubChem CID 9887712, buried in the sugar-binding pocket of the experimental 2.8 Å complex, with shortest contacts at Gln457, Ser287, Asn75, and His80. SGLT1 has the homologous pocket and binds a different inhibitor in the same volume, so selectivity is not settled by these coordinates.

SLC5A2 expression is kidney-proximal-tubule, not left ventricle. SLC5A1, not SLC5A2, is the paralogue present in ventricular and cardiomyocyte transcriptomes. SLC5A2 is not LoF-constrained, and common variants in its gene body are null for non-ischemic HFrEF in GCST90726620. The nearest suggestive variant in a ±500 kb window is 347 kb away at PRSS8 and is not genome-wide significant.

The supported chain is drug → SGLT2 protein, and SGLT2 transcript → kidney. The unsupported chain is SGLT2 → HFrEF myocardium. A hemodynamic effect of SGLT2 inhibition can still be real through the kidney, plasma volume, or another off-target, but those mechanisms were not tested in this analysis and must not be inferred from the SGLT2–dapagliflozin complex.

## Data and processing

Expression: GTEx v8 median TPM and the SLC5A1/SLC5A2 rows of the gene-count GCT, joined to RNA-seq sample attributes for heart and kidney. HPA consensus nTPM and single-cell nCPM were filtered to the same two genes.

Genetics: gnomAD v4.1 constraint table, MANE-select rows. GCST90726620 streamed from the EBI FTP summary-statistic file; variants were retained by GRCh37 coordinate. Gene coordinates came from Ensembl GRCh38 and were lifted with the Ensembl map endpoint, then checked against the GRCh37 overlap service. Windows were gene body, ±10 kb, ±50 kb, ±250 kb, and ±500 kb. Within each window, variants with MAF ≥0.01 and per-variant N ≥400,000 were tested by minimum p, Bonferroni, median chi-square lambda, and ACAT. A second filter used MAF ≥0.05 and N ≥700,000.

Structure: 8HEZ, 7WMV, and 7YNI mmCIF/PDB from RCSB. Ligand contacts are heavy-atom Euclidean distances. Sequence alignment is global Needleman–Wunsch (match 1, mismatch 0, gap open −1, extend −0.2). Pocket superposition is Kabsch on Cα of the 19 mapped contact residues. Ligand identity uses the PDB connectivity, RDKit bond-order assignment from the PubChem 3D SDF, and stereo perception from the deposited coordinates.

Recomputed counts are written by `/app/analysis/src/recompute_claims.py` to `/app/analysis/logs/recompute_claims.log`.
