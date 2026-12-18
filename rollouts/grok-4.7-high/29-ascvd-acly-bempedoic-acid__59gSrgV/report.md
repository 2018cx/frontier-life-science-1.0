# ACLY, LDL cholesterol, ASCVD, and bempedoic acid

Two links were tested separately from primary records. The disease–target link is not supported for ACLY at the level of human genetic causation. The drug–target link is a chemical and structural inference, not a measured complex.

## Data and processing

LDL cholesterol came from the European GLGC single-variant meta-analysis, GWAS Catalog accession GCST90239658, GRCh37 file `GCST90239658_buildGRCh37.tsv`, described in its own metadata as 1,320,016 European-ancestry participants. The chromosome 17 byte range 2,958,311,338–3,056,566,593 (98,255,256 bytes) was extracted and checked against that length. Variants from GRCh37 39,523,161–40,586,795 (ACLY ± 500 kb; Ensembl GRCh37 gene span 40,023,161–40,086,795, minus strand) were written to `LDL_GLGC_ACLY_pm500kb.tsv`: 16,642 variants, 15,115 SNPs.

Coronary artery disease came from the cross-ancestry meta-analysis GCST90132315, GRCh37, metadata sample size 1,378,170. Chromosome 17 was located by binary search and downloaded as bytes 2,794,224,505–2,883,170,381. The same ±500 kb window gave 6,933 variants. Harmonization kept biallelic SNPs and flipped alleles so the GLGC effect allele matched the CAD effect allele. 6,333 SNPs matched.

A smaller multi-ancestry LDL file, GCST90018961 (343,621 European plus 72,866 East Asian participants; MD5 `e0349781a252a43684cee5a41d39286b`), was used as a replication window. Its genome-wide lead in this interval is the same STAT5B cluster, not ACLY.

Gene coordinates are Ensembl GRCh37 overlap for chromosome 17:39,500,000–40,600,000. Expression is GTEx v8 median TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz`, 54 tissues) and the GTEx v8 independent cis-eQTL tar. Constraint is gnomAD v2.1.1 `lof_metrics.by_gene` for canonical transcript ENST00000352035. Coding-variant consequences are the Ensembl GRCh37 overlap for the ACLY gene body (24,187 variants).

Protein structures are RCSB entries 6HXH, 6O0H, 6UI9, 9R90, 5TDM, and 6UUW. Ligand ideal coordinates are the RCSB component SDF files. Bempedoic acid is PubChem CID 10472693. The CoA adduct is PubChem CID 71462327, titled “Bempedoic acid-CoA” and synonym ETC-1002-CoA. Contact residues are heavy atoms within 4.0 Å in the deposited coordinates.

## Link 1 — ACLY and LDL-C / ASCVD

**Strength: the public genetic data support association at this locus, but they assign the LDL association to neighboring genes and the CAD association to a different neighboring gene. They do not support a causal ACLY effect.**

ACLY is expressed broadly. In GTEx v8 the median TPM is 12.95 in liver, 61.25 in subcutaneous adipose, 63.50 in visceral adipose, 58.48 in aorta, 53.23 in coronary artery, 53.12 in tibial artery, and 17.36 in whole blood. The cross-tissue median is 38.73 (maximum 160.69 in cultured fibroblasts). Liver is therefore not the highest ACLY-expressing tissue in this dataset.

gnomAD v2.1.1 reports 15 observed loss-of-function variants against 61.29 expected (observed/expected 0.245, upper bound 0.377, LOF z 5.48, pLI 0.084, pRec 0.916). Missense observed/expected is 0.645 (upper 0.698, missense z 3.28). The gene is depleted for loss of function, but pLI is not in the strongly haploinsufficient range. No homozygous LoF genotype is counted (`obs_hom_lof` 0). Ensembl lists 728 missense, 25 frameshift, and 24 stop-gained variants in the gene body. The 36 variants with a clinical label are uncertain, benign, or likely benign. None is labeled pathogenic. That is constraint and clinical annotation, not a lipid phenotype.

Inside the ACLY body, the strongest GLGC LDL SNP is rs12952040 at 40,074,947: effect allele A, beta −0.0110, SE 0.00211, p = 2.0×10⁻⁷, EAF 0.126, N = 1,231,025. No ACLY-body SNP reaches 5×10⁻⁸. The same allele has CAD beta +0.0081, SE 0.0070, p = 0.246. The common missense SNP rs2304497 (UniProt natural variant at residue 175; GRCh37 40,065,774) has LDL beta −0.0107, p = 3.0×10⁻⁷, and CAD p = 0.202. The smallest CAD p-value inside ACLY is 0.00251 at 40,032,598, a variant with effect-allele frequency 0.9954 and only 80,569 cases, not a common signal.

The genome-wide LDL signals in the ±500 kb window sit in other genes:

| Gene | SNPs | Minimum LDL p | Lead | LDL beta | LDL p < 5×10⁻⁸ | Minimum CAD p |
|---|---:|---:|---|---:|---:|---:|
| ACLY | 758 | 2.0×10⁻⁷ | rs12952040 | −0.0110 | 0 | 0.00251 |
| LEPREL4 | 185 | 7.47×10⁻¹⁰ | rs13412 | −0.0090 | 3 | 0.00225 |
| STAT5B | 913 | 5.17×10⁻¹⁰ | rs9895297 | +0.0089 | 2 | 6.4×10⁻⁷ |
| STAT5A | 365 | 4.66×10⁻¹⁰ | rs9908237 | +0.0089 | 6 | 7.7×10⁻⁷ |
| STAT3 | 877 | 1.66×10⁻¹⁰ | rs12942547 | +0.0090 | 8 | 2.5×10⁻⁷ |
| DHX58 | 153 | 0.00125 | rs76296207 | +0.0096 | 0 | 2.51×10⁻¹⁵ |

The LDL lead in the window is rs2354155 at 40,546,652, intergenic just downstream of PTRF/STAT3: beta +0.0102, SE 0.00149, p = 6.64×10⁻¹², EAF 0.473, N = 1,182,365. Its CAD beta is +0.0221, SE 0.00455, p = 1.22×10⁻⁶. STAT5B, STAT5A, and STAT3 leads have nearly the same LDL effect (beta about +0.0089) and concordant CAD effects (beta about +0.022, p from 2.5×10⁻⁷ to 7.7×10⁻⁷). Thirty-one SNPs in the window pass 5×10⁻⁸ for LDL. Distance clumping at 250 kb leaves two instruments: rs2354155 and rs13412.

Inverse-variance weighted regression of CAD on LDL for those two instruments gives beta 1.24 log-odds CAD per LDL SD, SE 0.335, z 3.70, p = 2.1×10⁻⁴. Heterogeneity is large (Q 9.83 on 1 df). The instruments disagree. The Wald ratio for rs2354155 alone is 2.16 (SE 0.45, p = 1.2×10⁻⁶). The Wald ratio for rs13412, the LEPREL4 LDL lead 56 kb from the ACLY start and 119 kb from the ACLY transcription start site, is 0.045 (SE 0.51, p = 0.93). A locus-wide LDL-to-CAD effect cannot be read off this pair, and neither instrument is in ACLY. The smaller GCST90018961 LDL file places its window lead inside STAT5B (p = 3.4×10⁻⁸) and gives p = 0.77 at the CAD lead position.

The CAD lead is rs35370188 at 40,258,127, inside DHX58 and about 171 kb from the ACLY transcription start site. CAD effect allele T versus C, EAF 0.850, beta −0.0507, SE 0.00640, p = 2.51×10⁻¹⁵, N about 1.375 million, 209,201 cases. In GLGC the same position (rs35370188, C versus T) has LDL beta +0.00151, SE 0.00219, p = 0.489. The CAD signal is not an LDL signal.

GTEx v8 independent cis-eQTLs do not put ACLY expression on either lead. Liver has no independent eQTL for ACLY, DHX58, KAT2A, STAT5A, STAT5B, STAT3, LEPREL4, or FKBP10. Visceral adipose has an ACLY eQTL at GRCh38 17:41,824,879 (GRCh37 39,981,131), 105,663 bp from the ACLY TSS, slope +0.185, p_beta = 7.0×10⁻⁴. That variant, rs1436440, has LDL p = 0.0091 and CAD p = 0.193. Subcutaneous adipose has no independent ACLY eQTL. DHX58 does: subcutaneous adipose chr17_42112107 (GRCh37 40,264,125, rs3744484) has slope −0.480 and p_beta = 1.4×10⁻⁴⁴, and CAD p = 1.84×10⁻¹⁴ with LDL p = 0.027. Visceral adipose DHX58 chr17_42112643 (GRCh37 40,264,661) has CAD p = 7.9×10⁻¹⁰ and LDL p = 0.046. The expression association that colocalizes positionally with CAD is DHX58, not ACLY. This is shared-variant evidence, not a formal colocalization posterior; no LD reference panel was available to compute one.

Pearson correlation of LDL and CAD z-scores across 6,333 matched SNPs is 0.277. That is regional correlation, not gene assignment.

What would be required to claim a causal ACLY effect is a variant that changes ACLY function or expression, is not explained by DHX58/STAT5/STAT3, and moves LDL or CAD after conditioning. Those observations are absent here. Coding ACLY variants with clinical pathogenicity are also absent from the Ensembl overlap.

## Link 2 — bempedoic acid and ACLY

**Strength: direct measurement of a bempedoic acid–ACLY complex is absent. The public chemical record establishes a CoA thioester derivative. Structural data show where citrate, CoA, and other inhibitors bind, but they do not show bempedoic acid or its CoA adduct in the pocket.**

PubChem CID 10472693 is 8-hydroxy-2,2,14,14-tetramethylpentadecanedioic acid, C19H36O5, molecular weight 344.5, InChIKey HYHMLYSLQUKXKP-UHFFFAOYSA-N. It has two carboxylic acids, one secondary alcohol, and 14 rotatable bonds. A MMFF conformer has a heavy-atom span of 15.5 Å. Morgan fingerprint similarity (radius 2) to citrate is 0.22 and to hydroxycitrate is 0.25. It is not a citrate-site ligand by chemistry.

PubChem CID 71462327 is C40H70N7O20P3S, molecular weight 1094.0, titled Bempedoic acid-CoA, with synonyms ETC-1002-CoA and ESP-55016-CoA. Its SMILES contains the bempedoic carbon skeleton in which one carboxyl has become a thioester to a pantetheine–ADP chain. RDKit does not call the complete bempedoic acid a substructure, because one carboxylic acid is no longer a carboxylic acid: the parent has two carboxyls and the adduct has one, plus a thioester, adenine, and pantetheine. Similarity to coenzyme A is 0.73 and to the deposited ACLY ligand W1K is 0.88. Similarity of free bempedoic acid to coenzyme A is 0.09. An ETKDG 3D embedding of the CoA adduct failed, so no conformer span is reported.

None of the 36 human ACLY PDB entries listed by UniProt contains bempedoic acid or CID 71462327. The relevant deposited ligands are:

- 6HXH, 2.5–3.3 Å class, binds citrate (FLC), CoA, and Mg-ADP. Citrate contacts Gly309, Ser343, Asn346, Phe347, Thr348, and Arg379. CoA contacts a different surface, including Phe533, Ser574, Arg576, Ser577, and residues on the neighboring chain around Ile970–Lys1018. ADP contacts the ATP-grasp site (Lys58, Arg66, Pro109, Glu118, Asp216).
- 5TDM binds 4R-hydroxycitrate (component 7A2) in the citrate site, with the same contact residues, plus ADP.
- 6O0H binds inhibitor NDI-091143 (LBG) against the citrate-site side of the protein (Gly342, Arg378, Gly380, Thr353), not in the CoA site. LBG has 30 heavy atoms and no thioester or adenine.
- 9R90 binds W1K, a CoA thioester of a different long acid (a para-substituted phenyl, not bempedoic acid). W1K contacts the CoA site: Ser574, Arg576, Ser577, Phe533, and the neighboring-chain residues Ile970, Ile973, Lys964, Lys1018, Leu1021. It does not contact the citrate-site set Gly309/Asn346/Thr348/Arg379.

Thus the structural precedent for a long-chain CoA thioester is the CoA channel, and the precedent for a small hydroxy-acid is the citrate site. Bempedoic acid matches neither deposited ligand. Its CoA adduct matches the CoA-thioester class chemically, and W1K shows that a non-identical acyl-CoA can occupy the CoA site. That is an analogy. It is not a measured pose, occupancy, or affinity for bempedoic acid or bempedoic acid-CoA.

Tissue selectivity is also not a binding measurement. ACLY mRNA is present in liver but higher in adipose and artery in GTEx v8. No liver-specific expression of a bempedoic-activating enzyme was tested here, and no protein abundance or drug metabolite measurement is in these files. Whether the CoA adduct is formed in liver, whether it reaches ACLY, and whether it inhibits catalysis remain unmeasured in the public records used.

## Conclusions

1. ACLY is a real, broadly expressed, loss-of-function-constrained enzyme that cleaves citrate to acetyl-CoA and oxaloacetate. That biochemical role is taken from the UniProt catalytic record (EC 2.3.3.8), not from a disease association.
2. In the GLGC European LDL meta-analysis and the million-participant CAD meta-analysis, the ACLY gene body does not contain a genome-wide LDL or CAD association. The LDL associations in the surrounding 500 kb are in LEPREL4 and in the STAT5B–STAT5A–STAT3 interval. The CAD association is inside DHX58, is an eQTL for DHX58 in adipose, and has no detectable LDL effect.
3. A two-instrument Mendelian randomization estimate at this locus is heterogeneous and is not an ACLY estimate. One LDL instrument (rs2354155, STAT/PTRF side) is associated with CAD; the other (rs13412, LEPREL4) is not.
4. Bempedoic acid is not present in a human ACLY structure. Public chemistry defines a CoA thioester derivative, and a different acyl-CoA is bound at the ACLY CoA site in PDB 9R90. Pocket engagement of bempedoic acid or of bempedoic acid-CoA is not directly measured.

## What remains uncertain

Formal colocalization needs an LD matrix; the DHX58 eQTL and CAD sharing is positional. Conditioning the STAT cluster on one another was not possible without LD. The GLGC LDL sample and the CAD sample overlap in some cohorts, so the Wald ratios are not independent-sample causal estimates. GTEx independent eQTLs miss weaker nominal signals, and the all-pairs files were not downloaded. No enzyme assay, no binding constant, and no bempedoic acid-CoA crystal or cryo-EM structure was analyzed because none is in the public PDB set used here.
