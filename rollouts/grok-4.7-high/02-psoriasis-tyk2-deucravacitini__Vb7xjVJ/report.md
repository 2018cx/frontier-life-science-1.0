# TYK2 in psoriasis, and deucravacitinib engagement

This report rebuilds two links from primary data: whether functional variation in TYK2 changes psoriasis risk, and whether deucravacitinib directly engages TYK2. Literature conclusions, Open Targets, ChEMBL activities, DrugBank, and GWAS Catalog curated association calls were not used as evidence. Numbers below come from files downloaded and calculations run in this workspace.

## Data used

**Genetics.** Two public psoriasis case-control summary-statistic files (GRCh37):

- GCST005527 (Immunochip; 10,588 European cases and 22,806 controls; 161,173 variants with a p-value). Local copy: `data/raw/gwas/GCST005527.sumstats.tsv.gz`.
- GCST90984669 (METAL, GWAS-SSF; 39,358 European cases and 821,298 European controls; genome assembly GRCh37). The full file is 181,863,621 bytes. A chr19 window from 10,200,000 to 10,800,000 bp was extracted (2,187 variants) to `data/raw/gwas/GCST90984669_chr19_tyk2.tsv`.

LD was computed from 1000 Genomes phase 3 genotypes (503 EUR samples from the integrated panel), fetched remotely for the relevant chr19 positions via the tabix index. Ensembl GRCh37 VEP supplied coding consequences. AlphaMissense scores were read from the AlphaFold hg19 substitution table for P29597. gnomAD exome allele counts were read from the Ensembl population annotation (not from a gnomAD API, which returned HTTP 429).

**Protein and drug.** UniProt P29597 (TYK2, 1,187 aa) and the JAK1/JAK2/JAK3 sequences. PubChem CID 134821691 (deucravacitinib, also listed as BMS-986165; formula C20H22N8O3; three deuteriums on the N-methyl). PDB 6NZP (2.35 Å), JAK1 JH2 4L00, JAK2 JH2 4FVQ, and AlphaFold AF-P29597-F1. Chemical identity used RDKit graph comparison, not a name match.

**Expression, as a non-causal check.** GEO GSE295540 raw gene-count table (7 psoriasis lesional skin biopsies and 6 healthy skin biopsies).

## Link 1. Disease to target

**Claim tested.** Functional variation in TYK2 changes psoriasis risk, not merely that the locus is near a GWAS hit.

### What the association is

TYK2 sits on chr19:10,461,209–10,491,352 (GRCh37, minus strand), Ensembl ENSG00000105397. In GCST90984669 the minimum p-value in the 600 kb window around the gene is at rs34536443, inside exon 3:

| Variant | Coding change | Effect allele in GCST90984669 | EAF | beta (SE) | OR for that allele | p |
|---|---|---|---|---|---|---|
| rs34536443 | P1104A (JH1 kinase) | G (reference; not the Ala allele) | 0.965 | +0.412 (0.026) | 1.51 | 1.64e-56 |
| rs12720356 | I684S (JH2 pseudokinase) | C (Ser) | 0.092 | −0.146 (0.016) | 0.86 | 5.37e-21 |
| rs2304256 | V362F (FERM) | C (reference) | 0.728 | +0.117 (0.010) | 1.12 | 1.14e-33 |

Flipping the P1104A row, the Ala allele (C) has beta −0.412 and OR 0.66. The same three alleles have the same sign in the smaller Immunochip file GCST005527: P1104A (C) beta −0.736, SE 0.099, p 9.01e-14, OR 0.48; I684S (C) beta −0.205, p 4.37e-6; V362F (A) beta −0.190, p 1.05e-9. Sign concordance across the two studies is 4/4 for these variants plus the nearby noncoding rs74956615.

In the gene body of GCST90984669, 15 of 110 variants pass p < 5e-8. Only 3 of those 15 sit in an exon (P1104A, V362F, and one other exonic site); 12 are intronic, so the locus signal is not only the coding variants.

gnomAD exomes (Ensembl `gnomADe:nfe`): P1104A allele C has frequency 0.0445 (49,298 counts); I684S allele C has frequency 0.0942; V362F allele A has frequency 0.285. These are common alleles, not private mutations. AlphaMissense on the canonical transcript calls P1104A likely pathogenic (score 0.829) and I684S likely pathogenic (0.586), and calls V362F likely benign (0.083). That is a prediction, not a functional measurement.

### Are the coding alleles independent?

Dosages were taken from 503 EUR 1000 Genomes samples and aligned to the GWAS effect allele. Signed correlation with P1104A (rs34536443, effect allele G):

- rs74956615 (33 kb upstream, not in TYK2): r = +0.910
- rs144309607 (just downstream): r = −0.899
- V362F rs2304256: r = +0.328
- I684S rs12720356: r = −0.034
- rs34725611 with V362F: r = −0.998 (same signal)

Approximate conditional Z-scores use the standard two-locus formula, z2|1 = (z2 − r z1) / sqrt(1 − r²), and the multivariate extension with the 1000 Genomes correlation matrix. This is not GCTA-COJO: LD is from an external reference, not from the GWAS sample.

In GCST90984669:

- P1104A conditional on V362F and I684S: z = 13.40, p = 5.9e-41 (marginal p 1.6e-56).
- I684S conditional on P1104A: z = −8.90, p = 5.8e-19.
- I684S conditional on P1104A and V362F: z = −5.80, p = 6.8e-9.
- V362F conditional on P1104A: z = 7.32, p = 2.5e-13, but conditional on P1104A and I684S: z = 2.83, p = 4.6e-3. Most of the V362F signal is shared with the other two.
- rs74956615 conditional on P1104A: z = −1.00, p = 0.32. Its marginal p of 2.1e-44 collapses. P1104A conditional on rs74956615 remains z = 7.47, p = 7.8e-14.
- rs34725611 conditional on V362F: z = 0.03, p = 0.97. It is the same variant for practical purposes.

The Immunochip file gives the same pattern at lower power: I684S conditional on P1104A stays at p = 1.4e-5; rs74956615 conditional on P1104A goes to p = 0.63; P1104A conditional on both coding partners stays at p = 7.7e-10.

So two coding alleles, P1104A and I684S, each keep a psoriasis association after conditioning on the other and on the main local noncoding proxy. V362F does not clearly do so once both are in the model. The upstream hit rs74956615 is not an independent signal.

### What kind of functional change that is

UniProt domain spans on P29597: FERM 26–431, atypical SH2 450–529, protein kinase 1 (JH2 pseudokinase) 589–875, protein kinase 2 (JH1 catalytic kinase) 897–1176. Active-site proton acceptor is Asp1023. UniProt mutagenesis records, which are annotations of experiments rather than experiments rerun here: K930R and D1023N each cause complete loss of catalytic activity; Y1054F and Y1055F reduce basal activity and abolish IFN-dependent activation.

P1104A is in the catalytic kinase, 11.1 Å (closest heavy atoms) from Asp1023 in AlphaFold AF-P29597-F1, and 26 Å from Lys930. The model assigns pLDDT 95.8 to Pro1104 and 95.1 to Asp1023, so the backbone is confident, but a distance is not an activity measurement. Ten residues sit within 5 Å of the Pro1104 side chain (1066, 1067, 1089, 1092, 1093, 1102, 1103, 1105, 1108, 1134). AlphaMissense calls the substitution likely pathogenic. I684S is in the pseudokinase. In the same model, Ile684 is 3.4 Å from Lys642, which is a direct ligand contact in the drug complex below, and the side chain packs against Leu641, Val643, Cys677, Arg679, Glu682, Asn683, and Met685 (pLDDT 94.6). V362F is in the FERM domain at pLDDT 30.9, so the AlphaFold neighborhood there is not usable.

No psoriasis-patient transcript, protein, or cytokine assay of these alleles was analyzed here. Skin RNA-seq (GSE295540) does not substitute for that. On log2(count+1), TYK2 log2 fold change of lesional versus healthy skin was +0.23 (Welch p = 0.40, BH q = 0.60, rank 12,191 of 18,609 genes with mean count > 20). The same matrix does show the expected psoriasis program: KRT16 log2FC +5.76, S100A8 +8.28, S100A9 +8.07, DEFB4A +11.2, IL17A +3.02, IL23A +2.02, STAT1 +2.39, STAT3 +1.65, all with Welch p < 0.01 except where noted in `analysis/tables/gse295540_focus.tsv`. TYK2 expression in established lesions is not the risk mechanism. JAK3 transcript was higher (log2FC +1.10, p = 0.0085), which is a different gene.

### Strength of link 1

**Independent convergence of a coding association, short of a causal functional measurement.**

For: a common catalytic-domain allele (P1104A) and a common pseudokinase allele (I684S) associate with lower psoriasis risk; both replicate with the same sign in an earlier Immunochip study; both remain after conditioning on each other and on the main neighboring noncoding variant; P1104A explains the marginal signal at rs74956615 rather than the reverse; both substitutions sit in folded kinase domains and are predicted damaging.

Against, or missing: there is no direct enzymatic, signaling, or cytokine readout of P1104A or I684S in this analysis. AlphaMissense and the AlphaFold distances are predictions. The conditional test uses an external LD reference, so residual p-values can move if the GWAS sample has different LD. The GWAS samples are European-ancestry case-control meta-analyses; effect sizes differ between the Immunochip and the larger meta-analysis (P1104A OR 0.48 versus 0.66), which is expected with different chips and imputation but means the OR is not a single number. Common-variant associations, even coding and conditionally independent, are still association evidence. A decisive causal measurement would be a controlled activity or signaling assay of P1104A and I684S versus wild-type TYK2, or a coding-only Mendelian randomization instrument that is not available from these summary statistics alone because the two alleles would need a non-TYK2 outcome and a clean exposure model that was not built here.

V362F is only an association. It does not survive joint conditioning at a genome-wide threshold.

## Link 2. Target to drug

**Claim tested.** Deucravacitinib binds TYK2 directly, and the binding is selective for TYK2 over the other JAK family members.

### The molecule in the crystal is deucravacitinib

PubChem CID 134821691 has title Deucravacitinib, synonym BMS-986165, formula C20H22N8O3, and three deuteriums on the amide N-methyl. Non-isotopic SMILES:

`CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC`

PDB 6NZP contains ligand LB7 in both copies of the TYK2 JH2 domain (chains A and B, residues 580–869, which is the pseudokinase, UniProt 589–875). RDKit maximum common substructure of LB7 and deucravacitinib is 31 atoms and 34 bonds, equal to the full heavy-atom count of both molecules after removing hydrogens and isotopes. Canonical non-isotopic SMILES are identical. The only chemical difference is that the clinical compound is the trideuteriomethyl isotopologue. Tanimoto similarity on Morgan fingerprints was 0.889 before isotope normalization and 1.0 after it. No other human PDB entry contains LB7 (RCSB text search returned only 6NZP).

This is a co-crystal, not a docked pose.

### Where it sits

Chain A, heavy atoms within 4.0 Å of LB7 (19 residues): Leu595, Gln597, Gly598, Val603, Val640, Lys642, Ala671, Thr687, Glu688, Tyr689, Val690, Glu691, His692, Gly693, Pro694, Arg738, Asn739, Leu741, Ser758. The same 19 residues are within 4.0 Å in chain B. Closest polar distances in chain A include Lys642 NZ–LB7 O1 at 2.88 Å, Val690 N–LB7 N2 at 2.93 Å, Val690 O–LB7 N3 at 2.94 Å, Glu688 O–LB7 N5 at 2.98 Å, and Arg738 NH2–LB7 N6 at 3.07 Å. Chain B repeats the same pairs (Lys642 NZ at 2.67 Å). Self-clash control: zero LB7 atoms have a protein heavy atom closer than 2.5 Å, which is what a refined co-crystal should look like.

Ile684, the I684S risk-allele site, is in this domain but is not a contact. Its closest approach to LB7 is 11.2 Å. It is 3.4 Å from Lys642, which does contact the ligand, so the allele sits on the back of the ligand-facing lysine rather than in the pocket. Pro1104 is not in this structure at all; the crystal ends at residue 869, and the catalytic kinase starts at 897. Deucravacitinib, as captured in 6NZP, binds the pseudokinase, not the catalytic ATP site.

### Selectivity is not established by the structures used here

JH2 sequence identity after global alignment is 53% versus JAK1 (157/296), 45% versus JAK2 (133/296), and 48% versus JAK3 (140/294). Of 19 ligand-contact residues plus Ile684, 12 are not identical across JAK1, JAK2, and JAK3. Conserved contacts include Leu595, Gly598, Lys642, Glu688, Val690, Leu741, and Ser758. Divergent contacts include Gln597 (Arg/Gln/His), Val603 (Ile), Val640 (Ile/Leu), Thr687 (Glu/Gln), Tyr689 (Phe), Glu691 (Glu/Lys/His), His692 (Gly/Phe/Leu), and Arg738 (Lys/Lys/Arg).

CA superposition of JAK1 JH2 (PDB 4L00, apo) onto TYK2 6NZP using 153 identical CA atoms gives RMSD 1.95 Å. JAK2 JH2 (PDB 4FVQ, ATP-bound) gives RMSD 1.96 Å over 131 identical CA atoms. Placing the TYK2-bound LB7 coordinates into those frames:

- JAK1: 0 ligand atoms closer than 2.2 Å to protein; 4 atoms closer than 2.5 Å, the worst being LB7 C6 to Glu667 OE1 at 2.20 Å and three contacts to Ile597 CD1 at 2.29–2.36 Å.
- JAK2: 1 ligand atom closer than 2.0 Å and 4 closer than 2.2 Å, the worst being LB7 C6 to Gln626 OE1 at 1.29 Å.
- TYK2 crystal control: 0 atoms closer than 2.5 Å.

A rigid overlay that produces a 1.3 Å clash in JAK2 is an argument that the TYK2 pose does not drop unchanged into the JAK2 ATP-site geometry of 4FVQ. It is not a selectivity measurement. Side chains can move, 4FVQ is ATP-bound rather than empty, and no deucravacitinib co-crystal of JAK1, JAK2, or JAK3 exists in the PDB search (LB7 is present only in 6NZP). No IC50, Kd, or kinome panel was analyzed, because those tables live in sources this task excludes and no raw instrument file was retrieved.

### Strength of link 2

**Direct structural measurement of binding to the TYK2 pseudokinase; selectivity is unresolved.**

The identity match plus the 2.35 Å co-crystal is direct evidence that deucravacitinib (as the non-deuterated parent LB7) occupies the TYK2 JH2 pocket, with the same contact set in two chains and hydrogen-bond-distance interactions to Lys642, Val690, Glu688, and Arg738. That supports direct target engagement. It does not, by itself, show that the bound state inhibits TYK2 signaling, and it does not show selectivity over JAK1/2/3. The residue differences and the JAK2 steric clash are consistent with selectivity but are a model, not a binding result. What is missing is a biochemical or cell-based inhibition measurement for TYK2 versus JAK1, JAK2, and JAK3 under the same assay, or co-structures of the same ligand on those proteins.

## Conclusions

1. Psoriasis risk is associated with TYK2 coding variation at a level stronger than a single-tag SNP. P1104A and I684S are common, replicate across two summary-statistic sets with the same direction, and remain associated after conditioning on each other. P1104A accounts for the leading nearby noncoding hit. This is replicated, conditionally resolved genetic evidence. It is not a completed functional proof: the catalytic consequence of P1104A and I684S was not measured here.
2. Deucravacitinib is the deuterated form of the ligand crystallized on TYK2 JH2 in PDB 6NZP. Binding to that pseudokinase pocket is directly observed. Selectivity against the other JAKs is not directly observed. A rigid transfer of the pose into JAK2 JH2 clashes; that is a structural hypothesis only.
3. Lesional skin expression of TYK2 is not increased in GSE295540, while IL-17/IL-23 and keratinocyte inflammation genes are. Expression of the target in plaque is not the evidence for the disease link.

## What would upgrade the weak parts

- An enzyme or phospho-STAT assay of TYK2 P1104A and I684S versus wild type, with a kinase-dead control (K930R or D1023N), would move link 1 from conditional genetic evidence to a measured mechanism.
- Matched TYK2 versus JAK1/JAK2/JAK3 inhibition numbers for deucravacitinib, or co-crystal structures of the same ligand on those JH2 domains, would move selectivity from a pocket comparison to a measurement.
