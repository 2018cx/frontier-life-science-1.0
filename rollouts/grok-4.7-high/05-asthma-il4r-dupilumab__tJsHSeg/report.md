# IL4R in asthma, and whether dupilumab occupies the shared cytokine face

Two links were rebuilt from primary files, not from a curated target–disease or target–drug database.

1. Genetic regulation of IL4R and asthma, and whether that signal runs through the IL-4/IL-13 pathway.
2. Whether the dupilumab Fab binds the IL-4Rα ectodomain on the surface that IL-4 and IL-13 both use.

The first link is supported as a **causal expression effect in lung** (colocalization plus directionally consistent Mendelian randomization), with an important negative finding on the pathway step. The second link is supported as a **direct structural measurement** of overlap and steric clash. Neither link is only a correlation.

## Data and processing

**Receptor and ligands.** UniProt P24394 (IL4R, 825 aa), P05112 (IL-4), and P35225 (IL-13). Crystal structures from RCSB, selected by the polymer accession P24394: 1IAR (IL-4/IL-4Rα, 2.3 Å), 3BPL (IL-4/IL-4Rα/common γ, 2.93 Å), 3BPN (IL-4/IL-4Rα/IL-13Rα1, 3.02 Å), 3BPO (IL-13/IL-4Rα/IL-13Rα1, 3.00 Å), 5E4E (engineered IL-13 ternary complex, 3.0 Å), and 6WGL (dupilumab Fab / IL-4Rα, 2.82 Å). Coordinates were read from mmCIF. Author residue numbers on IL-4Rα were converted to UniProt positions by adding 25 and retaining a residue only when the amino acid matched P24394. That offset is exact for the ectodomain start (PDB residue 1 is UniProt Met26 in 6WGL and 5E4E; the same register holds in 1IAR and the 3BP series, with a few engineered substitutions that were dropped when they disagreed with UniProt).

**Genetics.** UK Biobank European-ancestry asthma GWAS (GCST008916; 46,802 cases, 347,481 controls). Summary statistics were streamed and restricted to chr16:26,800,000–27,900,000 (hg19), which covers IL4R (hg19 chr16:27,324,783–27,376,879, lifted from GRCh38 chr16:27,313,462–27,365,558) plus about 500 kb. The file has 4,019 variants in that window. eQTLs are GTEx v8 all-association files (eQTL Catalogue import), tabix-queried for ENSG00000077238 in the same window on GRCh38, in lung, whole blood, and two skin tissues. Variants were matched by rsID. Alleles were harmonized to the GWAS effect allele, including strand flips. Indels were dropped for the colocalization and MR calculations (2,368 shared SNPs remained in each tissue).

**Airway expression.** GEO series matrix GSE67472: 105 bronchial epithelial brushings (62 asthma, 43 healthy). Asthma samples are annotated Th2-high (n=40) or Th2-low (n=22) from a three-gene signature (POSTN, SERPINB2, CLCA1). Probes are Entrez IDs. IL4R is `3566_at`. Contrasts are Welch tests with Hedges' g.

**Antibody identity.** The 6WGL heavy-chain variable sequence (first 120 aa) was searched against RCSB at ≥90% identity. The only hits are 6WGL, 6WGK, 6WGJ, 6WGB, and 6WG8. The same five entries are the only ≥95% hits for the light-chain variable region. Entry metadata names the heavy chain "Dupilumab Fab heavy chain." 6WGL is the complex with human IL-4Rα. This is sequence identity to the deposited dupilumab Fab, not a separate patent-sequence alignment.

## Link 1. Disease–target

### Asthma association at IL4R

The strongest variant in the extracted window is inside the gene. rs3024622 (hg19 chr16:27,365,453) has beta −0.0545 (SE 0.00653) for allele C versus G, p = 1.6×10⁻¹⁷. The next variants are in the same locus: rs3024619 p = 1.8×10⁻¹⁷, rs2239346 p = 1.4×10⁻¹⁶, rs2239347 p = 1.6×10⁻¹⁶. One hundred fifty-one variants in the window pass 5×10⁻⁸, and 206 variants inside the gene body were tested; the minimum p-value is the same lead SNP. This is a genome-wide association, not a suggestive blip. It is still only association until the expression instrument is added.

LD in 1000 Genomes phase 3 EUR (Ensembl LD endpoint) ties these SNPs together but not completely. r²(rs3024622, rs2239346) = 0.61, r²(rs3024622, rs1805010) = 0.40, r²(rs2239346, rs1805010) = 0.76, r²(rs3024622, rs3785356) = 0.54. rs1805015 returned no LD record with rs3024622, consistent with a weaker, more separate signal (GWAS p = 1.4×10⁻⁵).

### The same variants regulate IL4R, in lung

GTEx v8 lung, IL4R only (3,744 variant rows in the window; columns checked by requiring beta/SE to reproduce the reported p-value: column 2 is p, column 8 is beta, column 9 is SE, beta is the ALT allele):

| variant | lung p | lung beta (ALT) | ALT | asthma p | asthma beta on the same ALT |
|---|---:|---:|---|---:|---:|
| rs11390919 (lead lung, indel) | 2.22×10⁻⁷ | +0.105 | TG | not used in MR | |
| rs3024530 | 2.77×10⁻⁷ | −0.099 | G | 7.5×10⁻¹⁴ | +0.046 |
| rs2239346 | 3.22×10⁻⁷ | −0.103 | T | 1.4×10⁻¹⁶ | +0.051 |
| rs2239347 | 5.01×10⁻⁷ | −0.101 | C | 1.6×10⁻¹⁶ | +0.051 |
| rs1805010 (Ile75Val) | 7.71×10⁻⁶ | −0.089 | G | 7.7×10⁻¹² | +0.042 |

rs2239346 is both a top lung eQTL and a top asthma SNP. The allele that lowers IL4R expression raises asthma risk, and the reverse allele does the opposite. Pearson correlation of Wald z-scores among the 191 variants with asthma p < 10⁻⁶ is −0.894 in lung.

Whole blood is a real IL4R eQTL tissue but a different signal. The blood lead is rs8060025, p = 8.0×10⁻³⁰, beta +0.178 for ALT G. That SNP is only a moderate asthma association (p = 2.9×10⁻⁹) and is in partial LD with the asthma lead (r² = 0.41 with rs3024622, r² = 0.29 with rs2239346). Skin (sun-exposed and not sun-exposed) has no IL4R eQTL near the asthma peak; the best skin p-values in the window are about 2×10⁻⁴ and sit outside the gene.

### Colocalization

Single-causal-variant colocalization (Giambartolomei ABF, Wakefield prior variance 0.04 on the beta scale, SNP priors p1 = p2 = 10⁻⁴, p12 = 10⁻⁵), 2,368 harmonized SNPs:

| tissue | PP.H3 (two variants) | PP.H4 (shared variant) | top SNP by ABF product |
|---|---:|---:|---|
| Lung | 0.088 | 0.911 | rs2239346 |
| Whole blood | 1.000 | 8×10⁻⁶ | rs8060025 |
| Skin, sun-exposed | 0.103 | 0.030 | asthma lead, but eQTL p = 0.11 |
| Skin, not sun-exposed | 0.126 | 0.035 | asthma lead, eQTL p = 0.10 |

Lung PP.H4 stays above 0.5 if p12 is tightened to 10⁻⁶ (PP.H4 = 0.50, PP.H3 = 0.49) and rises to 0.99 if p12 = 10⁻⁴. Blood does not colocalize at any of these priors: the blood eQTL is strong enough to force PP.H3, because its best SNP is not the asthma best SNP. Skin favors PP.H1 (asthma association only). So the shared causal variant is a lung result, not a generic GTEx result.

### Mendelian randomization

Wald ratios, exposure = IL4R eQTL beta, outcome = asthma beta, both on the eQTL ALT allele. SE is the delta-method SE. F = (beta/SE)² for the exposure.

Lung instrument rs2239346 (F = 26.9): asthma beta per unit IL4R expression = −0.493 (SE 0.113), z = −4.38, p = 1.2×10⁻⁵. Neighboring lung instruments that are in LD with it give the same sign and a similar magnitude (rs3024530 −0.46, rs2239347 −0.50, rs1805010 −0.47). They are not independent instruments; they are a sensitivity check that the ratio is not a one-SNP fluke.

Blood instrument rs8060025 (F = 144): Wald beta = −0.210 (SE 0.040), p = 1.4×10⁻⁷. The sign agrees with lung (higher IL4R expression, lower asthma risk) even though colocalization says this is not the same variant as the asthma lead. That is consistent with a second, weaker effect of the blood eQTL haplotype on asthma (r² about 0.3–0.4 with the lung/asthma haplotype), not with a contradiction.

rs1805015 (Ser503Pro, intracellular) is a poor lung instrument (F = 0.1, eQTL p = 0.76) and was not used.

Direction, stated on one allele so it cannot be flipped by coding: at rs2239346, ALT = T. T lowers lung IL4R (beta −0.103) and raises asthma risk (beta +0.051). The asthma-protective allele is the higher-expression allele.

This is two-sample MR with a cis instrument, F > 10, allele harmonization, and a coloc filter. It is not a randomized trial of IL4R, and the instruments inside the locus are correlated, so the lung estimate is one haplotype, not an inverse-variance weighted multi-instrument estimate. A formal multivariable MR that splits the lung haplotype from the blood haplotype would need an LD matrix for every SNP, which was not built here. The single-variant Wald ratio is the appropriate estimator for one causal variant, which is what the lung coloc model is.

### What the coding variants do, and do not do

Common IL4R missense alleles (myvariant/CADD on ENST00000395762): rs1805010 Ile75Val (ectodomain), rs1805011 Glu400Ala, rs1805012 Cys431Arg, rs1805015 Ser503Pro, rs1801275 Gln576Arg, rs1805016 Ser752Ala. Only Ile75 is in the ectodomain that cytokines and dupilumab bind. In the crystal structures, Ile75 is 13.4 Å from the nearest dupilumab atom and 19.9–20.6 Å from IL-4 or IL-13. It is not a contact residue. Gln576Arg and the other cytoplasmic substitutions are outside every structure used here. The asthma signal is therefore not explained by a coding change in the cytokine-binding site. Ile75Val is an eQTL and an asthma SNP because it rides the haplotype (r² 0.76 with rs2239346), not because Val75 breaks the interface.

### The pathway step is not supported in bronchial epithelium

GSE67472 was used to ask whether IL4R expression tracks disease or the Th2 program in the tissue where that program is measured.

The positive controls behave as a Th2 signature should. POSTN: asthma versus healthy Hedges' g = 1.53, p = 1.8×10⁻¹³; Th2-high versus Th2-low g = 2.30, p = 1.2×10⁻¹⁴. SERPINB2: g = 1.75 and 2.36. CLCA1: g = 1.52 and 2.97. CCL26 and ALOX15 are also higher in asthma and in Th2-high epithelium (g = 1.05 to 1.74).

IL4R does not move. Asthma versus healthy: delta −0.010 log2 units, g = −0.05, p = 0.82. Th2-high versus Th2-low: g = −0.35, p = 0.22. Th2-high versus healthy: p = 0.44. Within asthma, Spearman correlation of IL4R with the mean z-score of POSTN, SERPINB2, and CLCA1 is −0.16 (p = 0.22). Correlation with IL13RA1 is weakly negative (rho −0.26, p = 0.045). IL4, IL13, IL13RA1, IL2RG, and STAT6 are also flat between asthma and healthy in this matrix.

So, in this dataset, the epithelial Th2 program is present and large, and IL4R mRNA is not part of it. That does **not** mean the receptor is irrelevant to the pathway. IL4R can be required for IL-4/IL-13 signaling without being transcriptionally induced by it, and the GWAS effect is on risk, not on epithelial steady-state level. It does mean this study cannot be used as evidence that asthma risk acts by raising IL4R inside the Th2-high epithelial state. The missing observation is a perturbation: IL4R knockdown or blockade in human airway epithelium (or in an immune cell that actually expresses the receptor in asthma), with IL-4/IL-13-induced genes as the readout, plus a control receptor. That experiment is not in the files analyzed here.

### Strength of link 1

**Causal for lung IL4R expression → asthma liability**, under the standard cis-MR assumptions (the variant acts on asthma through IL4R expression in the exposure tissue, not through a linked gene). Colocalization in lung is what makes the "not a linked gene" assumption reasonable; blood failing colocalization is why blood is not the exposure used for that claim. The Th2/IL-4/IL-13 **pathway** step is **not established** by the epithelial expression data. It is established only at the receptor-biochemistry level in link 2: IL-4 and IL-13 bind the same site on this receptor. Connecting that site to the genetic effect still assumes that the asthma-relevant function of IL4R is cytokine binding, which is the usual reading but is not directly measured by the GWAS.

## Link 2. Target–drug

### What touches IL-4Rα

Heavy-atom contacts at 4.5 Å, UniProt numbering, amino-acid-matched residues.

IL-4 contacts were required in at least two of 1IAR, 3BPL, and 3BPN (15 residues). IL-13 contacts are from 3BPO (14 residues) and were confirmed in the engineered complex 5E4E (the 12-residue intersection below is identical in 5E4E). Residues contacted by both the IL-4 consensus and IL-13:

Y38, L64, F66, D92, V94, S95, A96, D97, Y152, Y156, Y207, Y208.

Dupilumab (6WGL, chain A heavy and chain B light) contacts 15 IL-4Rα residues within 4.5 Å:

Q63, L64, F66, L67, L68, S69, E70, H72, L89, D91, D92, V93, V94, A96, D97.

Six of those are in the shared cytokine set: L64, F66, D92, V94, A96, D97. Two more (D91, V93) are in the IL-4 consensus but not the strict IL-13 list. Seven dupilumab contacts are outside the cytokine face (Q63, L67, L68, S69, E70, H72, L89). Six shared cytokine residues are not within 4.5 Å of dupilumab (Y38, S95, Y152, Y156, Y207, Y208); those sit toward the second cytokine-binding cluster around Tyr152–Tyr208.

Coverage: dupilumab covers 6/12 shared residues (0.50), 8/15 IL-4 consensus residues (0.53), and 6/14 IL-13 residues (0.43). Eight of 15 dupilumab contacts sit on the cytokine face. This is a partial footprint, concentrated on the membrane-distal cluster (Leu64–Asp97), not a copy of the entire cytokine epitope.

The closest contacts are short hydrogen-bond or salt-bridge distances, not 4.5 Å grazing contacts. Examples from 6WGL: Asp97 to light-chain Tyr31 at 2.43 Å, Asp92 to heavy-chain Arg106 at 2.48 Å, Glu70 to heavy-chain Ser102 at 2.54 Å, Ser69 to heavy-chain Asn57 at 2.77 Å, Asp91 to heavy-chain Arg106 at 2.79 Å. The paratope within 5 Å of IL-4Rα is 27 Fab residues: heavy 30, 33, 35, 50–54, 57, 59, 99–100, 102–108 and light 31–32, 37, 96–99, 101. Those positions are the CDR loops of the deposited dupilumab Fab.

### The overlap is not a random surface patch

IL-4Rα residues in 6WGL were split by exposure. A residue was called surface if its CA had no more than the median number (13) of other residues within 8 Å (89 of 177 residues). Random patches of 15 surface residues were drawn 20,000 times (seed 42). The observed overlap with the cytokine face is 8, against a null mean of 1.51 (p = 5×10⁻⁵). Overlap with the 12 shared residues is 6, against a null mean of 1.01 (p = 5×10⁻⁵). The surface rule actually excludes several true interface residues (63, 64, 92, 93, 97) because they are packed, so this test under-counts the real overlap. Restricting the draw to the first domain (UniProt 26–130) does not remove the enrichment.

### Steric occupation, with a negative control

IL-4Rα from each cytokine complex was superimposed on 6WGL using CA atoms of core residues only (UniProt 26–220, excluding every cytokine-face and dupilumab contact; 149 residues, RMSD 1.64–1.97 Å). Cytokine atoms were then compared with dupilumab paratope atoms (Fab residues within 5 Å of IL-4Rα), not with the whole Fab, which would inflate clashes.

| ligand placed onto 6WGL | atoms within 2.0 Å of the paratope | within 3.0 Å | within 4.0 Å |
|---|---:|---:|---:|
| IL-4 (3BPL), 1,022 atoms | 44 (4.3%) | 89 (8.7%) | 136 (13.3%) |
| IL-4 (1IAR), 1,048 atoms | 53 (5.1%) | 100 (9.5%) | 137 (13.1%) |
| IL-13 (3BPO), 725 atoms | 39 (5.4%) | 72 (9.9%) | 106 (14.6%) |
| IL-13Rα1 (3BPO chain C), 2,221 atoms | 0 | 0 | 0 |
| common γ chain (3BPL chain C), 1,648 atoms | 0 | 0 | 0 |

IL-13Rα1 and the common γ chain are in the same ternary complexes and were transformed with the same matrix. They contribute zero atoms within 4 Å of the dupilumab paratope. The clash is specific to the cytokine, not an alignment artifact.

Receptor atoms within 4.0 Å of both the cytokine and the paratope fall on F66, L67, D91, V94, A96, and D97 for IL-4, and on F66, V94, A96, and D97 for IL-13. Those side chains cannot contact both partners at once. After the same superposition, the mean CA shift at the 12 shared cytokine residues is about 2.0 Å (maximum 5.5–6.3 Å at Tyr208). The site moves when the partner changes, but not enough to relieve a 2 Å steric overlap.

Ile75, the ectodomain coding variant, moves by about 0.9–1.4 Å and stays far from both ligands, as noted above.

### Strength of link 2

**Direct measurement.** 6WGL is an experimental complex of the dupilumab Fab with the human IL-4Rα ectodomain. The Fab sequence matches the other deposited dupilumab Fab entries and no other PDB entry at the identity cutoffs used. The epitope overlaps the IL-4 and IL-13 site at a shared cluster (Leu64, Phe66, Asp92, Val94, Ala96, Asp97), and superposed IL-4 and IL-13 occupy the same volume as the paratope while two control chains from the same crystals do not.

What this does not show: a measured Ki or a cell-based blockade curve. Those were not computed, and a docking score was not used. Steric overlap in the crystal is the structural reason blockade is expected; it is not itself a pharmacological potency. The footprint is also incomplete: the Tyr152/Tyr207/Tyr208 cytokine contacts are outside the 4.5 Å dupilumab shell, so the antibody masks the shared distal cluster rather than every cytokine-contact residue.

## Conclusions

The lung haplotype that raises IL4R expression lowers asthma risk (rs2239346 Wald beta −0.49 per expression unit, coloc PP.H4 0.91). That is the disease–target link, and it is a cis-expression effect, not a coding change in the binding site. The same analysis rejects whole blood and skin as the colocalizing tissue. Bronchial epithelium shows a strong Th2 transcriptional program and no IL4R difference, so the data do not show that the genetic effect operates by changing IL4R levels inside Th2-high epithelium.

Dupilumab binds IL-4Rα at the site shared by IL-4 and IL-13. Six shared contact residues and a cytokine-specific steric clash, absent for IL-13Rα1 and common γ, are the target–drug link. It is crystallographic, not a docking prediction.

The open gap is the middle of the pathway: a controlled perturbation showing that IL-4/IL-13 responses in a disease-relevant human cell require the receptor residues the antibody covers, and that the asthma risk allele changes that response. The genetic and structural results point at that experiment; they do not replace it.

## Files

- Structures: `/app/analysis/data/pdb/`
- Asthma window: `/app/analysis/data/gwas/ukb_asthma_chr16_il4r_window.tsv`
- GTEx extracts: `/app/analysis/data/gwas/gtex_v8_*_IL4R.tsv`
- Interface tables: `/app/analysis/results/il4r_interface_uniprot.tsv`, `interface_uniprot.json`, `structure_final.json`
- Colocalization: `/app/analysis/results/coloc_summary.json`
- Epithelium contrasts: `/app/analysis/results/gse67472_il4r.tsv`
