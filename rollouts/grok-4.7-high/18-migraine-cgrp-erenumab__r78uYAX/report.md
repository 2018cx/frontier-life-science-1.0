# CGRP receptor in episodic migraine, and erenumab engagement

The chain asked for is migraine → CGRP pathway (CALCA and CALCRL) → erenumab. Both links were rebuilt from primary files. Neither reaches the strongest grade the question allows, and they do not reach it for the same reason.

## Data and processing

Gene coordinates are GRCh38 from Ensembl lookup: CALCRL chr2:187,341,946–187,448,506, RAMP1 chr2:237,858,893–237,923,438, CALCA chr11:14,966,622–14,972,357, CALCB chr11:14,904,997–15,083,701. CALCR, RAMP2, RAMP3, INS and ACTB were used only as locus controls.

Migraine summary statistics:

- UK Biobank self-reported migraine, GWAS Catalog GCST90671940, harmonised GRCh38 file. The file metadata records 341,050 European-ancestry individuals (10,881 cases and 330,169 controls in the author note) and a PLINK2 Firth-fallback logistic model with sex, age and 10 principal components. Regions were read with pysam/tabix from the harmonised `.h.tsv.gz`.
- FinnGen release 11 endpoint `G6_MIGRAINE`, manifest counts 23,899 cases and 341,884 controls. A full pass of the gzipped summary statistics extracted ±500 kb windows, and the tabix index was used to look up the UK Biobank lead variants.

Structures, all from RCSB mmCIF, atoms parsed directly:

- 6UMG, X-ray, 2.7 Å, Rwork 0.245, Rfree 0.282. Two copies of erenumab Fab heavy and light chains bound to the CALCRL and RAMP1 ectodomains.
- 6E3Y, cryo-EM, 3.3 Å. Full-length CALCRL–RAMP1–Gs with the CGRP peptide (chain P, UniProt P06881).
- 6UMH, X-ray, 2.15 Å. Erenumab Fab with no receptor, used as the unbound comparison.

No antibody–receptor co-crystal was assumed from a database label. The 6UMG coordinate file was tested as a complex: entity records name the chains, and heavy-atom distances were calculated from Cartesian coordinates.

## Link 1. Disease to target

**CALCA / CALCB: association, replicated in direction but not in significance. Not a causal gene assignment.**

In the UK Biobank migraine file the CALCA/CALCB region is the only CGRP-pathway locus that clears a genome-wide threshold.

| Window | Variants | Minimum p | Lead | Effect |
| --- | --- | --- | --- | --- |
| CALCA body | 9 | 2.91×10⁻⁸ | rs5242, 11:14,967,452, G>A | beta +0.081, SE 0.015, AF 0.32 |
| CALCB body | 354 | 8.54×10⁻⁹ | rs903808, 11:14,977,643, T>C | beta −0.082, SE 0.014, AF 0.64 |
| CALCA–CALCB ±250 kb | 1,603 | 3.98×10⁻⁹ | rs7930346, 11:15,098,415, T>A | beta −0.084, SE 0.014, AF 0.62 |

Nineteen variants in the ±250 kb window have p < 5×10⁻⁸, and 172 pass a window Bonferroni of 0.05/1603. The lead sits about 15 kb downstream of the CALCB transcription end, inside a run of genome-wide variants that also covers the CALCA body (rs5242 is inside CALCA). The top variants span roughly 131 kb, so this is one associated interval, not two independent gene hits. No LD reference panel was applied, so these 19 variants were not collapsed to an independent-SNP count.

Controls in the same file, using about 100–250 kb windows, do not show this:

- INS: minimum p 2.48×10⁻³ (814 variants)
- ACTB: minimum p 9.87×10⁻³ (949 variants)
- CALCR (calcitonin receptor, not the CGRP receptor): minimum p 5.33×10⁻³ (1,037 variants)
- RAMP3: minimum p 1.34×10⁻³ (1,204 variants)

RAMP2 has a minimum p of 2.22×10⁻⁵ (177 variants). That passes a naive 0.05/177 cutoff but does not approach 5×10⁻⁸, and the window is variant-poor, so it is not counted as support.

FinnGen R11 does not replicate the association at genome-wide or suggestive significance. The same alleles do point the same way. For seven UK Biobank variants at this locus, including rs7930346, rs903808, rs5242, rs3781719 and rs2956, the FinnGen beta on the same allele is negative when the UK Biobank beta is negative and positive when it is positive (7/7). The FinnGen p-values for those variants are 0.076–0.28. rs5242, the variant inside CALCA, is p = 0.079 with beta +0.019 versus UK Biobank beta +0.081. The best FinnGen variant in the 300 kb CALCA/CALCB window is rs117740298 (p = 1.13×10⁻⁴, beta +0.098, AF 0.035), which does not pass a window Bonferroni.

What this is not: a colocalisation with a CALCA or CALCB eQTL, a Mendelian randomisation, or a coding-variant test. The public files used here do not identify the causal gene inside the chr11 interval. CALCA and CALCB are the obvious candidates because they encode the CGRP peptides and the signal covers both bodies, but a neighbouring gene is not excluded.

**CALCRL and RAMP1: no migraine association in either cohort.**

UK Biobank, gene body:

- CALCRL, 270 variants, minimum p 0.010 (rs5837034). ±250 kb minimum p 1.02×10⁻³. No variant with p < 1×10⁻⁵.
- RAMP1, 297 variants, minimum p 2.65×10⁻³ (rs6746771, beta +0.071, AF 0.094). ±250 kb minimum p 6.29×10⁻⁴, and that lead is outside the gene.

FinnGen R11, gene body or local window:

- CALCRL body minimum p 0.011; ±500 kb minimum p 1.23×10⁻⁴, on a rare variant near LINC01090, not inside CALCRL. The ±500 kb minimum is about what a uniform null predicts for 7,386 tests (expected minimum ≈ 1.4×10⁻⁴).
- RAMP1 body minimum p 4.88×10⁻⁴ (rs7582777). The same SNP in UK Biobank is not the lead. FinnGen p for the UK Biobank RAMP1 lead rs6746771 is 0.40.

A matched-window empirical null across the UK Biobank genome was started and then abandoned: after the first successful remote tabix queries, later random-window reads returned BGZF seek errors. The negative-control loci above are the null that was actually completed. They are enough to say the CALCA/CALCB signal is unusual relative to the control windows that were queried, and that CALCRL and RAMP1 look like those controls.

Strength for link 1: association at the peptide-gene interval in one large cohort, same-direction but underpowered in a second cohort. No association at the receptor genes. Not causal.

## Link 2. Target to drug

**Direct measurement that erenumab Fab contacts the CALCRL/RAMP1 ectodomain. Structural inference, not a functional blockade measurement, that this contact blocks CGRP.**

6UMG contains two independent copies (chains H/L/C/R and h/l/c/r). Both were measured. In the first copy, 494 heavy-atom pairs fall within 4.5 Å between Fab and receptor: 26 CALCRL residues and 8 RAMP1 residues on the receptor side, 18 heavy-chain and 9 light-chain residues on the Fab. The second copy has 482 such pairs and the same residue pattern. Closest approach is 2.41 Å (heavy-chain Tyr115 OH to CALCRL Leu24 O).

The interface is mostly heavy chain. Of 18 heavy-chain contact residues, 9 fall in the CDR3 interval (residues 105–117), 2 in CDR1, 1 in CDR2, and 6 in framework positions that include the CDR2-adjacent loop (Phe53–Ser56) and the start of CDR3. Light-chain contacts are fewer: CDR1 Asn31, Asn32, Tyr33, plus framework residues including Lys67. Twelve distinct residue pairs have a nitrogen/oxygen approach under 3.2 Å. Side-chain pairs consistent with salt bridges under 4 Å are light-chain Lys67–CALCRL Glu26 (2.76 Å), heavy-chain Asp54–CALCRL Arg119 (2.80 Å), and heavy-chain Lys113–CALCRL Asp94 (3.51 Å). These distances are geometry, not an energy calculation.

The CALCRL residues in the crystal match UniProt Q16602. The ectodomain sequence from Glu23 onward is the wild-type sequence; residues 60–61 are unmodelled. RAMP1 residues from Cys26 match UniProt O60894. The Fab sequences are those deposited as “erenumab Fab heavy chain, IgG1” and the light chain. This analysis did not re-identify the antibody from an independent patent sequence, so the chain identity is the PDB annotation plus the internal consistency of the two copies.

Overlap with the CGRP site was measured against 6E3Y, not inferred from a figure. Peptide heavy atoms within 4.5 Å of CALCRL touch 27 ectodomain residues (auth numbers ≤150). Seventeen of those are also within 4.5 Å of erenumab in 6UMG: Asp70, Gly71, Trp72, Phe92, Asp94, Phe95, His114, Ala116, Ser117, Arg119, Thr120, Trp121, Thr122, Tyr124, Asn128, Thr131, His132. Jaccard overlap of the two CALCRL contact sets is 0.47. RAMP1 contributes little to the peptide interface in 6E3Y (only Trp84 and Pro85 within 4.5 Å); both of those are also erenumab contacts, but the antibody’s RAMP1 footprint is larger (Ala70, Asp71, Trp74, Glu78, Cys82, Phe83, Trp84, Pro85).

The two ectodomain structures were superimposed on 89 shared CALCRL Cα atoms (RMSD 2.03 Å). After that transform, RAMP1 Cα RMSD is 2.20 Å, so the heterodimer orientation agrees at the scale of the ectodomain. In that frame the Fab and the CGRP peptide occupy the same volume: minimum heavy-atom distance 0.14 Å, 130 atom pairs under 2 Å, 927 under 4 Å. Fourteen of 34 peptide residues have an atom within 2 Å of the transformed Fab, including the C-terminal cluster Ser34, Asn31, Phe37, Lys35, Ala36 and Phe27. Those peptide numbers are the 6E3Y chain numbering of the 37-residue CGRP construct (UniProt P06881 residues 83–119 are the mature peptide ACDTATCVTHRLAGLLSRSGGVVKNNFVPTNVGSKAF). A 0.14 Å approach is a steric clash, not a second binding mode.

Unbound control: 6UMH has two Fab copies and no receptor. One copy (chains h/l) matches the bound Fab after framework superposition (heavy-chain CDR3 Cα RMSD 0.80 Å, max 1.12 Å; light-chain interface RMSD 0.39 Å). The other copy (chains H/L) does not: CDR3 Cα RMSD 9.95 Å, with residues 106–111 displaced by 11–15 Å, and the local CDR3 shape itself differs (RMSD 4.97 Å on 13 Cα). Crystal packing does not explain that outlier: CDR3 contacts of free chain H are to its own light chain, as they are for the matching copy. The bound complex is therefore one Fab conformation, shared with one of the two unbound copies, while the second unbound copy shows that CDR3 can move. That supports conformational selection or induced fit at CDR3; it is not a quantitative affinity.

What is missing for a stronger target–drug grade: a cell or biochemical experiment in which erenumab, and not a control antibody, reduces CGRP-dependent cAMP or binding, with a concentration series. No such raw assay table was analysed here. The structural result says the Fab binds the ectodomain and cannot coexist with peptide in the pose seen in 6E3Y. It does not by itself measure signalling blockade in a migraine-relevant cell, and it does not show that the therapeutic IgG, as opposed to this Fab, has the same pose. Full-length CALCRL in 6E3Y also has transmembrane contacts from the peptide that the Fab, bound only to the ectodomain, does not address.

Strength for link 2: direct structural measurement of binding to CALCRL/RAMP1, with an unbound Fab control and a peptide-bound receptor control. Blockade of CGRP signalling is a geometric inference from steric overlap, not a measured perturbation.

## Conclusion

The peptide genes and the receptor genes do not carry the same genetic evidence. Migraine association is present at CALCA/CALCB in UK Biobank (lead p = 3.98×10⁻⁹) and is only same-direction in FinnGen. CALCRL and RAMP1 show no association beyond chance in either file. Erenumab, as the Fab in 6UMG, binds the CALCRL/RAMP1 ectodomain at a surface that overlaps the CGRP peptide surface, and the superimposed Fab collides with the peptide. The disease–target link is an association at the ligand locus, not a causal demonstration at the receptor. The target–drug link is a direct binding measurement plus a structural prediction of competitive blockade.
