# CGRP receptor in migraine and erenumab engagement

## Result and evidence level

| Link | What the measurements establish | Strength |
|---|---|---|
| Migraine → CALCA/CALCB locus | A genome-wide migraine association at rs1496162, with concordant independent FinnGen evidence and a combined association of OR 1.045 (P = 1.37e-14). The variant is inside CALCB and 9,170 bp from CALCA, so the associated gene is unresolved. | Association with independent replication; no causal-gene measurement |
| Migraine → CALCRL/RAMP1 receptor | No genome-wide association was detected in the large multi-ancestry migraine meta-analysis or FinnGen at CALCRL or RAMP1. This does not exclude an effect below the available power. | No detected association |
| Erenumab → CALCRL/RAMP1 | The 2.7 Å crystal structure 6UMG directly observes an erenumab Fab bound to the CALCRL extracellular domain and RAMP1. | Direct structural binding measurement |
| Erenumab → blockade of CGRP signalling | Receptor alignment with the 3.3 Å CGRP-bound active receptor structure 6E3Y shows that erenumab and CGRP share receptor contacts and occupy mutually incompatible space. | Strong mechanistic prediction; not a direct signalling measurement |

Thus the disease genetics support a calcitonin/CGRP-family locus, but they do not single out CALCA, and they do not support CALCRL or RAMP1 as migraine loci in these data. Erenumab engagement of the receptor is directly observed structurally. Competitive blockade of signalling is strongly predicted by the two experimental structures, but the analysed public data do not contain a matched functional experiment showing reduced CGRP-evoked signalling.

## Data and processing

I used summary statistics and measurements rather than curated target, mechanism, or association conclusions. GWAS Catalog was used to locate downloadable study files; no GWAS Catalog association records were used. The inputs were:

- Migraine multi-ancestry meta-analysis GCST90000016: GRCh38-harmonised summary statistics. The study metadata reports 28,852 cases and 525,717 controls across the listed ancestry groups (26,052 European, 569 East Asian, 1,142 Hispanic or Latin American, 296 African American or Afro-Caribbean, 208 African, 278 South Asian, and 307 other admixed cases).
- FinnGen R12 `G6_MIGRAINE` (26,894 cases, 374,605 controls) and `MIGRAINE_TRIPTAN` (55,116 cases, 445,232 controls), read from the release manifest and indexed source files.
- UK Biobank migraine release GCST90077745 (14,131 cases, 317,623 controls), used as an additional, smaller check.
- GTEx v8 cis-eQTL and DAP-G fine-mapping output for CALCA, CALCB, and CALCRL in eight prespecified brain, nerve, artery, and blood tissues. The 1000 Genomes phase 3 EUR sample set (503 people) supplied raw phased genotype dosages for LD calculations.
- RCSB entries 6UMG (X-ray, 2.7 Å; erenumab Fab plus receptor extracellular domains) and 6E3Y (cryo-EM, 3.3 Å; active CGRP receptor–Gs complex). CALCRL and RAMP1 chain identities were checked by comparing the observed chain sequences with UniProt Q16602 and O60894.

For each gene I used its gene body plus 500 kb on either side and retained variants with positive standard errors. Effects were log odds ratios. The GCST90000016 file supplied log(odds ratio) and, where needed, standard errors were recovered from its P values on the log-odds scale. Study effects at rs1496162 had the same reference/effect alleles. I combined GCST90000016 and FinnGen triptan with fixed-effect inverse-variance weights. I used only one FinnGen endpoint in this combination because the two FinnGen endpoints share participants. Heterogeneity was assessed with Cochran's Q.

The extraction and calculations are in `analysis/extract_harmonized_gwas.py`, `analysis/genetic_summary.py`, and their JSON/TSV outputs. The exact executed summaries are in `analysis/gwas/extraction_summary.json` and `analysis/genetic_summary.json`.

## Disease–target link

### CALCA/CALCB locus

In GCST90000016, 15 variants in the CALCA ±500 kb window passed genome-wide significance (P < 5e-8). The lead was rs1496162 at chr11:14,981,527 (GRCh38), beta = 0.05657 per G allele, SE = 0.00920, P = 7.68e-10, OR = 1.058. In FinnGen `G6_MIGRAINE`, the best variant in this window was rs3061019 (P = 5.94e-5), and there were no genome-wide significant variants. rs1496162 itself was directionally concordant but not individually significant in this broad migraine endpoint: beta = 0.01742, SE = 0.00986, P = 0.077.

The more severe, triptan-enriched FinnGen endpoint was informative at the same variant. For rs1496162 it gave beta = 0.03565, SE = 0.00718, P = 6.86e-7, OR = 1.036. Combining this independent cohort with GCST90000016 gave beta = 0.04358, SE = 0.00566, OR = 1.0445, P = 1.37e-14. Cochran's Q was 3.21 on one degree of freedom (heterogeneity P = 0.073), so the two effects are compatible. This is independent replication of direction and effect, with a highly significant pooled association.

The variant does not resolve the gene. rs1496162 is inside CALCB (chr11:14,904,997–15,082,342) and is 9,170 bp beyond the end of CALCA. It is therefore a CALCA/CALCB locus association, not a CALCA-specific assignment.

Expression data do not repair that ambiguity. Among the selected GTEx tissues, CALCB had a cis-eQTL in Brain_Cerebellum (lead rs10766197, P = 2.12e-10; largest DAP-G PIP = 0.186). Eleven evaluable CALCB credible-set variants had r2 = 0.021–0.032 and |D'| = 0.196–0.284 with the migraine lead in 503 EUR genotypes. That weak LD is consistent with distinct migraine and cerebellar-expression signals and does not support colocalization. CALCA had only weak eQTL evidence (for example, P = 1.45e-5 in hypothalamus), no DAP-G credible set in the selected tissues, and its queried eQTL variants were monomorphic in the 503 EUR 1000 Genomes reference, so their LD with rs1496162 could not be estimated. These are LD comparisons rather than a full colocalization model, but they provide no positive evidence that the migraine association acts through CALCA expression.

### CALCRL and RAMP1

For CALCRL, GCST90000016 had no genome-wide significant variant in the ±500 kb window: the smallest P was 0.00638. FinnGen `G6_MIGRAINE` also had none; its smallest P was 6.81e-5 at a very low-frequency variant (rs554260594). The smaller UK Biobank release likewise had no genome-wide significant variant (minimum P = 0.00436). RAMP1 had no genome-wide significant variant in GCST90000016 (minimum P = 0.00179).

CALCRL nevertheless has a strong arterial expression signal in GTEx (Artery_Tibial lead rs62172372, P = 1.75e-72; DAP-G maximum PIP = 0.984). Because there is no migraine association at the receptor locus, this expression signal cannot be colocalized with migraine and does not create disease–target evidence.

The genetic conclusion is therefore split. The migraine data support a calcitonin-family locus near CALCA/CALCB. They do not support CALCRL or RAMP1. A disease–target causal claim for CALCA would require human trigeminal or vascular eQTL/sQTL data in the relevant cell type, fine-mapping that separates CALCA from CALCB, and an allele-specific perturbation showing that the migraine variant changes CALCA expression, splicing, or peptide function. GTEx v8 lacks trigeminal ganglion, which is a material tissue gap.

## Target–drug link

### Direct binding and interface measurement

PDB 6UMG is an experimental X-ray structure of an erenumab Fab bound to the extracellular CALCRL/RAMP1 complex. I parsed the atomic coordinates and counted receptor residues with any non-hydrogen atom within 4 Å of an antibody non-hydrogen atom. In the first crystallographic copy, the heavy chain contacted 17 CALCRL and 6 RAMP1 residues; the light chain contacted 7 CALCRL and no RAMP1 residues. The union is 24 CALCRL and 6 RAMP1 residues. The closest heavy-atom distances were 2.41 Å for heavy-chain/CALCRL, 2.73 Å for light-chain/CALCRL, and 2.78 Å for heavy-chain/RAMP1. The second crystal copy showed the same chain pattern (18 CALCRL and 6 RAMP1 contacts for the heavy chain, 5 CALCRL contacts for the light chain). This is a direct observation of antibody–receptor contact, not a docking result.

### Competition with CGRP

PDB 6E3Y independently contains CGRP bound to the active CALCRL/RAMP1–Gs complex. Using the same 4 Å definition, CGRP contacted 42 CALCRL and 2 RAMP1 residues. After mapping receptor sequences, 12 CALCRL residues and one RAMP1 residue were contacted by both erenumab and CGRP. I then superimposed only sequence-identical receptor C-alpha atoms from 6UMG onto 6E3Y. The fit used 167 C-alpha atoms and had RMSD 1.75 Å.

In that receptor frame, the 6UMG Fab and the 6E3Y CGRP had a minimum heavy-atom separation of 0.37 Å and 497 atom pairs closer than 3 Å. The overlap is therefore not limited to a few shared contacts: the two bound objects occupy the same physical region. This provides a strong geometric explanation for competitive inhibition of CGRP binding.

The limits are explicit. 6UMG contains a Fab and the extracellular receptor domains, whereas 6E3Y contains CGRP, the full active receptor, and Gs. The structures were determined under different conditions and at different resolutions, and receptor conformational changes could alter induced-fit interactions. The alignment and clash calculation predict steric competition; they do not measure a change in intracellular Gs activation. The public data analysed here therefore establish binding directly and blockade as a strong structural prediction, not as a direct perturbation measurement.

A direct blockade claim would need a matched dose–response experiment in cells expressing human CALCRL/RAMP1: CGRP-evoked cAMP or Gs activation with vehicle, erenumab, and an isotype or paratope-mutant control across antibody concentrations, with replicate precision. A solution affinity measurement (for example SPR or BLI) for the full IgG against intact receptor would additionally connect the crystallographic Fab interaction to whole-antibody binding.

## Overall interpretation

The strongest defensible chain is narrower than the published triplet. Migraine genetics independently replicate a calcitonin-family association, but the data assign it to a CALCA/CALCB locus without choosing CALCA, and find no CALCRL or RAMP1 association. Separately, experimental structures directly show erenumab binding at the CALCRL/RAMP1 interface and place its epitope in steric conflict with bound CGRP. That structural result supports receptor engagement and predicts signalling blockade. It does not convert the lack of a receptor disease association into a genetic finding, nor does epitope overlap substitute for a direct signalling assay.
