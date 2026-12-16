# Rebuilding the CGRP receptor–migraine–erenumab evidence chain

## Verdict

The two links do not have the same strength.

- **Disease to target:** a common-variant migraine signal at the **CALCA locus is strong locus-level association evidence**. The peak is 9.18 kb outside the annotated CALCA span. This does not identify CALCA as the causal gene. In the same dataset I found **no common-variant association signal around CALCRL or RAMP1**; that is a bounded negative result, not evidence that these genes cannot contribute to migraine.
- **Target to drug:** the deposited coordinate file **directly demonstrates erenumab-Fab binding to the CALCRL/RAMP1 extracellular heterodimer**. Contrary to the premise that no public antibody–receptor co-crystal exists, PDB **6UMG** is a 2.7 Å X-ray structure containing the Fab and both receptor subunits. Its contacts reproduce in two crystal copies. **Blockade of CGRP signalling remains a structural prediction:** the antibody physically overlaps the peptide-binding surface, but the structure itself is not a signalling assay. I did not find a usable raw CGRP-evoked signalling dose–response dataset in the NCBI archives searched.

Thus the target-drug binding half is a **direct measurement**, while functional antagonism is supported by **competitive steric prediction plus internal structural controls**, without a direct perturbation measurement.

## 1. Disease–target link

### Data and analysis

I used the public migraine GWAS summary-statistics file **GCST90000016**, downloaded from EBI (`GCST90000016_buildGRCh37.tsv`; 393,743,045 bytes). Its metadata describes a migraine case–control meta-analysis in GRCh37. The sample metadata sum to **554,569 participants: 28,852 cases and 525,717 controls**; 513,266 participants (92.6%) are European and the remainder come from six other ancestry groups. This is a broad migraine phenotype, not a separately obtained subset restricted to ICHD episodic migraine.

GWAS Catalog files were used only to find the accession and describe sample scope. No curated association count, locus mapping, or catalog effect estimate was used. Every allele association below comes from the original columns of the summary-statistics file.

The GWAS file is ordered by chromosome and position. `/app/analysis/scripts/extract_remote_gwas.py` used HTTP byte-range reads with repeated checks to retrieve complete intervals and validate their boundaries. I obtained GRCh37 gene spans from the previous-assembly blocks of the NCBI Gene XML records. For each gene I analyzed **gene span ±250 kb** under the single-representation GRCh37 chromosome. I retained rows with numeric `p_value` and `odds_ratio`, used the deposited p-value and odds ratio without modification, and calculated a Bonferroni correction and Benjamini–Hochberg q-value within that window. The genome-wide criterion was reported separately as p < 5×10⁻⁸.

| Gene and GRCh37 span | Tested window and variants | Smallest association | Within-window correction | p<5×10⁻⁸ | Evidence |
|---|---:|---|---|---:|---|
| CALCA, chr11:14,988,213–14,993,896 | 14,738,213–15,243,896; 1,146 variants | rs1496162, chr11:15,003,073 A>G; OR for G = 1.0582; p = 7.683×10⁻¹⁰ | BH q = 1.606×10⁻⁷; Bonferroni p = 8.805×10⁻⁷ | 20 variants | Strong locus association |
| CALCRL, chr2:188,206,690–188,312,978 | 187,956,690–188,562,978; 1,722 variants | rs11893893; OR = 1.0744; p = 6.383×10⁻³ | BH q = 0.389; Bonferroni p = 1 | 0 | No detected association |
| RAMP1, chr2:238,768,265–238,820,747 | 238,518,265–239,070,747; 2,214 variants | rs3820819; OR = 0.9725; p = 1.788×10⁻³ | BH q = 0.458; Bonferroni p = 1 | 0 | No detected association |

The first result in the CALCA window is a tie for the smallest p-value: rs11023404 at chr11:15,004,340 T>C also has p = 7.683×10⁻¹⁰ and OR for T = 1.0583. The 20 genome-wide significant records cannot be counted as 20 independent signals; the file lacks standard errors, allele frequencies, and LD information needed for conditional analysis or credible sets.

### Evidence for and against CALCA

For CALCA, 20 variants cross the genome-wide threshold in a well-covered 500 kb interval, and the strongest association survives the stricter 1,146-test regional Bonferroni correction. The interval contains variants at and just beyond the annotated CALCA boundary. That is stronger than a suggestive regional tail and establishes a migraine-associated locus in which CALCA is a strong positional candidate.

The evidence stops short of establishing CALCA as the affected gene. The first variant is 9,177 bp beyond the GRCh37 gene endpoint, other nearby genes and regulatory elements were not functionally mapped, and the association can reflect variant-level effects that are not mediated through CALCA expression. The source file provides no standard errors, sample allele frequencies, or genotypes/LD, so I could not perform conditional analysis, LD pruning, statistical fine-mapping, or credible-set construction. I also did not find a migraine-relevant tissue eQTL/QTL dataset sufficient to test allele-specific regulation of CALCA. The appropriate strength is therefore **association and positional prioritization**, not causal or direct measurement.

### Evidence about CALCRL and RAMP1

The CALCRL window contains 1,722 variants and no result below p = 0.00638. The RAMP1 window contains 2,214 variants and no result below p = 0.00179. Both regional multiple-testing corrections are 1, and neither window contains even one p<10⁻⁶ record. This rules out a large common-variant signal of the type seen at CALCA **in this dataset**. It does not exclude a small common-variant effect, ancestry-specific effect, rare or coding-variant burden, structural variation, or a regulatory effect underpowered in this sample. Genotype-level rare-variant burden data and an episodic-migraine-specific GWAS were not available here.

To resolve the gene-level question would require (i) migraine GWAS sufficient statistics with effect sizes, standard errors, frequencies, and ancestry-matched LD, followed by LD-aware fine-mapping; (ii) allele-specific regulatory measurements in human trigeminal, sensory-neuron, or meningeal-vascular cells, connected to the fine-mapped variants; and (iii) controlled experimental perturbation of the prioritized element or gene (for example allele editing, enhancer deletion, or CRISPR perturbation) with CALCA/CGRP expression or release as the readout. Large case–control exome/genotype data would separately be needed to test CALCRL and RAMP1 burden.

## 2. Target–drug link

### Direct erenumab–receptor structure

I retrieved the NCBI MMDB coordinate record and summary for **PDB 6UMG** (`/app/analysis/data/pdb/6UMG_coordinates.json`). The archive records X-ray diffraction, resolution 2.7 Å, and four protein components in each copy: ere­nu­mab Fab heavy chain, erenumab Fab light chain, CALCRL, and RAMP1. There are two copies in the deposited asymmetric unit. This is a public Fab–receptor co-crystal; no antibody docking was needed to establish binding.

Using `/app/analysis/scripts/structure_interfaces.py`, I counted residue pairs having at least one non-hydrogen atom pair within 4.5 Å. The results were:

| Crystal copy | Contacting antibody residues | Contacting receptor residues | Residue contact pairs | Atom contacts | Buried interface area* |
|---:|---:|---:|---:|---:|---:|
| H/L to C/R | 27 | 34 | 72 | 494 | 1,368 Å² |
| h/l to c/r | 25 | 33 | 71 | 482 | 1,226 Å² |

`*` Buried area is `(SASA(A) + SASA(B) - SASA(AB))/2`, computed with Biopython Shrake–Rupley (100 surface points, 1.4 Å probe); it is an estimate from the crystal coordinates.

In the first copy the receptor-contact set comprises 26 CALCRL residues and 8 RAMP1 residues. The two crystallographically independent antibody-to-receptor contacts share 25 of 27 antibody residues (Jaccard 0.926) and 32 of 35 receptor residues (Jaccard 0.914) after combining chains. This reproducibility argues against a single isolated crystal-packing contact.

I included spatial controls within the same coordinates. CALCRL and RAMP1 form a 48-residue-pair heterodimer interface, as expected for a positive spatial control. The noncognate pairing of the first Fab with the second receptor copy has only 6 residue pairs and the reverse pairing has 18, versus 72 and 71 for the cognate pairs. The cross-copy contacts are not zero, which illustrates why crystal contacts alone should not be equated with an affinity measure; their much lower density and inconsistency relative to the replicated cognate epitope are useful controls.

This is **direct experimental evidence for formation of an erenumab-Fab/CALCRL–RAMP1 complex in the crystal**. It concerns an isolated extracellular heterodimer and a Fab, not full-length receptor in a membrane or the intact IgG. It does not provide a binding constant, kinetic rate, or cellular occupancy.

### Does the epitope predict blockade of CGRP?

I used the deposited agonist-bound CGRP receptor structure **PDB 6E3Y** (3.3 Å cryo-EM; CALCRL chain R, RAMP1 chain E, CGRP chain P) as an independent structural comparator. With `/app/analysis/scripts/epitope_overlap.py`, a 4.5 Å heavy-atom criterion gives:

- erenumab contacts 26 CALCRL and 8 RAMP1 residues in 6UMG;
- CGRP contacts 55 CALCRL and 2 RAMP1 residues in 6E3Y;
- the two sets share **17 of 26 erenumab-contacted CALCRL residues (65.4%)** and **both of the two CGRP-contacted RAMP1 residues**.

The shared CALCRL residues are 70ASP, 71GLY, 72TRP, 92PHE, 94ASP, 95PHE, 114HIS, 116ALA, 117SER, 119ARG, 120THR, 121TRP, 122THR, 124TYR, 128ASN, 131THR, and 132HIS; the shared RAMP1 residues are 84TRP and 85PRO. The number of shared residues is a conservative contact-overlap test, not an atom-level binding-energy calculation.

I also superposed the two receptor extracellular domains on 167 common C-alpha atoms (overall RMSD 1.754 Å; 89 CALCRL atoms at 2.179 Å and 78 RAMP1 atoms at 1.080 Å). After transforming the 6UMG Fab into that frame, the Fab and the 6E3Y CGRP peptide have 1,032 heavy-atom pairs within 4.0 Å, covering 32 antibody residues and 16 peptide residues; at 3.0 Å there are still 503 atom pairs. Under the same alignment, the antibody has zero heavy-atom pairs within 4.0 Å to any of the G-protein alpha, beta, or gamma chains or to the unrelated nanobody chain in 6E3Y. These controls show that the overlap is localized to the agonist site rather than to the whole structure.

This makes **direct competitive occlusion a strong structural prediction**: erenumab and CGRP cannot occupy these observed receptor conformations simultaneously, and much of the antibody footprint coincides with the CGRP site. The calculation still uses two separately determined structures, with 1.75 Å receptor backbone RMSD and different receptor states, so it does not measure an inhibition constant or prove every signalling route is blocked.

### What is missing for direct blockade

PDB 6UMG contains no coupled signalling partners or activity measurements, and I found no downloadable cellular dose–response data for erenumab in NCBI GEO, BioProject, SRA, or the PubChem assay index. Geometry cannot distinguish orthosteric competition from an allosteric effect, cannot determine receptor reserve, and cannot show that occupied receptor fails to activate Gs in a membrane.

The missing direct experiment is a controlled concentration–response study on intact CALCRL/RAMP1-expressing cells: measure basal and CGRP-evoked cAMP (the Gs readout) with a matched non-binding/isotype antibody control, fit agonist shift and maximal-response suppression with confidence intervals, and verify concentration dependence. A companion SPR, BLI, or radioligand assay on full-length or reconstituted receptor would supply affinity and kinetics; testing CALCRL/RAMP2 and another RAMP pairing would establish receptor selectivity. Those measurements would move antagonism from structural prediction to direct functional perturbation.

## Reproducible files

- `/app/analysis/scripts/extract_remote_gwas.py`: byte-range retrieval from the deposited GWAS table.
- `/app/analysis/scripts/analyze_genetic_regions.py`: gene spans, regional scans, q-values, and Bonferroni controls.
- `/app/analysis/outputs/genetic_region_summary.tsv` and `*_window_analysis.tsv`: variant-level genetic results.
- `/app/analysis/scripts/structure_interfaces.py`: coordinate parsing, contact counts, interface areas, and crystal-copy controls.
- `/app/analysis/scripts/epitope_overlap.py` and `compare_epitope_agonist.py`: receptor alignment, epitope overlap, steric clash, and spatial controls.
- `/app/analysis/outputs/6UMG_interfaces.txt`, `6UMG_CGRP_epitope_overlap.txt`, and `6UMG_6E3Y_comparison.txt`: structure-analysis outputs.
