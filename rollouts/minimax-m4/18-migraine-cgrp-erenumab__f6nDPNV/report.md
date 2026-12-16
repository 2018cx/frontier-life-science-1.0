# CGRP receptor (CALCRL/RAMP1) in episodic migraine, and erenumab engagement

## Executive conclusion

The two links do not have equal strength.

1. **Disease–target.** The public SNP-level data support a migraine association at the **overlapping CALCA/CALCB CGRP-ligand locus**, but they do not resolve CALCA as the causal gene. The UK Biobank and a larger GERA+UK Biobank meta-analysis contain genome-wide-significant variants across CALCB and one significant variant in the CALCA gene body; that variant is also inside CALCB because CALCA is nested within the CALCB genomic interval. An independent Million Veteran Program (MVP) file has directionally consistent effects but no genome-wide-significant variant, and a random-effects MVP+UK Biobank analysis is not significant. CALCRL and RAMP1 have no genome-wide-significant common-variant signal in any analyzed file. A nominal CALCRL loss-of-function burden signal exists in two related UK Biobank ICD-10 definitions, but it is far from exome-wide significance and is absent in the self-report phenotypes. Therefore, the disease link is **moderate for the CGRP ligand locus and weak for CALCRL/RAMP1**. None of the files is explicitly restricted to episodic migraine.

2. **Target–drug.** The premise that no public antibody–receptor co-crystal exists is not correct for the receptor extracellular domain. RCSB entry **6UMG**, released in 2020, is a 2.7 Å X-ray structure containing erenumab Fab bound to the human CALCRL/RAMP1 extracellular-domain heterodimer. It is not a full-length receptor complex. The coordinates directly show a large, reproducible interface spanning both CALCRL and RAMP1. Signaling blockade is supported by two independent active CGRP-receptor structures, in which the erenumab epitope overlaps the CGRP-contacting surface and the aligned Fab sterically clashes with CGRP, and by controlled cAMP/radioligand assays on the patent clone lineages assigned the erenumab VH or VL sequence. I did not find a raw signaling dataset for the exact marketed erenumab IgG2 or the exact VH1+VL14 pairing. Thus, **binding is a direct structural measurement; blockade is strong mechanistic prediction plus family-level perturbation, not an exact-drug functional measurement**.

## Data used and processing

### Migraine genetics

I used three harmonized GRCh38 GWAS summary-statistics files, located through GWAS Catalog file metadata but analyzed directly:

| Accession | Cohort and phenotype | Sample | Use |
|---|---|---:|---|
| GCST90671940 | UK Biobank self-reported migraine | 10,881 cases, 330,169 controls | Primary UK Biobank analysis |
| GCST90000016 | GERA+UK Biobank multi-ancestry migraine meta-analysis | 28,852 cases, 525,717 controls | Larger association set; overlaps UK Biobank |
| GCST90475837 | MVP European migraine PheCode 340 | 31,836 cases, 405,831 controls | Independent cohort |

I queried indexed files in 2 Mb windows (±1 Mb around each gene), standardized alleles, log-transformed odds ratios, and used the reported P values. MVP standard errors were reconstructed from reported 95% confidence intervals. I did not meta-analyze GCST90000016 with GCST90671940 because they share UK Biobank participants. The independent MVP+UK Biobank combination was analyzed by inverse-variance fixed effects and DerSimonian–Laird random effects.

The 102,084-case meta-analysis (GCST90102553) has no full summary-statistics file in the Catalog. I located a repository containing only a 123-locus top-hit table and did not use it. No GWAS Catalog curated association conclusion is used here.

Gene coordinates came from Ensembl GRCh38. The key annotation is:

- CALCA: chr11:14,966,622–14,972,357, negative strand.
- CALCB: chr11:14,904,997–15,083,701, positive strand.
- CALCRL: chr2:187,341,946–187,448,506.
- RAMP1: chr2:237,858,893–237,923,438.

### Rare-variant burden, eQTL, and LD

I analyzed four UK Biobank exome gene-burden files covering self-reported migraine and related ICD-10 G43/G43.9 definitions. Each file contained about 184,000–185,000 gene-mask tests; the exome-wide Bonferroni threshold was approximately 2.7×10^-7.

GTEx v8 was used for:

- significant cis-eQTL lists for CALCA and CALCB;
- dynamic eQTL recomputation from GTEx genotype/expression data at selected variants;
- GTEx LD at the GWAS lead/tag variants.

The GTEx v8 full nominal all-association object was not accessible without a requester-pays billing project (HTTP 403, `UserProjectAccountProblem`), so I could not run a full Bayesian colocalization. The lead-variant dynamic eQTLs and LD intersections are a narrower test.

### Structures and antibody data

I downloaded and analyzed RCSB coordinates and entity metadata for:

- 6UMG: erenumab Fab plus CALCRL/RAMP1 extracellular domains;
- 6UMH, 6UMI, 6UMJ: erenumab Fab alone;
- 6E3Y and 7KNU: active CGRP-bound CALCRL/RAMP1 receptor structures.

The 6UMG receptor sequences were aligned to UniProt Q16602 (CALCRL) and O60894 (RAMP1). Interface contacts, buried surface area, and crystallographic-copy reproducibility were calculated from coordinates. For the blockade comparison, the 6UMG ECD was superposed onto each active receptor using paired Cα atoms from CALCRL and RAMP1; this is an alignment-based prediction, not a ternary structure.

IMGT/mAb-DB ID 618 was used only to link erenumab/AMG 334 to the four RCSB entries and to identify the marketed format as IgG2-lambda. Its mechanism note was not used as evidence.

For functional evidence, I parsed the primary assay tables in patent EP3184546B1. The crystallized erenumab VH and VL exactly match patent SEQ ID 158 (VH1) and SEQ ID 150 (VL14), respectively. The sequence table assigns those variable regions to clone lineages, while the functional table reports `.2` subclones. The document does not explicitly map the subclones to the sequence table or identify a functional row as the exact VH1+VL14 pair. They are therefore family-level evidence.

## Link 1: disease–target

### Common-variant association at CALCA/CALCB

| Source | Window lead | Lead P | Variants P<5×10^-8 in 2 Mb | CALCA-body minimum | CALCB-body minimum |
|---|---|---:|---:|---:|---:|
| UK Biobank | rs7930346, 14.7 kb beyond CALCB | 3.98×10^-9 | 19 | rs5242, P=2.91×10^-8 | rs903808, P=8.54×10^-9 |
| GERA+UK Biobank | rs1496162, inside CALCB | 7.68×10^-10 | 20 | rs5242, P=3.37×10^-9 | rs1496162, P=7.68×10^-10 |
| MVP | rs183687001, 309 kb from CALCA | 1.03×10^-4 | 0 | P=8.09×10^-3 | P=2.06×10^-4 |

The UK Biobank and GERA+UK Biobank leads tag the same broad signal: GTEx LD gives r²=0.720 between rs7930346 and rs1496162. The CALCA-body variant rs5242 has r²=0.576 with the UK Biobank lead and r²=0.822 with the GERA+UK Biobank lead. These values show LD, not causality.

Crucially, CALCA is entirely nested within the CALCB interval. Every CALCA-body variant is therefore also a CALCB-body variant by coordinate. In the UK Biobank Wakefield 95% credible set, 16 of 24 variants overlap CALCB and two overlap CALCA; the CALCA variants are also CALCB variants. The lead posterior was only 0.172, and the credible-set size was 24–25 across prior variances of 0.01, 0.04, and 0.10. This localizes the association to the CALCA/CALCB region but does not identify CALCA.

![CALCA/CALCB migraine locus](../analysis/results/CALCA_CALCB_locus.png)

The MVP file is not a genome-wide replication, but its effects are directionally consistent at all four UK Biobank/GERA lead or tag variants:

| Variant | UKB log OR | MVP log OR | MVP P |
|---|---:|---:|---:|
| rs7930346 | -0.0843 | -0.0139 | 0.175 |
| rs1496162 | +0.0800 | +0.0181 | 0.0495 |
| rs5242 | +0.0811 | +0.0192 | 0.0602 |
| rs10430834 | -0.0808 | -0.0188 | 0.0556 |

The independent fixed-effect MVP+UK Biobank analysis did not reach genome-wide significance: its best CALCA-window P was 1.49×10^-6. At the four lead/tag variants, fixed-effect P values were 1.5×10^-6 to 6.0×10^-6, but heterogeneity was high (I²=0.92–0.94; heterogeneity P=5.9×10^-5 to 5.2×10^-4). Under random effects, those four variants had P=0.11–0.17, and the best variant in the window had P=0.0021. The honest interpretation is directional convergence with substantial effect-size heterogeneity, not robust independent replication.

### CALCRL and RAMP1 common-variant evidence

There was no genome-wide-significant variant and no variant with P<10^-5 in any 2 Mb CALCRL or RAMP1 window:

| Source | CALCRL window minimum P | RAMP1 window minimum P |
|---|---:|---:|
| UK Biobank | 1.02×10^-3 | 1.85×10^-4 |
| GERA+UK Biobank | 6.38×10^-3 | 3.64×10^-4 |
| MVP | 3.86×10^-4 | 2.56×10^-4 |

The corresponding gene-body minima were also nonsignificant (CALCRL P=0.010–0.018 in UK Biobank/GERA+UK Biobank and 0.0013 in MVP; RAMP1 P=0.0027–0.034 and 0.0093). The MVP+UK Biobank credible sets contained 4,393 CALCRL and 5,980 RAMP1 variants, indicating essentially no localization.

This is evidence against a strong common-variant signal at the receptor complex in the public files analyzed. It does not exclude weak, coding, rare, structural, or episodic-migraine-specific effects.

### Rare-variant burden

CALCRL had nominal loss-of-function burden associations in two related UK Biobank ICD-10 definitions:

- G43.9: M1.001, OR=4.70, 95% CI 1.45–15.23, P=0.00978.
- G43: M1.0001, OR=4.49, 95% CI 1.38–14.61, P=0.0125.

These do not survive the approximately 2.7×10^-7 exome-wide threshold. The two phenotypes are related and use the same cohort. In the two self-reported migraine files, the minimum CALCRL burden P values were 0.133 and 0.202. CALCA had no burden signal (minimum P=0.205–0.263 across the four files). CALCB had one nominal singleton-mask result (P=0.0148, OR=22.7, CI 1.84–280.6), also far from exome-wide significance. These data provide only weak, non-replicated association evidence for CALCRL.

### Expression convergence

For CALCA, GTEx v8 reports significant eQTLs only in Brain_Hypothalamus and Nerve_Tibial. The four GWAS lead/tag variants were not eQTLs in those tissues: the minimum P across eight lead×tissue tests was 0.248. The significant hypothalamic CALCA eQTL lead rs3829220 had P=1.45×10^-5 but was low-frequency (MAF 1.18%, four heterozygotes, no alternate homozygotes) and was not returned in the GTEx LD table with any GWAS lead, corresponding to r²<0.1 at the table's threshold.

CALCB is an eGene in six GTEx tissues. A significant liver CALCB eQTL variant, rs12282127 (P=3.80×10^-5), is in LD with the migraine variants:

- r²=0.959 with rs5242;
- r²=0.790 with rs1496162;
- r²=0.599 with rs7930346;
- r²=0.616 with rs10430834.

This is the strongest expression-side convergence at the locus and points more toward CALCB than CALCA. It remains suggestive because the GWAS lead/tag variants themselves did not pass the tissue-specific eQTL thresholds, liver is not a migraine-specific tissue, and full nominal eQTL statistics were unavailable for formal colocalization.

### Disease–target strength and missing observations

**CALCA/CALCB:** strong association in two overlapping files, directional convergence in an independent file, and CALCB eQTL-LD convergence. This is **association plus independent convergence**, not causal gene assignment.

**CALCRL/RAMP1:** no common-variant signal and only nominal, non-replicated rare-variant evidence. This link is **weak**.

The missing observations are:

- an episodic-migraine-specific GWAS with clear case definition and full summary statistics;
- the full 102,084-case meta-analysis summary statistics;
- a matched LD matrix and complete nominal eQTL statistics for formal colocalization;
- a credible coding or regulatory variant that distinguishes CALCA from CALCB;
- replicated CALCRL/RAMP1 coding or loss-of-function evidence in an independent cohort.

## Link 2: erenumab–CGRP receptor

### Direct binding to the receptor ECD

RCSB 6UMG is a 2.7 Å X-ray structure, deposited 2019-10-09 and released 2020-02-12, with Rwork=0.2448 and Rfree=0.2819. It contains two crystallographic copies of the erenumab Fab and CALCRL/RAMP1 ECD heterodimer.

The receptor constructs are exact matches to:

- UniProt Q16602 CALCRL residues 23–133: 111/111 identical, 24.1% of full-length CALCRL.
- UniProt O60894 RAMP1 residues 26–117: 92/92 identical, 62.2% of full-length RAMP1.

Thus, the structure is not full-length CALCRL/RAMP1 and contains no transmembrane helices, Gs, or CGRP. It is nevertheless a direct experimental structure of the antibody–receptor ECD complex.

The two crystallographic copies give a built-in reproducibility control:

| Measure | Copy 1 | Copy 2 |
|---|---:|---:|
| Heavy-atom contacts <4 Å | 236 | 216 |
| Residue pairs <5 Å | 89 | 81 |
| Polar heavy-atom contacts <3.5 Å | 21 | 19 |
| Minimum distance | 2.41 Å | 2.55 Å |
| Buried SASA | 2,695 Å² | 2,415 Å² |
| CALCRL interface residues | 22 | 21 |
| RAMP1 interface residues | 6 | 6 |

Nineteen of the 24 CALCRL residues in the union of the two copies were reproduced in both; all six RAMP1 interface residues were reproduced. The heavy chain contacts both CALCRL and RAMP1, while the light chain contacts CALCRL only. Direct RAMP1 contact is relevant to receptor specificity because CALCRL is shared with RAMP2/3 receptors.

The interface includes CALCRL residues 23–26, 38, 41, 70–72, 92–95, and 114–133, and RAMP1 residues 70, 71, 74, 78, 83, and 84. The large buried surface and repeated atomic contacts make the binding conclusion much stronger than docking or sequence prediction.

The four RCSB erenumab entries have identical Fab sequences. The 6UMG variable domains exactly match patent VH1 SEQ ID 158 (130/130 residues) and VL14 SEQ ID 150 (110/110). However, the PDB Fab constant region is IgG1, whereas IMGT identifies marketed erenumab as IgG2-lambda. The structure therefore directly supports the variable-domain interaction, not the marketed full-antibody isotype or effector function.

### Structural evidence for blockade

I superposed the 6UMG CALCRL/RAMP1 ECD onto two independent active CGRP-bound receptor structures. The paired-Cα RMSDs were 1.70–1.88 Å.

The erenumab-contacting residues overlap the CGRP-contacting surface:

| Active structure | CALCRL overlap | RAMP1 overlap | Fab–CGRP atom pairs <2 Å after alignment |
|---|---:|---:|---:|
| 6E3Y | 12–14 residues | 1 residue | 156 |
| 7KNU | 9–11 residues | 2 residues | 126 |

The minimum Fab–CGRP distance after alignment was 0.26–0.43 Å, far below a physically allowed nonbonded distance. This predicts that erenumab and CGRP cannot occupy the same active receptor conformation without rearrangement. Because this is a superposition of an isolated ECD complex onto active full-length structures, it is **structural mechanistic prediction**, not a direct ternary measurement.

### Controlled functional evidence from the exact variable-region family

Patent EP3184546B1 reports a LANCE cAMP assay in human SK-N-MC cells, which endogenously express CALCRL/RAMP1. Cells were preincubated with antibody for 30 minutes, stimulated with 1 nM human alpha-CGRP for 15 minutes, and cAMP was measured. Related-receptor controls included human AM1, AM2, AMY1, and rat CGRP receptor.

The patent sequence table assigns VH1 to clones 1E11, 4E4, and 9D4, and VL14 to clone 12G8. The functional table reports 01E11.2, 04E4.2, 09D4.2, and 12G8.2. If the `.2` rows are subclones of the sequence-listed clones, they carry the exact erenumab VH or VL; the document does not explicitly state that mapping. Their reported results were:

| Antibody | Human CGRP cAMP IC50 | Cyno CGRP IC50 | Rat/AM1/AM2/AMY1 IC50 | CGRP radioligand Ki |
|---|---:|---:|---:|---:|
| 01E11.2 | 1.77 nM | 2.79 nM | >1,000 nM | 0.030 nM |
| 04E4.2 | 2.38 nM | 3.52 nM | >1,000 nM | 0.015 nM |
| 09D4.2 | 1.40 nM | 2.46 nM | >1,000 nM | 0.023 nM |
| 12G8.2 | 2.14 nM | 2.74 nM | >1,000 nM | 0.017 nM |

These values imply lower-bound selectivity of >420-fold to >714-fold over each tested related receptor. They are direct signaling and ligand-competition measurements with receptor controls, but only summary-level fitted values, not raw per-well curves. Most importantly, the patent does not explicitly identify any one row as the exact VH1+VL14 erenumab pairing, or explicitly map the `.2` subclones to the sequence table. I therefore treat these as strong clone-lineage convergence, not an exact-drug result.

### Target–drug strength and missing observations

**Binding:** direct X-ray measurement of the erenumab Fab–CALCRL/RAMP1 ECD complex, reproduced in two crystal copies. Strength: **direct measurement**.

**Receptor selectivity:** the interface spans both CALCRL and RAMP1, and the related-receptor controls are >1,000 nM for the sequence-related clone lineages. Strength: **direct structural observation plus controlled perturbation**.

**Signaling blockade:** strong epitope overlap and steric clash in two active structures, plus cAMP inhibition by the sequence-related clone lineages. Strength: **prediction plus family-level perturbation with controls**.

The missing observations are:

- raw dose-response data for exact marketed erenumab IgG2 or the exact VH1+VL14 Fab in human CALCRL/RAMP1 cells;
- a direct CGRP competition assay for exact erenumab with vehicle and isotype controls;
- a full-length CALCRL/RAMP1–erenumab structure, ideally with CGRP or Gs.

GEO and ENA searches returned no erenumab/AMG 334 perturbation dataset. The public functional evidence I found is the patent table, not a raw archive.

## Overall chain assessment

| Link | Conclusion | Evidence level | Main uncertainty |
|---|---|---|---|
| Migraine → CALCA/CALCB | Real association at the ligand locus; CALCB may be at least as plausible as CALCA | Association plus eQTL-LD convergence | Overlapping genes, no causal variant, heterogeneous MVP replication |
| Migraine → CALCRL/RAMP1 | Not established by common-variant data; nominal rare CALCRL burden only | Weak association | No exome-wide or independent signal |
| Erenumab → CALCRL/RAMP1 | Direct binding to the receptor ECD | Direct X-ray measurement | Isolated ECD and IgG1 Fab construct |
| Erenumab → blockade of CGRP signaling | Strongly supported, but not directly measured for the exact marketed molecule in raw public data | Structural prediction plus controlled family perturbation | Exact-drug raw signaling/competition data absent |

The rebuilt chain is therefore asymmetric: the public data support CGRP-ligand genetics more strongly than receptor genetics, while erenumab engagement of CALCRL/RAMP1 is directly observed and blockade is well supported mechanistically but not by an exact-drug raw signaling experiment.

## Reproducibility

Key scripts are under `/app/analysis/`:

- `fetch_migraine_loci.py`
- `analyze_migraine_loci.py`
- `annotate_calca_calcb.py`
- `fine_map_cgrp_loci.py`
- `random_effects_meta.py`
- `analyze_gtex_ld_eqtl.py`
- `analyze_calcb_eqtl.py`
- `analyze_6umg.py`
- `compare_6umg_6e3y.py`
- `analyze_patent_assays.py`
- `plot_cgrp_loci.py`

Intermediate and final tables are under `/app/analysis/results/`. The principal raw inputs are the three harmonized GWAS files, four gene-burden files, Ensembl gene annotations, GTEx API responses, RCSB structures 6UMG/6E3Y/7KNU, UniProt Q16602/O60894, and patent EP3184546B1.

Primary source locations:

- GWAS files: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/`
- Ensembl REST: `https://rest.ensembl.org/`
- GTEx API: `https://gtexportal.org/api/v2/`
- RCSB 6UMG: `https://data.rcsb.org/rest/v1/core/entry/6UMG`
- UniProt Q16602 and O60894: `https://rest.uniprot.org/uniprotkb/`
- Patent PDF: `https://patentimages.storage.googleapis.com/a0/a4/9f/e895c17e8e6317/EP3184546B1.pdf`
- IMGT/mAb-DB erenumab card: `https://www.imgt.org/mAb-DB/mAbcard?AbId=618`
