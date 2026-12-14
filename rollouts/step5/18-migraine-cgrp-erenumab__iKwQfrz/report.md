# CGRP receptor (CALCRL/RAMP1), migraine genetics, and erenumab engagement

## Executive verdict

The chain is **partially established, not fully established at the requested strength**.

- **Disease-target, CALCA/CALCB locus:** strong genetic association with migraine and independent cross-cohort locus convergence. This is an **association** result, not proof that CALCA is the causal gene.
- **Disease-target, CALCRL and RAMP1:** weak/suggestive genetic evidence in the accessible raw data. CALCRL is not genome-wide significant in the largest accessible file, its lead does not replicate in FinnGen, and it does not colocalize with CALCRL eQTLs. RAMP1 has a suggestive exact-variant meta-analysis but no genome-wide signal.
- **Target-drug, binding:** **direct structural measurement**. A public 2.7 Å erenumab Fab–CGRP-receptor ectodomain co-crystal exists (PDB `6UMG`). Thus the premise that no public antibody–receptor co-crystal exists is not correct if an antibody fragment and receptor ectodomain count. No public full-length IgG–full-length membrane-receptor co-crystal was used or found here.
- **Target-drug, CGRP blockade:** strong **structural prediction** of competitive steric occlusion, but not a direct signaling perturbation in the raw data analyzed. The antibody variable domain and CDR loops occupy the CGRP peptide volume after receptor-ectodomain superposition.
- **Episodic specificity:** the accessible raw phenotypes are migraine broadly, migraine without aura, or a triptan-purchase definition. None is a strict episodic-only case definition. The largest accessible result therefore should not be relabeled as episodic-migraine-specific without qualification.

## Data and processing

All source files, hashes, scripts, and logs are retained under `/app/data` and `/app/analysis`.

| Data | Use |
|---|---|
| GWAS Catalog summary file `GCST90000016`, GRCh37, 9,702,760 variants | Primary multi-ancestry UKB/GERA migraine GWAS; 513,266 European-ancestry participants, including 26,052 cases and 487,214 controls |
| FinnGen R12 `G6_MIGRAINE`, `G6_MIGRAINE_NO_AURA`, `MIGRAINE_TRIPTAN` | Independent clinical/medication-defined migraine phenotypes |
| GTEx v8 single-tissue eQTLs and median expression | CALCA/CALCB/CALCRL/RAMP1 regulatory and expression checks |
| 1000 Genomes phase 3 EUR VCFs, 503 samples | LD, clumping, and migraine-lead/eQTL comparisons |
| Ensembl gene/variant annotation and UniProt sequences | Gene windows, variant consequence, receptor identity |
| PDB `6UMG`, `6UMH`, `6UMI`, `6UMJ`, `7KNT`, `7KNU` | Erenumab–receptor complex, free Fab controls, apo and CGRP-bound receptor |

The GWAS Catalog was used only to locate summary-statistics files and study metadata, not for curated association conclusions. No PubMed/Europe PMC article, DOI, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity query, BindingDB, or other precomputed target-mechanism answer was used.

### Quality controls

- The primary GWAS had no missing or invalid p-values and no missing or invalid odds ratios. Genomic-control lambda was `1.15565`, indicating modest inflation rather than a grossly failed scan.
- A TRPM8-region positive control replicated strongly across cohorts, arguing against a generally insensitive pipeline.
- FinnGen reported p-values were checked against Wald p-values computed from `beta/sebeta`.
- Cross-study effects were harmonized to the same effect allele before fixed-effect meta-analysis. Because the UKB/GERA file lacks beta/SE, its log-OR SE was derived from the reported two-sided p-value; those meta-analyses are therefore approximate.
- LD used actual 1000G EUR genotypes, not distance-based proxies.
- Structural SASA and contact calculations excluded waters, ions, ligands, and hydrogens. SASA convergence was tested at 100, 200, and 400 sphere points.

## Link 1: disease-target

### Primary association scan

I scanned fixed ±1 Mb windows around CALCA, CALCRL, RAMP1, and TRPM8 and used the standard genome-wide threshold `p < 5×10⁻⁸`.

| Locus | UKB/GERA lead | p | OR | Genome-wide significant variants in window | Assessment |
|---|---|---:|---:|---:|---|
| CALCA/CALCB | `rs1496162`, chr11:15,003,073, G/A | `7.683×10⁻¹⁰` | `1.0582` | 20 | Strong locus association |
| CALCRL | `rs11893893`, chr2:188,483,097, A/G | `0.006383` | `1.0744` | 0 | Not genome-wide significant |
| RAMP1 | `rs1050785`, chr2:238,232,752, A/C | `0.0003636` | `0.9673` | 0 | Suggestive only |
| TRPM8 positive control | `rs4663983`, chr2:234,815,005, G/A | `3.44×10⁻¹³` | `0.9217` | 64 | Strong positive control |

All 20 CALCA-window genome-wide significant variants with available 1000G LD formed one clump at `r² > 0.2`; all 64 TRPM8-window significant variants likewise formed one clump. This supports a single dominant association signal at each locus rather than many unrelated hits.

### Independent FinnGen convergence

FinnGen R12 provided an independent cohort. The closest raw phenotype to active episodic migraine was `MIGRAINE_TRIPTAN`, defined in the release manifest as migraine with a single triptan purchase and an ICD code if available. It is not a pure episodic-diagnosis phenotype.

| Phenotype | CALCA-region lead | p | OR | CALCRL-region best p | RAMP1-region best p | TRPM8-region lead p |
|---|---|---:|---:|---:|---:|---:|
| `G6_MIGRAINE` | `rs3061019` | `5.940×10⁻⁵` | `1.0965` | `3.791×10⁻⁵` | `2.168×10⁻⁴` | `2.270×10⁻⁵` |
| `G6_MIGRAINE_NO_AURA` | `rs58190907` | `2.196×10⁻⁴` | `16.3099` | `4.599×10⁻⁶` | `1.945×10⁻⁴` | `7.030×10⁻⁵` |
| `MIGRAINE_TRIPTAN` | `rs16924840` | `6.041×10⁻¹³` | `1.1466` | `1.225×10⁻⁴` | `6.692×10⁻⁶` | `2.725×10⁻¹⁷` |

The `MIGRAINE_TRIPTAN` CALCA window contained 128 genome-wide significant variants. The exact UKB/GERA CALCA lead `rs1496162` was also present in FinnGen with the same effect allele: `p=6.859×10⁻⁷`, beta `0.03565`. Fixed-effect meta-analysis gave `p=1.368×10⁻¹⁴`, with no significant heterogeneity (`Cochran Q p=0.0730`). The two cohort lead variants themselves were not in high LD (`r²=0.0181`), so this is **locus-level convergence**, not proof of one shared causal SNP.

The TRPM8 exact-variant meta-analysis gave `p=3.299×10⁻²⁸` with the triptan phenotype and no heterogeneity (`Q p=0.751`), confirming that the cross-cohort machinery recovers a strong migraine signal.

### CALCRL and RAMP1 remain weak

The exact CALCRL UKB/GERA lead `rs11893893` did not replicate in FinnGen:

- `G6_MIGRAINE`: `p=0.8786`, beta `-0.00309`.
- `G6_MIGRAINE_NO_AURA`: `p=0.7493`, beta `-0.01049`.
- `MIGRAINE_TRIPTAN`: `p=0.3160`, beta `-0.01492`.

The UKB/GERA effect was positive (OR `1.0744`), whereas the FinnGen estimates for the same effect allele were slightly negative. Meta-analysis was not significant (`p=0.0538` with no-aura migraine; `p=0.6385` with the triptan phenotype), and the triptan comparison showed heterogeneity (`Q p=0.00414`). The small FinnGen CALCRL-region minima are driven by different, often rare, variants and do not rescue the non-replicated lead.

RAMP1 is also not established genetically. The exact `rs1050785` meta-analysis with no-aura migraine gave `p=2.305×10⁻⁵` and OR below 1 in both cohorts, with no heterogeneity (`Q p=0.955`), but this remains far from genome-wide significance. The nominal FinnGen triptan RAMP1-window minimum (`p=6.692×10⁻⁶`) is a different variant and is not genome-wide significant.

### Causal-gene and colocalization checks

The CALCA-region lead `rs1496162` is annotated as an intronic variant of **CALCB**, not CALCA. The FinnGen triptan lead `rs16924840` is also intronic to CALCB. Therefore the association supports the **CALCA/CALCB locus**, but does not identify CALCA as the causal gene.

GTEx v8 showed:

- No significant CALCA or CALCB eQTL in the tested brain cortex, tibial nerve, whole blood, or aorta windows.
- Strong CALCRL eQTLs in tibial nerve (best `p=5.438×10⁻⁹`), whole blood (`p=2.114×10⁻¹⁰`), and aorta (`p=2.255×10⁻²³`).
- I then tested every unique CALCRL eQTL variant, not only the top-ranked signals. Of 542 unique variants, 542 resolved to GRCh37 and 462 were testable with 1000G EUR genotypes. None had `r²>0.2` with the migraine lead `rs11893893`; the maximum was `r²=0.0128`. Thus the migraine and eQTL signals are not in the same LD set; formal colocalization is unsupported.
- Median CALCRL expression was `14.99 TPM` in tibial nerve and `1.74 TPM` in brain cortex; RAMP1 expression was `60.18 TPM` and `88.62 TPM`, respectively. This supports biological expression of the receptor components but is not genetic causality.

### Episodic-migraine limitation

The raw files analyzed do not provide a strict episodic-only phenotype. `GCST90000016` is migraine in UKB/GERA, and the FinnGen triptan definition can include treated or chronic patients. A larger 102,084-case migraine record was locatable in the GWAS Catalog but had no public full summary-statistics file, and the subtype records also lacked public full files. I did not bypass controlled access.

**Missing observation for a complete disease-target link:** a public raw episodic-only GWAS with explicit case criteria, followed by fine-mapping and colocalization in disease-relevant tissue. For CALCA, the missing observation is evidence that the causal variant regulates CALCA rather than CALCB or another gene. For CALCRL, the missing observation is a replicated, fine-mapped migraine signal in LD with a CALCRL regulatory variant.

## Link 2: target-drug

### Direct binding evidence

PDB `6UMG` is a raw experimental **2.7 Å X-ray structure of erenumab Fab bound to the extracellular domain of the CGRP receptor**. The receptor ectodomain contains CALCRL and RAMP1. Two Fab–receptor copies occur in the asymmetric unit.

Protein-only interface measurements were:

| Metric | Copy 1 | Copy 2 |
|---|---:|---:|
| Atom pairs <4 Å | 244 | 224 |
| Minimum heavy-atom distance | 2.408 Å | 2.550 Å |
| Buried surface area, Fab vs receptor | 1,346.14 Å² | 1,213.93 Å² |
| Buried surface area, Fab vs CALCRL | 1,084.75 Å² | 945.75 Å² |
| Buried surface area, Fab vs RAMP1 | 336.40 Å² | 341.71 Å² |
| Polar atom pairs <3.5 Å | 23 | 21 |

For copy 1, the Fab–receptor BSA was stable at 1,367.83, 1,346.14, and 1,351.48 Å² for 100, 200, and 400 SASA sphere points. The two asymmetric-unit copies are not independent experiments and have a Fab–Fab crystal contact (minimum 2.729 Å; 55 atom pairs <4 Å), so they should be viewed as reproducibility within one crystal rather than two independent bindings.

Controls:

- The bound heavy and light chains match the three free erenumab Fab structures `6UMH`, `6UMI`, and `6UMJ` at 100% sequence identity over aligned residues.
- The CALCRL construct matches UniProt `Q16602` over all 109 native ectodomain residues; the two extra N-terminal `GS` residues are cloning-derived.
- The RAMP1 construct matches UniProt `O60894` at 81/81 aligned residues.
- The antibody-bound CALCRL ectodomain superposes on the apo receptor (`7KNT`) at 2.004 Å RMSD over 89 Cα atoms and on the CGRP-bound receptor (`7KNU`) at 2.083 Å over 89 Cα atoms. The apo and CGRP-bound full receptors superpose at 0.994 Å over 341 Cα atoms.

These observations are **direct measurement of erenumab Fab engagement with the CALCRL/RAMP1 ectodomain**, not docking and not merely sequence similarity.

### Predicted blockade of CGRP

I superposed each antibody-bound receptor ectodomain onto the CGRP-bound receptor and transformed the antibody into the CGRP-bound frame. The resolved CGRP peptide in `7KNU` comprises residues 27–37 and contacts nine receptor residues.

| Steric metric | Copy 1 | Copy 2 |
|---|---:|---:|
| Minimum antibody–CGRP atom distance | 0.285 Å | 0.254 Å |
| Antibody atoms with a CGRP atom <2.5 Å | 76 | 75 |
| Antibody atoms with a CGRP atom <4 Å | 128 | 129 |
| CDR-loop atoms with a CGRP atom <4 Å | 127 | 128 |

The variable-domain-only and CDR-loop-only calculations gave the same severe overlap, so the result is not driven by Fab constant domains. There were **zero shared receptor contact residues** between antibody and CGRP at the 4 Å cutoff. The supported mechanism is therefore **steric occlusion of the peptide-binding volume**, not an identical receptor-contact epitope.

This is a strong **prediction** that erenumab and CGRP cannot bind the receptor simultaneously. It is not a direct measurement of signaling inhibition.

### What remains missing for target-drug

The public raw data analyzed do not provide:

- A dissociation constant or association/dissociation kinetics for full-length erenumab IgG binding the full membrane receptor.
- A cell-based CGRP-stimulated cAMP dose-response for erenumab with receptor-negative, isotype-antibody, unrelated-Fab, and epitope-mutant controls.
- A direct competition assay or ternary complex showing mutually exclusive CGRP and erenumab binding.
- A full-length IgG–full-length receptor structure in a membrane or nanodisc.

Those observations would upgrade “blocks CGRP signaling” from structural prediction to **perturbation with controls/direct functional measurement**. The current evidence should not be promoted to that level.

## Overall strength of the chain

| Claim | Strongest supported level | Strength |
|---|---|---|
| Migraine association at CALCA/CALCB locus | Association plus independent cross-cohort locus convergence | Strong |
| CALCA is the causal migraine gene | Not established; lead variants are intronic CALCB and no CALCA/CALCB eQTL was found in tested tissues | Weak/incomplete |
| CALCRL causes migraine susceptibility | Not established; no genome-wide signal, no exact-lead replication, no eQTL colocalization | Weak |
| RAMP1 causes migraine susceptibility | Suggestive exact-variant signal only | Weak |
| Erenumab binds CALCRL/RAMP1 ectodomain | Direct experimental co-crystal measurement | Strong for Fab–ectodomain |
| Erenumab blocks CGRP signaling | Structural steric-competition prediction; no direct functional perturbation analyzed | Moderate/indirect |
| Full chain in episodic migraine | Not fully established from the accessible public raw data | Partial |

The triplet may be biologically correct, but the public evidence rebuilt here does not justify presenting every link as causal or directly measured. The strongest defensible statement is: **migraine genetics implicates the CALCA/CALCB locus and validates the CGRP pathway, while erenumab directly binds the CALCRL/RAMP1 ectodomain and is strongly predicted to prevent CGRP binding; CALCRL-specific episodic-migraine genetics and direct signaling blockade remain the weak links.**

## Reproduction and output index

Run from `/app`:

```sh
python3 analysis/fetch_public_data.py
python3 analysis/analyze_ukb_gera.py
python3 analysis/extract_finn_gen.py
python3 analysis/integrate_genetics.py
python3 analysis/analyze_gtex.py
python3 analysis/analyze_gtex_expression.py
python3 analysis/analyze_ld.py
python3 analysis/test_all_calcrl_eqtl_ld.py
python3 analysis/clump_ukb_loci.py
python3 analysis/analyze_structures.py
python3 analysis/plot_results.py
```

Key outputs:

- `/app/data/download_manifest.json` — source URLs, sizes, and SHA-256 hashes.
- `/app/analysis/ukb_gera/region_summary.tsv` and `/app/analysis/ukb_gera/genomewide_qc.json`.
- `/app/analysis/finn_gen/region_summary.tsv`.
- `/app/analysis/integrated_genetics/exact_variant_replication_and_meta.tsv`.
- `/app/analysis/gtex/eqtl_summary.tsv` and `/app/analysis/gtex/median_expression.tsv`.
- `/app/analysis/ld/pairwise_ld.tsv`.
- `/app/analysis/ld/all_calcrl_eqtl_ld_summary.json` and `/app/analysis/ld/all_calcrl_eqtl_ld_with_rs11893893.tsv`.
- `/app/analysis/ukb_gera/significant_locus_clumps.tsv`.
- `/app/analysis/structures/structure_analysis_summary.json`, `sequence_controls.tsv`, and `antibody_cgrp_steric_overlap.tsv`.
- `/app/analysis/figures/gwas_locus_scans.png` and `/app/analysis/figures/structure_metrics.png`.
- Corresponding `.log` files contain the executed command output for each analysis.
