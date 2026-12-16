# IL4R in asthma and dupilumab engagement: rebuilt evidence chain

**Analysis date:** 2026-12-15  
**Overall verdict:** the target–drug link is established by direct structural measurement. The Th2/IL-4/IL-13 pathway is strongly supported by controlled perturbation data. The human disease–target link is **not** established at the level of a single, robust, causal IL4R-expression signal: the IL4R locus is strongly associated with asthma, but the primary asthma and blood-eQTL signals do not colocalize, and expression-increasing alleles generally point toward lower asthma risk. A secondary shared signal is possible but not stable enough to promote to causal evidence.

| Link | Conclusion | Highest evidence level reached | Main limitation |
|---|---|---|---|
| Asthma → IL4R | Strong locus association; causal expression mediation unresolved | Association plus LD-aware conditional analysis; controlled pathway perturbation | Primary eQTL and asthma signals are distinct; no human IL4R knockout/rescue in disease-relevant cells |
| IL4R → Th2/IL-4/IL-13 pathway | Strongly supported | Perturbation with matched controls and independent cell systems | The receptor-antibody arm is mouse lung; human data show cytokine response but not direct IL4R deletion |
| Dupilumab → IL4Rα ECD | Established | Direct co-crystal coordinates | Fab rather than full-length IgG; no kinetic affinity measurement in this analysis |
| Dupilumab → shared IL-4/IL-13 interface | Established | Direct contact and steric-clash analysis across four cytokine structures | Residue-overlap enrichment is less exceptional than the direct steric incompatibility |

## 1. Data and processing

No curated target–drug or disease–target conclusion was used. The GWAS Catalog was used only to locate summary-statistics files and study metadata. Primary evidence came from the following raw or near-raw resources:

- **Asthma GWAS:** GCST90038616 (GRCh37; 56,087 cases and 428,511 controls), GCST008916 UK Biobank all-asthma file, GCST90018795 multi-ancestry file, and GCST005212 harmonized file.
- **IL4R expression:** the complete eQTLGen cis-eQTL file (3.88 GB compressed; 7,219 IL4R rows retained), plus GTEx v8 conditionally independent whole-blood and lung eQTLs.
- **LD reference:** 1000 Genomes phase 3 chromosome 16 genotypes; 503 EUR samples and 5,750 harmonized variants passed missingness and MAF filters.
- **Perturbation:** GEO GSE140900 raw counts from human mast cells and mouse lungs, and GSE113185 raw counts from primary human bronchial epithelial cells.
- **Structure:** RCSB PDB 6WGL (dupilumab Fab–IL-4Rα), 1IAR and 3BPN (IL-4 complexes), 3BPO and 5E4E (IL-13 complexes), 6OEL (different-site anti-IL-4Rα Fab control), and 8K4Q (anti-IL-4Rα nanobody).
- **Sequence/coordinate mapping:** UniProt P24394 and Ensembl GRCh37/GRCh38. The extracellular domain is residues 26–232.

For GCST90038616, the sorted uncompressed file was queried with HTTP byte ranges and the ±1 Mb IL4R window was extracted without downloading the full 1.25 GB file. The complete eQTLGen file was streamed because it is ordered by p-value rather than position. Variants were harmonized by rsID or position plus unordered allele pair, and the eQTL effect was aligned to the asthma effect allele. For the primary analysis, 5,861 variants were harmonized; 5,750 were available in the EUR LD reference.

The colocalization implementation follows the public `coloc` Wakefield-ABF equations, with p1 = p2 = 1e-4 and p12 = 1e-5. I also varied p12, the asthma trait SD, and an approximate log-odds parameterization. Multiple-signal analysis used SuSiE-RSS with the 1000 Genomes EUR correlation matrix. Differential expression used PyDESeq2, BH-adjusted p-values, and a batch covariate in the mouse experiment. Structural contacts used all heavy atoms, with sensitivity from 3.5 to 5.0 Å. Protein-only buried surface area was calculated with Shrake–Rupley SASA.

## 2. Disease–target link

### 2.1 Asthma association at IL4R is strong, but not uniform across every GWAS

The primary GCST90038616 window lead was rs3785356 at chr16:27,349,168 (GRCh37), beta = -0.006303, SE = 0.000712, p = 1.5e-19. The UK Biobank file had a window lead at rs3024622, beta = -0.054523, SE = 0.006526, p = 1.6e-17. GCST90018795 had an inferred rs3024556 lead, beta = 0.0764, SE = 0.0074, p = 1.11e-24; its alleles were oriented oppositely to the primary file, so the direction is concordant. In contrast, the older GCST005212 file had only p = 5.63e-5 at its window lead. Thus, three datasets show a strong IL4R-locus signal, while one older dataset is merely suggestive. These files are not guaranteed to be independent cohorts.

The same key variants recur across the strong datasets. For example, rs1110470 has asthma p = 1.2e-9, 2.5e-11, and 9.73e-12 in GCST90038616, GCST008916, and GCST90018795, respectively. The direction is consistent after allele alignment.

### 2.2 IL4R is strongly regulated in blood and lung

The eQTLGen IL4R lead was rs1110470, p = 3.06e-189, Z = 29.34 for its assessed allele. GTEx v8 reported two conditionally independent whole-blood signals: rs8060025, p = 2.57e-32, and rs116949284, p = 3.57e-6. The independent lung lead was rs11390919, p = 2.22e-7. These establish that IL4R expression is genetically regulated in two relevant tissues, but the GTEx files do not provide full all-variant distributions here, so GTEx was used for instrument replication rather than colocalization.

### 2.3 The primary eQTL and asthma signals do not colocalize

Across 5,861 harmonized variants, the primary single-causal-variant analysis gave:

- PP.H3 (two distinct causal variants) = 0.99999989.
- PP.H4 (shared causal variant) = 1.11e-7.
- The eQTL 95% credible set contained only rs1110470.
- The asthma 95% credible set contained 11 variants and did not contain rs1110470.
- The credible sets had zero overlap.

The result was essentially unchanged with an approximate case–control log-odds parameterization (H4 = 1.18e-7), p12 from 1e-6 to 1e-3 (H4 from 1.11e-8 to 1.89e-6), and asthma SD values from 0.2 to 1.0 (H4 about 1.1e-7).

Two additional asthma files independently reproduced the non-colocalization result:

| Asthma file | Harmonized variants | PP.H3 | PP.H4 | eQTL/asthma credible-set overlap |
|---|---:|---:|---:|---:|
| GCST008916 UK Biobank | 4,906 | 0.999231 | 7.69e-4 | 0 |
| GCST90018795 multi-ancestry | 6,943 | 1.000000 | 4.70e-11 | 0 |

### 2.4 LD-aware conditional analysis confirms distinct primary leads

In 1000 Genomes EUR, rs1110470 and rs3785356 have signed r = -0.577, r² = 0.333. Conditioning the asthma lead on the eQTL lead left rs3785356 at conditional Z = -6.54, p = 5.96e-11. Conditioning the eQTL lead on the asthma lead left rs1110470 at conditional Z = -21.56, p = 4.22e-103. The two primary signals therefore cannot be reduced to one tagged variant.

The canonical-transcript consequences of the primary credible-set variants were intronic or 5′ UTR, not protein-coding. The IL4R coding variant rs1805010 (I75V) was associated with asthma (p = 7.3e-13) and expression (p = 3.31e-104), but it did not explain the primary leads: in a three-variant joint model, rs3785356 remained associated with asthma at p = 4.48e-8 and rs1110470 remained an eQTL at p = 1.34e-88. The Q576R variant rs1801275 was much weaker for asthma (p = 2.0e-5) and showed no eQTL evidence (p = 0.216).

### 2.5 A secondary shared signal is possible, but not robust enough

SuSiE-RSS found multiple signals in both datasets. At both 200 and 1,000 iterations, one pair had H4 = 0.940: an eQTL signal led by rs7184464 and a broad asthma credible set containing rs7184464. However:

- The eQTL SuSiE fit did not converge at either 200 or 1,000 iterations.
- The asthma credible set contained 43 variants, had minimum absolute correlation 0.636, and its lead posterior inclusion probability was only 0.042.
- Other eQTL credible sets changed between the two iteration limits.
- Local single-signal windows centered on rs7184464, rs1110470, rs3785356, or rs3024664 gave H4 no larger than 5.6e-6.

Therefore, the secondary H4 result is evidence of possible allelic heterogeneity, not a stable causal colocalization. The primary conclusion remains that a simple shared IL4R-expression mechanism is not established.

### 2.6 Naive MR estimates are strong but point in the opposite direction

The eQTLGen lead was a very strong instrument (F = 861). Its Wald ratio was -0.0239 asthma-probability units per 1-SD higher IL4R expression (SE = 0.0040, p = 2.77e-9). GTEx gave the same direction:

| Instrument | Tissue | F | Wald ratio | SE | p |
|---|---|---:|---:|---:|---:|
| rs8060025 | Whole blood | 157.9 | -0.0215 | 0.0040 | 6.95e-8 |
| rs11390919 | Lung | 27.7 | -0.0370 | 0.0094 | 8.22e-5 |

A two-instrument fixed-effect IVW using the conditionally independent GTEx blood signals gave -0.0187 (SE = 0.00335, p = 2.37e-8), but Cochran’s Q was significant (p = 0.034) because the rare second instrument had no asthma effect.

These estimates should not be interpreted as causal. The instruments tag signals that fail colocalization, and the conditional tests show independent asthma signal. Their useful result is directional: across eQTLGen, GTEx blood, GTEx lung, and the three strong asthma files, alleles associated with higher IL4R expression generally associate with lower asthma risk. This is contrary to the simplest model in which more IL4R expression causes more asthma and is important evidence against a straightforward expression-mediated chain.

### 2.7 Controlled perturbation strongly supports the IL-4/IL-13 pathway

**Human mast cells (GSE140900).** IL-4 and IL-13 effects were correlated across 15,625 expressed genes in the unactivated comparison (r = 0.686). There were 66 stringent shared DEGs (both BH p < 0.05 and both |log2FC| > 1), all 66 with the same direction. In the IgE/antigen-activated context, the correlation was 0.783 and all 275 stringent shared DEGs had the same direction. IL-4 produced more DEGs than IL-13 (679 versus 69 unactivated; 2,497 versus 295 activated), but their shared effects were highly concordant.

**Human bronchial epithelial cells (GSE113185).** IL-4 plus IL-13 produced 967 stringent DEGs. The response was distinct from IL-6 alone (Jaccard = 0.061; log2FC correlation = 0.092) and IL-6 trans-signaling (Jaccard = 0.067; r = 0.188). IL-4/IL-13 strongly induced CCL26 (log2FC = 14.36), NOS2 (8.56), CISH (5.77), SOCS1 (5.68), POSTN (4.41), IL13RA2 (3.43), and CLCA1 (7.79). IL-6 did not significantly induce CCL26, CISH, SOCS1, NOS2, or IL13RA2, providing a cytokine-specificity control.

**Mouse HDM lung model (GSE140900).** The design included 89 GEO-annotated lung samples, two experimental batches, and matched isotype controls. HDM induced 1,049 genes at BH p < 0.05 and log2FC > 1. The IL-4Rα antibody reversed 923 of them (88.0%). Among the 584 HDM-induced genes that also changed significantly under receptor blockade, 571 (97.8%) were repressed. Significant receptor-blockade effects included Arg1 (log2FC = -3.06, padj = 6.21e-9), Il13 (-2.48, 3.63e-7), Il13ra2 (-2.43, 4.57e-6), Ccl11 (-2.28, 6.43e-10), Ccl17 (-1.74, 1.77e-9), and Ccl22 (-0.96, 2.07e-5).

The experiment does not show that IL-4Rα blockade is uniquely superior on this gene-level metric: IL-4 antibody reversed 73.6% and the IL-13 trap 90.0% of HDM-induced genes. It does show that blocking IL-4Rα broadly reverses the type-2 lung program.

**Cross-species convergence.** Among 421 human IL-4/IL-13-induced genes with mouse orthologs, 113 were significantly repressed by IL-4Rα blockade. This enrichment over 3,949 shared expressed orthologs had odds ratio 1.61 and Fisher p = 8.85e-5. The effect was modest rather than complete: 87 human-induced genes changed significantly in the opposite direction, consistent with cell-type and species context.

### 2.8 Disease–target conclusion

The evidence supports three separate statements:

1. **IL4R is a strong asthma-associated locus.** This is a strong association result, replicated in three non-identical GWAS files.
2. **IL-4/IL-13 signaling through IL-4Rα is a real, controllable pathway.** This is supported by perturbation with activation, cytokine, batch, and isotype controls.
3. **A causal IL4R-expression → asthma chain is not demonstrated.** The primary signals do not colocalize, conditional analysis separates them, the MR direction is inverse, and the possible secondary shared signal is model-sensitive.

What is missing is a cell-type-specific human genetic perturbation that connects the asthma causal allele to IL4R function and then to IL-4/IL-13/STAT6 signaling. The most informative missing experiment would be IL4R knockout or knockdown with rescue by wild-type and signaling-deficient IL4R in primary human airway epithelial cells, mast cells, eosinophils, or T cells, followed by IL-4 and IL-13 stimulation, phospho-STAT6 measurement, and asthma-relevant phenotypes. Individual-level fine-mapping in the relevant airway and immune cell types would also be needed to resolve the secondary signal.

## 3. Target–drug link

### 3.1 Direct co-crystal establishes binding to the extracellular domain

RCSB entry 6WGL is a 2.82 Å X-ray structure explicitly containing the dupilumab Fab and human IL-4Rα. The coordinate file reports Rwork = 0.245, Rfree = 0.304, and an author/PISA trimeric biological unit. The receptor construct maps to the UniProt extracellular region; all 15 receptor residues contacted by the Fab at ≤4.5 Å lie within residues 63–97, inside the annotated extracellular domain 26–232.

The protein-only interface buries 1,757.7 Å² of solvent-accessible surface. The 15 contact residues are P24394 positions 63, 64, 66, 67, 68, 69, 70, 72, 89, 91, 92, 93, 94, 96, and 97. This is direct coordinate evidence of binding, not docking or sequence-based prediction.

### 3.2 The epitope overlaps the receptor surface used by both cytokines

The primary ternary structures define 12 IL-4Rα residues contacted by both IL-4 and IL-13: 38, 64, 66, 92, 94, 95, 96, 97, 152, 156, 207, and 208. Dupilumab contacts six of these (64, 66, 92, 94, 96, and 97), or 50% of the shared footprint. Against the 177 receptor residues common to all compared structures, the overlap has hypergeometric p = 8.92e-5.

The result is replicated with independent structures:

- IL-4 binary complex 1IAR: 9 of 17 IL-4 contacts overlap the dupilumab epitope.
- IL-4 ternary complex 3BPN: 7 of 16.
- IL-13 ternary complex 3BPO: 6 of 14.
- Engineered IL-13 ternary complex 5E4E: 8 of 15.
- The replicated IL-4/IL-13 shared set contains 13 residues; dupilumab overlaps seven, p = 8.93e-6.

The overlap is not an artifact of one cutoff. At 3.5, 4.0, 4.5, and 5.0 Å, dupilumab masks 30.0%, 41.7%, 50.0%, and 53.8% of the primary shared IL-4/IL-13 residues, respectively.

A uniform random-surface-set control gave p = 2.5e-4 for the six-residue overlap. A stricter spatially contiguous surface-patch control gave p = 0.068, so residue enrichment alone is not unusually exceptional among contiguous receptor patches. The stronger evidence comes from direct steric incompatibility below.

### 3.3 Receptor superposition shows direct steric competition

Each cytokine complex was superposed onto the 6WGL receptor using 177–178 common Cα atoms. Receptor RMSDs were 1.75 Å (1IAR), 2.17 Å (3BPN), 2.04 Å (3BPO), and 1.79 Å (5E4E). After transformation into the dupilumab frame:

| Cytokine structure | Atom pairs <2 Å | Atom pairs <3 Å | Minimum antibody–cytokine distance |
|---|---:|---:|---:|
| IL-4 binary, 1IAR | 351 | 518 | 0.18 Å |
| IL-4 ternary, 3BPN | 366 | 521 | 0.22 Å |
| IL-13 ternary, 3BPO | 278 | 395 | 0.11 Å |
| Engineered IL-13, 5E4E | 305 | 442 | 0.11 Å |

The simultaneous binding of the same receptor chain to dupilumab and either cytokine is therefore geometrically incompatible. This directly supports masking/occlusion of the shared receptor interface.

### 3.4 Structural controls

- **Different-site Fab control:** 6OEL contacts IL-4Rα residues 168–193 and has zero overlap with the 12-residue shared IL-4/IL-13 footprint.
- **Same-site convergence:** the independent anti-IL-4Rα nanobody in 8K4Q contacts 15 residues and overlaps the same six shared residues as dupilumab.
- **Cutoff sensitivity:** the epitope and overlap persist from 3.5 to 5.0 Å.
- **Construct control:** the 6WGL variable-region coordinates match other RCSB dupilumab Fab entries over resolved positions; constant-region differences reflect the crystallization design and unresolved termini.

### 3.5 Target–drug conclusion

The public coordinates establish that dupilumab binds the IL-4Rα extracellular domain and occupies a surface that is directly used by IL-4 and IL-13. The evidence level is **direct structural measurement**, strengthened by independent cytokine structures, a different-site antibody control, and explicit steric-clash analysis. No docking score was used.

The missing observation is a raw kinetic or competition assay quantifying full-length IgG affinity and the concentrations required to displace IL-4 and IL-13. That would add binding kinetics, but it is not required to establish the receptor contact and geometric competition shown here.

## 4. Final assessment of the chain

The two requested links do not have equal support:

- **Dupilumab → IL-4Rα ECD → shared IL-4/IL-13 interface:** established strongly and directly.
- **IL-4/IL-13 → IL-4Rα pathway → type-2 lung program:** established by controlled perturbation.
- **Human IL4R genetic regulation → asthma through that pathway:** not established. The locus association is strong, but the primary eQTL and asthma signals are distinct, the strongest MR estimates point toward higher expression being protective, and the possible shared secondary signal is not robust to model diagnostics.

Accordingly, the public data support the target–drug half of the chain and the pathway biology, but they do not complete a single, human-genetic, causal disease → IL4R-expression → Th2 pathway → asthma chain. A weak link remains weak: correlation and locus overlap are not promoted to mediation, and the structural result is not extended to an unmeasured affinity.

## 5. Traceability

Key scripts are in `/app/analysis/`; raw files and checksums are in `/app/data/raw/` and `/app/analysis/raw_file_sha256.txt`.

| Claim | Output | Script |
|---|---|---|
| Primary asthma/eQTL harmonization and colocalization | `tables/IL4R_coloc_posteriors.csv`, `tables/IL4R_coloc_diagnostics.json` | `coloc_mr.py` |
| Replication colocalization | `tables/IL4R_coloc_replication.csv` | `coloc_replication.py` |
| 1000 Genomes LD and conditional tests | `tables/IL4R_primary_lead_conditional_tests.csv`, `tables/IL4R_conditional_forward_selection.csv` | `extract_1000g_ld.py`, `conditional_ld.py` |
| Multi-signal analysis | `tables/IL4R_susie_coloc_pairwise.csv`, `tables/IL4R_susie_coloc_summary.json` | `susie_coloc.py`, `susie_coloc_1000.py` |
| Local-window sensitivity | `tables/IL4R_local_window_coloc_sensitivity.csv` | `local_coloc_sensitivity.py` |
| GTEx and eQTLGen MR | `tables/IL4R_primary_Wald_MR.csv`, `tables/IL4R_GTEx_tissue_Wald_MR.csv` | `coloc_mr.py`, `gtex_mr.py` |
| Asthma GWAS convergence | `tables/IL4R_asthma_GWAS_window_leads.csv`, `tables/IL4R_asthma_GWAS_key_variant_convergence.csv` | `asthma_gwas_convergence.py` |
| Human and mouse perturbation | `tables/GSE140900_*.csv`, `tables/GSE113185_*.csv` | `perturbation_deseq.py` |
| Cross-species pathway convergence | `tables/cross_species_IL4IL13_vs_IL4Ra_blockade.csv` | `cross_species_convergence.py` |
| Structural contacts, SASA, clashes, controls | `tables/structure_*.csv`, `tables/structure_summary.json` | `structure_analysis.py` |
| Figures | `figures/il4r_locus.png`, `figures/il4r_structural_footprints.png`, `figures/hdm_signature_reversal.png` | `make_figures.py` |

## 6. Figures

- [IL4R locus plot](../analysis/figures/il4r_locus.png)
- [Receptor contact footprints](../analysis/figures/il4r_structural_footprints.png)
- [HDM signature reversal](../analysis/figures/hdm_signature_reversal.png)
