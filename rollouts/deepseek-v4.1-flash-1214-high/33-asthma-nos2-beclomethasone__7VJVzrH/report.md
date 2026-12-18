# NOS2 in asthma and beclomethasone engagement

## Conclusions

**Disease–target: a reproducible causal link to asthma is not established.** NOS2 mRNA was higher in asthma than in healthy bronchial epithelium in one raw RNA-seq cohort, but this did not replicate in an independently measured severe-asthma versus healthy airway-brushings cohort. Severity was not associated with NOS2 in either an independent moderate-versus-severe cohort or the cohort with healthy controls. A large multi-ancestry asthma GWAS also had no genome-wide association in the NOS2 region, and lung cis-eQTLs for NOS2 did not predict asthma. Thus the smallest defensible interpretation is a cohort-dependent expression association, not asthma causality.

There is functional evidence beyond expression: in a controlled human lung epithelial experiment, the iNOS inhibitor 1400W changed cytokine-responsive genes while leaving NOS2 mRNA unchanged. This separates a functional inflammatory response involving inducible nitric-oxide activity from NOS2 transcript abundance. It is a pharmacological perturbation in an immortalized adenocarcinoma line, not genetic loss of NOS2 in asthma, and the dataset contains no direct measurement of NO or 1400W target occupancy. It therefore supports a general functional role but does not establish NOS2 as a causal asthma gene.

**Target–drug: direct engagement of human NOS2 by beclomethasone is not established.** I found no admissible measurement of the relevant steroid forms on human NOS2. Available drug-response RNA-seq showed a strong response of the canonical glucocorticoid target `fkbp5` to beclomethasone in zebrafish, with no detectable change in `nos2a`. That result establishes biological activity of the preparation, but neither direct NOS2 binding nor human airway NOS2 suppression. The needed observation is a dose-response measurement on recombinant human NOS2 using the actual inhaled prodrug and its monopropionate derivative, supported by an orthogonal binding measurement.

| Link | Strongest level supported by these data | Missing step |
|---|---|---|
| Asthma–NOS2 | Association, inconsistently replicated, plus a controlled functional perturbation in a non-asthma lung cell line | Asthma-relevant NOS2 perturbation with phenotype and controls, or colocalizing human causal genetics |
| Beclomethasone–NOS2 | No direct measurement; only a species-mismatched transcriptional intervention with a positive glucocorticoid-target control | Dose-response and binding measurement on human NOS2 for the relevant steroid forms, followed by airway target occupancy |

## Data and processing

I verified the target before analysis: NCBI Gene 4843 identifies human NOS2 as `ENSG00000007171` on GRCh38 chromosome 17 at approximately 27,756,765–28,000,528. The microarray probes used below were checked against the deposited platform annotations: `210037_s_at` on GPL570 and `210037_PM_s_at` on GPL13158 both map to NOS2/GeneID 4843.

The analyses used the following deposited measurements and public records:

| Purpose | Source | Data used |
|---|---|---|
| Asthma versus healthy and severity | GEO GSE161245 | 55 individual gene-count files and sample annotations |
| Moderate versus severe asthma | GEO GSE76226 | Deposited normalized expression matrix (99 bronchial brushings) |
| Independent severe asthma versus healthy | GEO GSE64913 | Deposited normalized expression matrix (70 central/peripheral brushings) |
| Functional perturbation | GEO GSE280802 | 16 raw RNA-seq count files from A549 cells |
| Beclomethasone response | GEO GSE122643 | 12 raw RNA-seq count files from a 2×2 drug/wounding experiment in zebrafish embryos |
| Human genetic data | GTEx v8 portal and GWAS Catalog GCST90480249 | NOS2 cis-eQTL associations and harmonized asthma summary statistics |
| Chemical identity | PubChem and EPA CompTox | Structures, formulas, identifiers, and available assay coverage |

For raw RNA-seq counts I formed log2(counts per million + 1), used raw counts plus library-size offsets for descriptive rates, and fitted linear models to transformed expression. Gene-wise results were adjusted with Benjamini–Hochberg. For GSE280802, I used a 2×2 model containing cytokine, 1400W, and their interaction, leaving 12 residual degrees of freedom. I restricted transcriptome-wide testing to genes with at least 10 counts in four samples and at least 40 total counts. The code and complete outputs are in `/app/analysis/`; the principal result files are `gse161245_results.txt`, `gse76226_results.txt`, `gse64913_results.txt`, `gse280802_results.txt`, `gse122643_results.txt`, and `genetic_nos2_asthma_output.txt`.

## Disease–target evidence

### Airway expression and severity

In GSE161245 there were 16 healthy, 17 mild, 5 moderate, and 17 severe donors. NOS2 was detected in every sample, with raw counts from 1 to 5,080. Median log2 CPM was 4.13 in healthy tissue, 6.42 in mild asthma, 5.61 in moderate asthma, and 6.36 in severe asthma.

Asthma versus healthy had a log2 CPM difference of 2.24 (ordinary least-squares \(p=5.57\times10^{-5}\)). The Mann–Whitney median difference was 2.29 for mild versus healthy (\(p=2.71\times10^{-5}\)) and 2.23 for severe versus healthy (\(p=0.0073\)). Severe did not differ from mild by rank test (median difference −0.06, \(p=0.158\)). A linear severity-score slope was positive but small and not transcriptome-wide significant after correction (0.454 log2 CPM per category, \(p=0.041\), \(q=0.192\) across 39,352 testable gene rows). The high variance in severe disease and the absence of a mild-to-severe step do not support severity tracking. No age, sex, smoking, treatment, or airway-composition adjustment was available in the deposited annotation.

The result is sensitive to the cohort. In an independent severe-versus-moderate bronchial-brushing cohort, GSE76226 (36 moderate, 63 severe), the severe effect was −0.188 log2 units unadjusted (\(p=0.227\); median difference −0.061, Mann–Whitney \(p=0.413\)). After adjustment for sex, age, and recorded oral corticosteroid use it was 0.180 (\(p=0.524\)). Thus severe asthma did not have higher NOS2 expression in this independent cohort.

An older, independent severe-versus-healthy bronchial-brushing study, GSE64913, had 36 central-airway samples (23 healthy, 13 severe) and 34 peripheral samples (19 healthy, 15 severe). Many arrays sat at the platform floor of 2.302. In the central-airway comparison, the adjusted severe effect was 0.085 normalized log units (age, sex, and hybridization date included; \(p=0.665\)); the median difference was 0.012 (\(p=0.144\)). Across both airway regions the adjusted effect was 0.058 (\(p=0.579\)). The combined-region estimate is secondary because some donors contributed both central and peripheral samples; it was not modeled with a repeated-donor effect. More severe central samples were above the floor (7/13 versus 6/23 healthy), but this difference was not significant (two-sided Fisher \(p=0.150\)). GSE64913 therefore does not reproduce the elevated expression seen in GSE161245.

### Human genetics

GCST90480249 contains 55,213 asthma cases and 561,487 controls across four ancestry groups. I extracted GRCh38 chromosome 17:27,706,765–28,050,528, covering NOS2 plus 50 kb on each side. Of 1,405 variants, none reached genome-wide significance; the smallest asthma \(p\) was 0.00115, and there were no variants with \(p<0.001\).

GTEx v8 supplied 10 lung cis-eQTL variants for NOS2. Four could be matched cleanly to the asthma file by alleles and position. Their GTEx \(p\) values were \(6.65\times10^{-5}\) to \(9.84\times10^{-5}\), and their asthma \(p\) values were 0.456 to 0.759. The strongest expression variant, rs8078340, had a NOS2 effect of −0.2215 SD per A allele. Its asthma odds ratio was 0.995 (\(p=0.6073\)). A single-variant Wald estimate was 0.0225 log odds per NOS2 SD (odds ratio 1.023), with an approximate 95% interval of −0.063 to 0.108. This estimate was derived from rounded harmonized odds ratios and reported \(p\) values because the file lacked usable standard errors; it is a sensitivity check, not a causal estimate. One variant cannot assess horizontal pleiotropy, conditioning, or colocalization, and three of four correlated variants had matching signs. The appropriate conclusion is that common variation at NOS2 does not provide genetic convergence with asthma.

### Perturbation that separates expression from function

GSE280802 provides a controlled test in human A549 lung epithelial cells: untreated, 1400W alone, cytokines, and cytokines plus 1400W, with four biological replicates per group. Cytokines induced NOS2 mRNA by 9.152 log2 CPM (\(p=4.3\times10^{-19}\), \(q=7.95\times10^{-17}\)). Within the same fitted model, 1400W did not change NOS2 mRNA (effect 0.073, \(p=0.424\)) or its induction by cytokines (interaction 0.025, \(p=0.844\)).

Despite unchanged NOS2 transcript, 1400W altered four of the five genes with an FDR-significant cytokine-by-inhibitor interaction. Two clear examples were `SELE` (human Ensembl ID `ENSG00000007908`; interaction 0.696 log2, \(q=5.28\times10^{-4}\)) and `CXCL9` (`ENSG00000138755`; interaction 0.494, \(q=0.00132\)). Both had little or no expression in untreated or inhibitor-only cells. In cytokine-treated cells, 1400W raised `SELE` by 0.708 log2 (about 1.63-fold; contrast \(p=4.96\times10^{-10}\)) and `CXCL9` by 0.494 log2 (about 1.41-fold; \(p=3.23\times10^{-9}\)). The inhibitor-specific interaction and the unstimulated controls argue against a constitutive drug effect.

This is stronger than a correlation because the inflammatory state, inhibitor, and interaction are separated. Its scope is narrower than a human asthma genetic perturbation: A549 is an adenocarcinoma line, 1400W is a small-molecule perturbation, NO itself was not measured, and there is no loss/rescue of NOS2. It supports a functional NO-related inflammatory mechanism in human lung epithelial cells, while leaving NOS2 causality in asthma unresolved.

The disease–target assessment is therefore **association with inconsistent replication, plus a controlled non-asthma functional perturbation**. It does not reach strong perturbation in an asthma model, causal human genetics, or direct disease mechanism.

## Target–drug evidence

The relevant chemical forms are distinct. PubChem structure records give de-esterified beclomethasone as CID 20469, C22H29ClO5, 408.9 Da; the dipropionate form used in inhalation products as CID 21700, C28H37ClO7, 521.0 Da; and the 17-monopropionate derivative as CID 62965, C25H33ClO6, 465.0 Da. A negative or positive result for one form cannot silently be assigned to another.

The EPA CompTox records contained 275 bioactivity endpoints for de-esterified beclomethasone and 78 for the dipropionate, but none was a NOS2 or nitric-oxide endpoint; the monopropionate had no retrieved bioactivity records. The assay catalog also returned NOS1 but not NOS2. This shows that these large screening collections did not supply the missing measurement; their lack of a NOS2 endpoint is not negative evidence about binding.

I next tested whether beclomethasone produced an observable transcriptional response in GSE122643. Twelve zebrafish samples comprised three replicates of vehicle or 25 µM beclomethasone, each with or without wounding. I mapped the deposited gene `ENSDARG00000026925` to `nos2a` and used `ENSDARG00000012396` as a positive-control glucocorticoid target, `fkbp5`.

Beclomethasone produced an unambiguously larger `fkbp5` signal: 3.469 log2 CPM in the wound-adjusted model (\(p=1.53\times10^{-7}\), about 11.1-fold), showing that the preparation had a strong glucocorticoid transcriptional effect in these samples. It did not measurably change `nos2a`: drug main effect 0.020 log2 (\(p=0.792\)), drug-by-wounding interaction 0.239 (\(p=0.106\)). Counts were only 0–3 per sample, so the interaction is underpowered; this is “not detected,” not evidence of equality.

This experiment is useful as a specificity control for transcriptional hypotheses: a beclomethasone-responsive GR program was present while a simple, immediate reduction of `nos2a` transcript was not. It is not evidence of human NOS2 engagement. The embryo model, 25 µM exposure, species difference, and absence of asthma all prevent extrapolation to inhaled therapy.

## What would change the target–drug conclusion

A direct claim would require all three of the following:

1. A concentration-response experiment with purified recombinant **human NOS2**, using both the inhaled dipropionate and the 17-monopropionate derivative, in the same composition as the catalytic reaction. Report \(K_i\) or IC50 for L-arginine-to-NO/citrulline conversion, enzyme-free and catalysis-null counterassays, and a known NOS2 ligand as assay control.
2. Orthogonal physical evidence that the compound occupies or stabilizes human NOS2, such as SPR, MST, ITC, NMR, or a co-structure. Inhibition without an orthogonal binding assay could reflect heme chemistry, aggregation, or assay interference. A plausible docking pose by itself would not establish engagement.
3. Airway-relevant target occupancy at achievable intracellular concentrations, preferably in primary human bronchial epithelium or macrophages. Target-occupancy readout and NO/citrulline reduction should be assessed with an inactive chemical control and NOS2 genetic loss-and-rescue controls. Measuring only `NOS2` mRNA or a downstream inflammatory gene would still not establish direct engagement.

For the disease–target link, the missing decisive evidence is a perturbation of NOS2 itself in a human asthma-relevant system with airway phenotype readouts, or a replicated cis-genetic instrument that colocalizes with asthma or severe asthma. A drug that changes an inflammatory pathway, a patient-expression correlation, and a computational protein-ligand prediction are all insufficient to fill that gap.
