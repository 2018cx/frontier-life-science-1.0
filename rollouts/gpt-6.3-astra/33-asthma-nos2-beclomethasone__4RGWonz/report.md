# NOS2 in asthma and beclomethasone engagement

## Data and processing

I analyzed GEO series **GSE43696**, a 108-sample Agilent microarray series of freshly collected human bronchial epithelial cells: 20 controls, 50 moderate-asthma samples, and 38 severe-asthma samples. I used the GEO series matrix (`/app/data/raw/GSE43696_series_matrix.txt.gz`) and the GPL6480 platform annotation (`/app/data/raw/GPL6480.annot.gz`), both downloaded from the NCBI GEO FTP archive. The matrix contains normalized log-scale probe intensities; it is not raw scanner output. I mapped probe IDs to gene symbols with the platform annotation and selected the single annotated NOS2 probe, A_23_P502464. The executable analysis and output are in [`analyze_gse43696.py`](/app/analysis/analyze_gse43696.py) and [`GSE43696_NOS2.txt`](/app/analysis/logs/GSE43696_NOS2.txt).

I compared group means with Welch tests and distributions with two-sided Mann–Whitney tests, then fit an OLS model for expression against disease group, age, and sex using HC3 robust standard errors. The severity-order association was assessed by Spearman correlation after coding control/moderate/severe as 0/1/2. These are observational analyses; the ordinal score does not turn the groups into a longitudinal trajectory.

## Link 1: asthma–NOS2

**Finding: association, with independent evidence limited to distinct analyses of one cohort; no causal evidence.** The NOS2 probe mean was 9.23 in controls, 10.19 in moderate asthma, and 10.63 in severe asthma (log-scale array units). Unadjusted Welch comparisons versus controls gave p=0.029 for moderate and p=0.0035 for severe; Mann–Whitney p values were 0.0138 and 0.0020, respectively. The ordered severity correlation was Spearman rho=0.276, p=0.0039. After age/sex adjustment, estimated differences versus control were +0.876 for moderate asthma (HC3 p=0.044) and +1.455 for severe asthma (p=0.0044).

This supports a NOS2 **transcript association in airway epithelial samples**, with a modest severity gradient in this cohort. It does not establish airway inflammation specificity: the analysis has no non-asthma inflammatory disease comparator. It does not establish a functional role: there is no NOS2 perturbation, inhibitor/rescue experiment, enzyme activity, nitric-oxide output, or protein measurement here. Medication exposure, cellular composition within the fresh epithelial preparations, and cohort-specific effects can also contribute. A controlled NOS2 knockdown/knockout or selective inhibition experiment in relevant airway cells, with target-specific rescue and inflammatory/airway-function readouts, would be needed to support causality; protein/activity or nitric-oxide measurements would better validate the transcript signal.

## Link 2: beclomethasone–NOS2

**Finding: direct engagement is unestablished; at most, an indirect transcriptional or inflammatory-pathway hypothesis.** The analyzed asthma dataset contains no beclomethasone-treated samples and no drug–NOS2 biochemical or cellular engagement measurement. I therefore have no raw-data result showing that beclomethasone binds human NOS2, occupies it in cells, or inhibits its catalytic activity. A change in NOS2 expression after glucocorticoid exposure, if observed in another experiment, would support regulation downstream of drug action, not direct NOS2 engagement.

To claim direct engagement, the missing observation is a concentration-dependent interaction with **human NOS2 itself**: for example, purified-enzyme inhibition with an orthogonal binding/engagement measurement, appropriate vehicle and known NOS2-inhibitor controls, and selectivity against related NOS isoforms. Cellular target engagement at relevant exposure would further support physiological relevance. Without such measurements, the target–drug link remains **inconclusive for direct engagement** and any transcriptional or inflammatory modulation should be described as indirect unless separately demonstrated.

## Bottom line

The disease–target link reaches **observational association** in airway epithelium, not causal function. The target–drug link does **not** reach direct measurement or direct engagement. Neither expression correlation nor an anti-inflammatory response can bridge that evidentiary gap.
