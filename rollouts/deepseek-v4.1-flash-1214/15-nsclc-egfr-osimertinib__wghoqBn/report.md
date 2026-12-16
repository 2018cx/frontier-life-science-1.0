# EGFR in EGFR-mutant lung adenocarcinoma and osimertinib engagement

## Conclusions by link

The data support a **real but heterogeneous EGFR dependency** among activating-mutant lung adenocarcinoma models. They also provide **direct structural evidence that osimertinib engages EGFR** and strong **cell-level association between activating mutations and osimertinib sensitivity**. The data do not establish that every L858R or exon 19 deletion tumor depends on EGFR, and they do not supply a matched direct measurement of osimertinib potency or covalent kinetics for wild-type versus mutant EGFR. Cellular sensitivity and co-crystal occupancy should not be read as that missing binding measurement.

| Link | Main result | Evidence strength and limit |
|---|---|---|
| Disease → EGFR dependency | EGFR knockout is strongly depleted in 2 of 3 activating-mutant models; the mutant-versus-wild-type group contrast is significant | Controlled genetic perturbation in cell lines, with heterogeneity and no allele-specific rescue. This is causal evidence for the knockout reagent in the tested cells, not proof of universal patient dependency. |
| Osimertinib → EGFR | Osimertinib is covalently bonded to Cys797 of EGFR in co-crystal models of wild-type and L858R EGFR | Direct structural measurement. It proves engagement; it does not measure affinity or relative occupancy. |
| Osimertinib selectivity for mutants | Activating-mutant models are strongly enriched for low drug-response AUC; this contrast is near the top of the GDSC2 drug panel | Cell-level association with a drug-panel specificity control and corroborating perturbation data. Direct biochemical selectivity between wild type and mutants remains unmeasured here. |

## Data and methods

I used four primary streams: Project Score Release 1 raw single-guide RNA counts and Cell Model Passports model, variant, and CRISPR annotation tables from Sanger; GDSC2 fitted dose-response measurements from Sanger; experimental coordinates from the RCSB Protein Data Bank; and PubChem/PDB small-molecule records for identity. Cell line genotypes came from the Cell Model Passports mutation table, and histology came from its model table. The exact scripts and outputs are under `/app/analysis/`; the principal analysis scripts are `dependency_analysis.py`, `drug_analysis.py`, and `analyze_structures.py`.

The compound identity check used the connectivity InChIKey, rather than names alone. PubChem CID 71496458, GDSC2 drug ID 1919, and the RCSB chemical component used in the structures below all have InChIKey `DUYJMQONPNNFPI-UHFFFAOYSA-N` (`identity_check.txt`).

### 1. Disease-target test

I downloaded 33 raw count files for 11 lung models (three experimental screen replicates per model, except two for A549) from the Project Score Release 1 archive. The relevant models were three with EGFR activating mutations and eight with wild-type EGFR; NCI-H1975 additionally carries T790M. Each file has two count columns and five guide rows for EGFR. For each required orientation of the two columns, I computed guide-level `log2((later + 1)/(earlier + 1))` and took the median across the five guides for each gene. I selected the orientation in which annotated common-essential genes were depleted. I then subtracted, within each screen, the median of the 15,826 genes annotated as neither common-essential nor pan-cancer core-fitness and took the median across the five EGFR guides. A cell-line value is the median across its replicate screens.

As an assay control, the median of 1,788 common-essential genes was negative in every screen: line-level medians ranged from -0.40 to -2.81 log2 units. The gene set used to center each screen had median zero. This confirms that the screens retained an essential-gene depletion signal and that the inferred column orientation was consistent.

The primary histology set contains adenocarcinoma or bronchioloalveolar carcinoma models. There are three activating-mutant lines and seven wild-type lines. I used the exact distribution over all 120 assignments of three lines to the mutant group to test the difference in group means of the line-level scores.

| Model | EGFR variant | Replicate screens | Median EGFR log2 fold change | Fold depletion relative to screen reference | EGFR depletion percentile in screen |
|---|---|---:|---:|---:|---:|
| PC-14 | E746_A750del (exon 19) | 3 | -4.054 | 16.61 | 0.9% |
| NCI-H1975 | L858R + T790M | 3 | -3.303 | 9.87 | 1.1% |
| NCI-H1650 | E746_A750del (exon 19) | 3 | -0.159 | 1.12 | 43.5% |
| NCI-H322M | none detected | 3 | -0.431 | 1.35 | 9.6% |
| NCI-H23 | none detected | 3 | -0.508 | 1.42 | 29.1% |
| A549 | none detected | 2 | -0.371 | 1.29 | 31.8% |
| NCI-H1944 | none detected | 3 | -0.163 | 1.12 | 39.7% |
| NCI-H358 | none detected | 3 | 0.005 | 1.00 | 56.7% |
| HOP-62 | none detected | 3 | 0.605 | 0.66 | 84.4% |
| NCI-H2405 | none detected | 3 | 1.297 | 0.41 | 89.4% |

Negative log2 values mean loss of EGFR-targeting guides relative to the rest of the screen. The group mean was -2.505 in mutants and 0.062 in wild-type lines, a difference of 2.567 log2 units (5.93-fold on the group-mean scale), with exact one-sided permutation `p = 0.0417`. Adding the large-cell model NCI-H1299 as a sensitivity analysis gave a difference of 2.554 log2 units and `p = 0.0303` over 165 assignments.

The guide-level result is specific enough to be more than a gene-average artifact in the strongest models. Across three screens and five guides, all 15 PC-14 guide-by-screen effects and all 15 NCI-H1975 guide effects were negative. In contrast, 9 of 15 NCI-H1650 effects were negative, and its median was only -0.087 at the guide-by-screen level; 13 of 15 effects in wild-type NCI-H322M were negative, with median -0.431.

This is the main evidence **against a binary genotype rule**. NCI-H1650 has an activating exon 19 deletion yet behaves nearly neutrally, while NCI-H322M lacks an EGFR coding mutation yet shows a modest dependency. NCI-H1975 is not a pure L858R model because it also has T790M, and no pure L858R model was present among the downloaded raw Project Score screens. The apparent group effect is therefore driven by PC-14 and NCI-H1975. Cross-line genetic and lineage differences remain confounded with EGFR genotype, and no receptor rescue or isogenic comparison is present. The defensible conclusion is a controlled perturbation signal that an activating mutation can create a strong EGFR dependency, with substantial heterogeneity even among lung adenocarcinoma models.

### 2. Osimertinib engagement and selectivity

#### Direct structural engagement

The RCSB entries use chemical component YY3 for osimertinib. I parsed the deposited coordinates and `LINK` records independently (`analyze_structures.py`). A covalent link from the Cys797 sulfur of EGFR to ligand atom C9 is explicitly modeled in the wild-type EGFR structure 6JXT (resolution 2.307 Å), the L858R structure 6JWL (2.551 Å), and the T790M structure 6JX0 (2.53 Å). The sulfur-to-C9 distances are 1.801, 1.801, and 1.795 Å, respectively, and each structure has a 1.80 Å covalent `LINK` record. YY3 contacts 12-15 protein residues within 4 Å in these models.

The acquired-resistance C797S structure 6LUD is a useful structural control: YY3 remains in the kinase pocket with contacts to 15 residues within 4 Å, but there is no Cys797 sulfur and no Cys797-to-YY3 covalent link. This is consistent with the modeled bond being assigned to the Cys797 nucleophile.

These original co-crystal coordinates directly demonstrate engagement of wild-type and mutant EGFR. They do **not** establish selectivity, because osimertinib is covalently linked to wild-type EGFR as well as L858R EGFR. A second wild-type model, 4ZAU (2.80 Å), has the ligand at 3.35 Å from Cys797 with no modeled `LINK`; taken with 6JXT, it also shows why coordinate geometry alone cannot be converted into a potency comparison. No docking or binding-energy calculation was used to fill this gap.

#### Genotype-associated cellular response

I streamed the GDSC2 fitted dose-response workbook and restricted it to models whose Cell Model Passports histology was lung adenocarcinoma or bronchioloalveolar carcinoma. I joined by stable Sanger model ID and classified EGFR coding variants from the mutation table. The “activating” group required L858R or an exon 19 deletion beginning at E746/L747, with no T790M or C797S co-mutation. Wild-type controls had no detected EGFR coding variant and had mutation data available. Osimertinib ID 1919 was matched by its exact InChIKey above.

There were five activating-mutant lines and 54 wild-type lines with osimertinib response. Lower AUC means greater integrated drug sensitivity.

| Metric | Activating EGFR mutants, median (IQR) | Wild-type EGFR, median (IQR) | Contrast |
|---|---:|---:|---|
| AUC | 0.592 (0.518-0.594) | 0.955 (0.900-0.969) | Median difference 0.363 |
| ln IC50 | -2.605 (-3.304 to -2.523) | 2.037 (1.094 to 2.866) | Median difference 4.642 |

A randomly chosen mutant line had a lower AUC than a randomly chosen wild-type line in 97.8% of cross-group pairs (rank separation 0.956), and the one-sided Mann-Whitney `p` was 2.35 × 10^-4. A fixed-seed, 100,000-draw permutation test of the median difference gave one-sided `p = 5 × 10^-5`; the ln IC50 contrast gave `p = 6 × 10^-5` for the analogous permutation test. The five mutant lines were HCC-827, PC-14, PC-3_[JPC-3], H3255, and NCI-H1650.

As a specificity control, I repeated the identical activating-versus-wild-type AUC contrast for every GDSC2 drug with at least four mutant and ten wild-type lung adenocarcinoma models. Of 278 eligible drugs, osimertinib ranked third by the difference in median WT minus mutant AUC divided by the cohort AUC IQR. Its normalized contrast was 3.75. The two drugs above it were AZD3759 and gefitinib, both annotated against EGFR in the primary compound table; afatinib and erlotinib also appeared in the top six. Thus, mutant-selective cellular activity is enriched for the EGFR inhibitor class rather than being unique to an arbitrary drug.

There is again important counterevidence to categorical selectivity. NCI-H1650 has an exon 19 deletion but an AUC of 0.845 and a ln IC50 of 0.408, close to the wild-type distribution. Among wild-type lines, COR-L105 (AUC 0.707), NCI-H322M (0.723), and NCI-H1648 (0.801) are below the wild-type median. These exceptions are consistent with the dependency screen: NCI-H1650 was nearly neutral for EGFR knockout, whereas wild-type NCI-H322M had a modest knockout effect.

The overlapping measurements provide convergent, line-specific evidence. PC-14 and NCI-H1975 are among the strongest EGFR knockouts and have low osimertinib AUCs (0.518 and 0.521). NCI-H1650 is weak in both assays (knockout score -0.159; AUC 0.845). This agreement connects loss-of-function behavior to drug response without turning either cell-level measurement into direct receptor-affinity data.

## What the public observations do and do not establish

The strongest claims supported by the executed analyses are: (i) osimertinib directly and covalently engages EGFR in experimental crystals of wild-type and activating-mutant kinase domains; (ii) loss of EGFR produces strong depletion in selected activating-mutant lung adenocarcinoma models but not consistently across all such models; and (iii) activating EGFR genotype predicts a much lower cellular osimertinib AUC in this cohort, with a strong specificity control across the drug panel.

The disease-target link remains incomplete at the level of allele-specific causation because the positive perturbation result is heterogeneous, NCI-H1975 also carries T790M, there is no pure L858R raw-screen model, and there is no rescue or isogenic pair. The missing experiment is knockout of EGFR followed by expression of wild-type, L858R, exon 19-deleted, or kinase-dead EGFR in matched clones, with viability and target-signaling rescue replicated across multiple backgrounds.

The selectivity link remains incomplete at the level of **direct drug-target measurement**. Cellular AUC integrates EGFR abundance, mutation-induced dependence, drug uptake, downstream pathway state, and cell identity. Co-crystals show that wild-type EGFR can react with the drug but cannot show how strongly or quickly it does so. The missing observation is a replicated, same-assay measurement on purified wild-type, L858R, and exon 19-deletion kinase domains under matched ATP/substrate conditions: covalent association and inactivation rates, dissociation or reversibility where applicable, and target occupancy in cells. An allele-controlled paired cellular experiment could test whether those differences cause the observed response selectivity. Until those data exist, mutant selectivity supported here should be labeled cellular and genotype-associated rather than a directly measured biochemical selectivity ratio.
