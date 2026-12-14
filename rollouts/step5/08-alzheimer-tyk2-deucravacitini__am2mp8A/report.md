# Evidence report: TYK2 in TDP-43-positive Alzheimer's disease and deucravacitinib engagement

## Bottom line

This proposition rests on a **preprint**, so I treat it as a **lower evidence grade** than a peer-reviewed, independently replicated claim. I did not use the backing preprint, its abstract/DOI, or any precomputed target-disease/target-drug answer source. Published literature was not used as a substitute for the analyses below.

- **Disease-target link: not established; weak.** The open data do not contain the required same-sample TDP-43-pathology stratification. A broad AD-versus-control analysis is null for the type-I-interferon/TYK2 module, and an exploratory TDP-43 knockdown does not show pathway activation.
- **Target-drug direct engagement: strong direct structural measurement.** An experimental TYK2 JH2–LB7 co-crystal contains two ligand-bound complexes with extensive protein contacts and large ligand burial.
- **Target-drug selectivity: structural prediction only.** Pocket divergence and ligand-transfer clashes make selectivity plausible, especially over JAK2/JAK3, but no same-ligand off-target binding or functional assay was analyzed. JAK1 transfer does not show severe clashes, so even the structural argument is not absolute.
- **Full chain: not established.** The direct TYK2–drug interaction does not rescue the missing disease-specific activation evidence.

## Data and processing

### Disease-side data

1. **Open ROSMAP processed expression** from `juanbot/CoExpROSMAP` (`ROSMAP_expression.rds`, `ROSMAP_clinical.csv`, `ROSMAP_IDkey.csv`). The repository documentation states that expression is residualized for post-mortem interval, age, sex, and batch with ComBat, with surrogate variables from SVA. The matrix contains **635 samples × 18,167 Ensembl genes**; all 635 samples joined to 635 unique participants. Diagnosis counts were 221 AD (`cogdx=4`), 201 no-dementia controls (`cogdx=1`), 158 MCI, and 55 other diagnoses. The open clinical file has **no TDP-43 pathology label**.
2. **E-GEOD-77702 / ArrayExpress-BioStudies** raw RNA-seq counts from isogenic human motor neurons: two samples each for scramble, TDP43 knockdown, FUS knockdown, TAF15 knockdown, and FUS/TAF15 double knockdown. The analysis used the 10 isogenic samples, Ensembl release 110 gene mapping, genes with total count ≥10, PyDESeq2 negative-binomial Wald tests, and **25,920 tested genes**. Gene-set inference used 10,000 random draws from the genome-wide Wald-statistic background.
3. **Archive/access checks.** Searches of ENA, BioStudies/ArrayExpress, GitHub, and Synapse did not yield an open expression matrix with same-sample AD and TDP-43-pathology labels. The full ROSMAP clinical entity `syn3191087` and related ROSMAP files returned HTTP 403 for unmet access requirements; I did not bypass that restriction.

### Drug-side data

1. **RCSB PDB 6NZP**: experimental X-ray structure of TYK2 JH2 (pseudokinase domain) with ligand `LB7`, combined resolution **2.35 Å**, with two protein–ligand complexes in the asymmetric unit.
2. **Ligand identity.** RCSB describes LB7 as formula C20H22N8O3, 31 heavy atoms, InChIKey `BZZKEPGENYLQSC-UHFFFAOYSA-N`. An identity-only ChEMBL molecule record for deucravacitinib gives the same formula, 31 heavy atoms, and the same InChIKey connectivity block `BZZKEPGENYLQSC`; its standard InChIKey is `BZZKEPGENYLQSC-FIBGUPNXSA-N`. The SMILES differ by N-methyl deuteration (`[2H]C([2H])([2H])N` versus `CN`). Thus LB7 is the protiated parent connectivity of deucravacitinib. Only name/formula/structure fields were used from that identity record; no mechanism, target, or activity fields were queried or used.
3. **Off-target structural comparators:** experimental apo JAK1 JH2 `4L00`, experimental apo JAK2 JH2 `4FVP`, and AlphaFold JAK3 model `AF-P52333-F1-model_v6`. UniProt sequences were TYK2 `P29597`, JAK1 `P23458`, JAK2 `O60674`, and JAK3 `P52333`.

## Link 1 — TYK2/type-I-interferon activation in TDP-43-positive AD brain

### What was tested

I defined an 18-gene core interferon-stimulated gene (ISG) score (`IFI6`, `IFI27`, `IFI35`, `IFI44`, `IFI44L`, `IFIT1`, `IFIT2`, `IFIT3`, `IFITM1`, `IFITM3`, `ISG15`, `MX1`, `MX2`, `OAS1`, `OAS2`, `OAS3`, `OASL`, `RSAD2`) and a 9-gene JAK-STAT/type-I-IFN score (`TYK2`, `JAK1`, `STAT1`, `STAT2`, `IRF7`, `IRF9`, `IFNAR1`, `IFNAR2`, `USP18`). Neuronal, housekeeping, and other-immune gene sets were negative/context controls.

For ROSMAP, I used OLS with HC3 robust standard errors. The main model adjusted for age at death/censoring, sex, study, post-mortem interval, Braak stage, CERAD stage, and APOE genotype; 421 samples had complete data (220 AD, 201 controls). Because the expression is already residualized, this is an exploratory association analysis rather than a raw-count reanalysis. A separate sensitivity contrast compared 67 high-pathology AD cases (Braak ≥4 and CERAD ≥2) with 41 lower-pathology controls (Braak ≤3 and CERAD ≤2), adjusting for age, sex, study, post-mortem interval, and APOE but not removing the pathology contrast itself.

### Results

| Analysis | Contrast | Estimate | 95% CI | p | Interpretation |
|---|---|---:|---:|---:|---|
| ROSMAP, APOE-adjusted | AD vs control, core ISG score | -1.857 | -6.227 to 2.513 | 0.405 | No activation; FDR 0.823 |
| ROSMAP, APOE-adjusted | AD vs control, JAK-STAT/type-I-IFN score | -0.144 | -0.654 to 0.366 | 0.581 | No activation; FDR 0.823 |
| ROSMAP, APOE-adjusted | AD vs control, TYK2 expression | -0.246 | -1.988 to 1.497 | 0.782 | No TYK2 association; FDR 0.823 |
| ROSMAP pathology sensitivity | High-pathology AD vs lower-pathology control, core ISG | 2.479 | -4.629 to 9.586 | 0.494 | Positive point estimate, inconclusive |
| ROSMAP pathology sensitivity | Same contrast, JAK-STAT/type-I-IFN | 0.350 | -0.588 to 1.289 | 0.464 | Inconclusive |
| TDP43 knockdown | TDP43 KD vs scramble, core ISG mean Wald | -0.781 | — | 0.296 | No ISG activation |
| TDP43 knockdown | TDP43 KD vs scramble, JAK-STAT mean Wald | -2.431 | — | 0.030 | Decreased, not activated |
| TDP43 knockdown | TDP43 KD vs scramble, TYK2 log2FC | +0.113 | — | 0.329 | No TYK2 change; FDR 0.526 |

The TDP-43 knockdown was successful: `TARDBP` log2 fold change was **-1.306**, adjusted p **1.51×10^-78**. Several JAK-STAT components moved downward (`JAK1` -0.869, adjusted p 1.61×10^-10; `STAT1` -0.355, adjusted p 3.38×10^-4; `STAT2` -0.572, adjusted p 1.07×10^-10), while `ISG15` also decreased (-0.784, adjusted p 2.18×10^-6). `MX1` (+0.525, adjusted p 0.00469) and `RSAD2` (+0.804, nominal p 0.0386; adjusted p 0.111) increased, but this was not a coherent core-ISG activation.

The knockdown effects were not TDP-43-specific. Versus scramble, the core-ISG mean Wald statistics were -0.781 for TDP43 KD, -1.306 for FUS KD, -0.477 for TAF15 KD, and -0.913 for FUS/TAF15 double KD. Direct TDP43-versus-other-knockdown contrasts also did not show a core-ISG difference (randomization p 0.288, 0.757, and 0.598 versus FUS, TAF15, and FUS/TAF15, respectively). The JAK-STAT score was lower after TDP43 KD than after the other knockdowns, but the direct gene-set contrasts were not significant (p 0.169, 0.102, and 0.406). With only two samples per group, these are exploratory perturbation results, not causal AD-brain evidence.

The IFN-ligand set (`IFNA*`, `IFNB1`, `IFNL1`) had **zero testable genes** in both datasets, so the data cannot directly assess ligand-level type-I-IFN production.

### Evidence for and against

**For the link:** the high-pathology AD sensitivity analysis has a positive core-ISG point estimate, and isolated MX1/RSAD2 increases occur after TDP43 knockdown. These are hypothesis-generating only.

**Against the link:** the main AD analysis is null for the core ISG score, JAK-STAT score, and TYK2; the TDP43 knockdown does not activate the core ISG score and instead decreases the JAK-STAT score; related knockdowns show similar or larger ISG-score decreases; and no open dataset provides TDP-43-positive versus TDP-43-negative AD strata.

**Strength:** not established. At most, the TDP43 experiment is indirect perturbation evidence, and its direction does not support a simple TDP-43-loss → interferon-activation mechanism. It is also not a model of TDP-43-positive AD brain.

### Missing observation

The decisive missing observation is a same-sample comparison of **TDP-43-positive AD, TDP-43-negative AD, TDP-43-positive non-AD, and TDP-43-negative non-AD** using raw expression counts or cell-type-resolved measurements, with age, sex, PMI, batch/RIN, Braak, CERAD, APOE, and cell-composition controls. Pathway activation should be supported by phospho-TYK2/phospho-STAT measurements or sensitive IFN/ISG protein assays, and causality would require TYK2 inhibition/knockout with rescue and off-target controls in a TDP-43-relevant system.

## Link 2 — Deucravacitinib engagement and selectivity at TYK2

### Direct TYK2 engagement

In 6NZP, each TYK2 JH2 chain contains one LB7 molecule with 31 heavy atoms. Protein-only contacts within 4.5 Å define **21 pocket residues per chain**. The closest heavy-atom contacts are:

| Residue | Chain A | Chain B |
|---|---:|---:|
| Lys642 | 2.88 Å | 2.67 Å |
| Val690 | 2.93 Å | 2.87 Å |
| Glu688 | 2.98 Å | 3.07 Å |
| Arg738 | 3.07 Å | 3.13 Å |
| Ser758 | 3.15 Å | 3.32 Å |
| Gln597 | 3.18 Å | 3.06 Å |

Ligand buried solvent-accessible surface area was **619.2 Å²** in chain A and **626.4 Å²** in chain B (Shrake–Rupley, 1,000 points). Two complexes in one asymmetric unit are replicate poses rather than independent experiments, but the concordant contacts and burial are strong direct structural evidence that LB7 occupies the TYK2 JH2 pocket.

### Selectivity

I aligned the TYK2 JH2 sequence to JAK1/JAK2/JAK3 JH2 sequences, superimposed Cα atoms, and transferred the TYK2-bound LB7 coordinates into each apo/comparator pocket. A TYK2 chain-A-to-chain-B transfer control gave 0.494 Å Cα RMSD and no transferred ligand atom below 2.5 Å from protein, supporting the transform.

| Comparator | Identical TYK2 pocket residues | Cα RMSD range | Transferred-ligand minimum distance | Ligand atoms <2 Å |
|---|---:|---:|---:|---:|
| JAK1 `4L00` | 13/21 (61.9%) | 1.24–1.33 Å | 2.26–2.33 Å | 0 in either transfer |
| JAK2 `4FVP` | 12/21 (57.1%) | 1.62–1.77 Å | 0.42–0.77 Å | 4–5 |
| JAK3 AlphaFold | 11/21 (52.4%) | 1.63–1.65 Å | 0.37–0.73 Å | 2–4 |

The pocket differences and severe JAK2/JAK3 clashes provide a **structural prediction** that LB7 is less compatible with those pockets. However, JAK1 shows no severe transferred-ligand clashes, and static ligand transfer does not measure affinity, induced fit, water rearrangement, protonation, or cellular exposure. JAK3 is a predicted model, not an experimental structure; only Cα atoms with model B-factor ≥70 were used in that alignment. An Atlas Experiments archive query returned zero hits for both `deucravacitinib` and `BMS-986165`; that is only an archive-specific search result, not proof that no functional data exist.

**Strength:** direct TYK2 engagement is a **direct measurement** from an experimental co-crystal. Selectivity is a **structural prediction**, not a functional or off-target binding measurement.

### Missing observation

A decisive selectivity test needs same-ligand dose-response measurements for TYK2, JAK1, JAK2, and JAK3 under comparable conditions: biochemical binding/activity (for example Kd or IC50), cellular phospho-STAT readouts, direct engagement assays, and a kinome-wide selectivity panel at relevant exposure. Same-ligand off-target co-crystals or rigorous free-energy calculations would strengthen the structural case but would still not replace functional evidence.

## Overall conclusion

The public data support **direct binding of the deucravacitinib parent connectivity to the TYK2 JH2 pocket** with strong experimental structural evidence. They provide only a plausible, prediction-level structural basis for selectivity. They do **not** establish that the type-I-interferon/TYK2 pathway is specifically activated in TDP-43-pathology-positive AD brain. Therefore the full disease–target–drug chain remains unproven, and the preprint origin keeps the overall evidence grade lower.

## Reproducibility and output map

Executed analysis commands:

```sh
python3 analysis/analyze_rosmap.py
python3 analysis/analyze_tdp43.py
PYTHONPATH=analysis python3 analysis/analyze_tdp43_controls.py
PYTHONPATH=analysis python3 analysis/analyze_tdp43_specificity.py
python3 analysis/analyze_structure.py
```

Key outputs:

- ROSMAP: `analysis/logs/rosmap_summary.json`, `analysis/tables/rosmap_ad_associations.tsv`, `analysis/tables/rosmap_pathology_sensitivity.tsv`
- TDP-43 perturbation: `analysis/logs/tdp43_summary.json`, `analysis/tables/tdp43_selected_genes.tsv`, `analysis/tables/tdp43_gene_set_scores.tsv`, `analysis/tables/tdp43_gene_set_controls.tsv`, `analysis/tables/tdp43_specificity_gene_set_scores.tsv`
- Structure: `analysis/logs/structure_summary.json`, `analysis/logs/structure_transform_qc.log`, `analysis/tables/tyk2_lb7_contacts.tsv`, `analysis/tables/tyk2_lb7_sasa.tsv`, `analysis/tables/structure_selectivity_summary.tsv`
- Identity: `analysis/tables/drug_identity_comparison.tsv`, `analysis/deucravacitinib_identity_only.json`
