# BUB1 in malignant pleural mesothelioma and BAY-1816032 engagement

**Bottom line.** The public data support two narrower claims: BUB1 is a recurrent dependency in MPM cell lines, and BAY-1816032 binds directly to the human BUB1 kinase domain in a crystallized complex. They do **not** establish the full claimed chain. MPM selectivity relative to normal mesothelial cells was not measured; BUB1 is not MPM-selective relative to other cancers in DepMap; the within-MPM dependency is not convincingly linked to spindle-assembly-checkpoint (SAC) gene dependencies or aneuploidy; and the co-crystal does not provide a solution affinity or functional inhibition measurement. **BAY-1816032 is a preclinical compound**, not an approved or clinically validated therapy.

## Evidence strength by link

| Claim | Strongest evidence obtained | Strength | Conclusion |
|---|---|---|---|
| BUB1 is depended on by MPM cells | DepMap CRISPR gene effects plus raw guide-count reanalysis | **Perturbation with controls** | Supported as a recurrent MPM dependency, but with guide heterogeneity |
| BUB1 is selectively dependent in MPM relative to normal mesothelial cells | MPM-versus-normal mesothelial expression arrays; no matched normal CRISPR screen | **Association only; normal-cell perturbation missing** | Not established |
| BUB1 is MPM-selective relative to other cancers | 21 MPM versus 1,157 non-MPM DepMap models | **Perturbation with controls** | Not supported; BUB1 is broadly essential across cancers |
| MPM dependency is linked to SAC function | SAC expression and cross-gene dependency correlations | **Association/prediction** | Weak; no significant within-MPM SAC dependency correlation after FDR control |
| MPM dependency is linked to aneuploidy | Segment-derived aneuploidy metrics versus BUB1 dependency | **Association analysis** | Not supported within MPM |
| BAY-1816032 binds human BUB1 directly | 2.0 Å BUB1–BAY-1816032 co-crystal, PDB `6F7B` | **Direct measurement** | Strong support for direct binding |
| BAY-1816032 produces interpretable BUB1 inhibition | ATP-pocket occupancy and contacts in the co-crystal | **Structural prediction** | Binding is interpretable as ATP-competitive inhibition, but functional inhibition is not measured |

## Data and processing

### 1. DepMap 24Q4 public CRISPR data

I used the public DepMap 24Q4 release from Figshare (article `27993248`): `Model.csv`, `CRISPRScreenMap.csv`, `ScreenSequenceMap.csv`, `AvanaGuideMap.csv`, `CRISPRGeneEffect.csv`, `AchillesScreenQCReport.csv`, `AchillesCommonEssentialControls.csv`, `AchillesNonessentialControls.csv`, `AvanaRawReadcounts.csv`, `AvanaLogfoldChange.csv`, `OmicsProfiles.csv`, and `OmicsCNSegmentsProfile.csv`.

The gene-effect analysis used Chronos/CERES-style scores as released, restricted to models with metadata and QC-passing screens. I compared MPM with all non-MPM models using a Mann–Whitney test, Cliff's delta, Welch's test, and a 10,000-iteration bootstrap of the median difference. For raw guide analysis I used four BUB1 guides, 16 nonessential-control guides from `ABCG8`, `ACCSL`, `ACTL7A`, and `ADAD1`, and 16 essential-control guides from `AAMP`, `AARS1`, `ABCE1`, and `ACO2`. Raw log2 ratios used a pseudocount of 1 and were normalized per sequencing sample by the median nonessential-control ratio; gene scores were medians across guides and then replicates. This reanalysis was checked against the released `AvanaLogfoldChange.csv` values.

### 2. MPM versus normal mesothelial expression

I used ArrayExpress/BioStudies dataset `E-GEOD-34499`: 20 two-color Agilent arrays, each comparing an MPM cell line with a normal mesothelial reference. The deposited processed value is the normalized log10 Cy5/Cy3 test/reference ratio. I mapped probes with array design `A-AGIL-11`, took the median across probes per gene, and tested each gene against zero using Wilcoxon signed-rank and one-sample t-tests with Benjamini–Hochberg FDR control. I also ranked each gene against the array-wide distribution of median ratios. The normal reference is not a patient-matched normal tissue series, and only one annotated BUB1 probe was available.

As tumor-only convergence, I used TCGA-MESO HiSeqV2 expression from UCSC Xena (87 tumors). This dataset has no matched mesothelial normal comparator and therefore cannot establish normal-cell selectivity.

### 3. Aneuploidy and SAC analyses

From DepMap WES copy-number segments I computed, per model, the length-weighted median segment level as a baseline and then the length-weighted mean absolute deviation from that baseline and the fraction of the genome deviating by more than 0.2 log2 units. I used Spearman and Pearson correlations between these metrics and BUB1 gene effect within MPM and across all models. SAC comparisons used BUB1B, BUB3, MAD1L1, MAD2L1, TTK, AURKA, AURKB, PLK1, CENPE, KIF2C, CDC20, PSRC1, ZWINT, SKA1, and NDC80, with BH correction across the 15 within-MPM correlations.

### 4. BAY-1816032–BUB1 structure

I used RCSB PDB `6F7B`, the human BUB1 construct and ligand `CVQ`, and PDBe's chemical-component record for `CVQ`. The PDB entry identifies the ligand as BAY-1816032. The construct contains a GS tag followed by an exact match to UniProt `O43683` residues 727–1085; the annotated BUB1 kinase domain is residues 787–1085. I measured heavy-atom contacts, polar contacts, ligand and protein B-factors, and superimposed the BAY-bound structure onto ADP-bound BUB1 structures `4QPM` and `5DMZ`. No docking was needed or used.

## Link 1: disease–target

### Evidence for BUB1 dependency in MPM

In DepMap 24Q4, 21 MPM models had BUB1 gene-effect scores. All 21 were below −0.5; the median was **−0.819** (IQR −0.902 to −0.738). The raw guide-level reanalysis covered 20 QC-passing MPM models and gave a median normalized BUB1 log2 fold change of **−0.878**. Nonessential controls were centered near zero, while essential controls were depleted: median log2FC was −2.073 for `AARS1`, −1.445 for `ABCE1`, and −0.950 for `AAMP`. My raw-count normalization agreed closely with the released log-fold values across 81,996 guide–sample measurements (Spearman **0.984**; BUB1-only Spearman **0.980**). This is perturbation evidence with positive and negative controls, not merely expression correlation.

The guide-level result is not uniform. In MPM, the four BUB1 guide median log2FCs were **−0.889, −1.408, −0.190, and −0.845**; the fractions of MPM models with each guide below −1 were **45%, 80%, 5%, and 35%**. No MPM model had all four guides below −1, and 6/20 had none below −1. A Friedman test across the four guides in MPM was significant (p = 2.74×10⁻⁹), indicating guide heterogeneity rather than a technical failure. Thus the gene-level dependency is real enough to analyze, but the raw guide data argue against describing it as uniform across all guides.

### Evidence against MPM selectivity among cancers

BUB1 is broadly essential in DepMap. The 1,157 non-MPM models had a median BUB1 gene effect of **−0.837**, essentially the same as the MPM median of −0.819. The MPM-minus-non-MPM median difference was **+0.018** (bootstrap 95% CI **−0.059 to +0.080**); Mann–Whitney p = **0.883**, Cliff's delta = **0.019**, and Welch p = **0.913**. Moreover, 1,099/1,157 non-MPM models were below −0.5, and 21/30 cancer lineages had a more negative median BUB1 effect than MPM. Raw guide-level comparisons pointed in the same direction but were not significant: MPM median −0.878 versus non-MPM −0.621, Mann–Whitney p = **0.103**. These data do not support MPM-specific dependency relative to other cancers.

### MPM versus normal mesothelial cells: what is and is not shown

In `E-GEOD-34499`, BUB1 expression was higher in MPM than in the normal mesothelial reference on 17/20 arrays. The median normalized log10 ratio was **0.2195**, equivalent to **0.729 log2**, or about **1.66-fold**; Wilcoxon p = **0.000261** and BH FDR = **0.000610**. BUB1 was at the **92.7th percentile** of 18,411 genes, rank 1,341 by median ratio. Other SAC/mitotic genes were also elevated, including CDC20, TTK, PLK1, BUB3, and MAD1L1. TCGA-MESO confirmed BUB1 expression in primary tumors (87/87; median 8.034, IQR 7.137–8.919), but BUB1 was only at the 54.7th percentile of TCGA expression, and TCGA provides no matched normal mesothelium here.

This is an **association**, not a dependency measurement. The critical missing observation is a BUB1 CRISPR/shRNA or drug perturbation in primary normal mesothelial cells or a well-characterized immortalized mesothelial line, with the same guides, plating conditions, viability readout, and nonessential/essential controls as the MPM experiments. Without that comparison, selective dependency relative to normal mesothelial cells cannot be established. Expression upregulation does not substitute for it.

### SAC and aneuploidy linkage

The expression arrays support a broader mitotic/SAC transcriptional program in MPM, but the dependency data do not show a corresponding within-MPM pattern. BUB1 dependency correlated nominally with CENPE (Spearman ρ = **0.494**, p = **0.023**), but this did not survive correction across 15 SAC/mitotic comparisons (BH q = **0.345**). No other SAC comparison was significant after correction.

The aneuploidy analysis was also negative within MPM. BUB1 dependency versus length-weighted absolute deviation from each line's copy-number baseline gave Spearman ρ = **0.101**, p = **0.662**; versus the fraction of the genome deviating by more than 0.2 log2 units, ρ = **0.127**, p = **0.582**. MPM was not more aneuploid than non-MPM by the baseline-deviation metric (medians 0.219 versus 0.232; Mann–Whitney p = **0.195**). Across all models the associations were weak and negative rather than positive. Therefore these public data do not support the proposed aneuploidy link.

A causal SAC mechanism remains untested for the MPM dependency. The missing experiments are BUB1 loss or BAY-1816032 treatment followed by direct SAC readouts—mitotic timing, kinetochore localization, MAD1/MAD2 or BUBR1 signaling, chromosome alignment, anaphase bridges, and micronuclei—plus rescue with wild-type versus kinase-dead BUB1. The latter is essential to distinguish a kinase-dependent effect from a scaffolding or other noncatalytic function.

**Link 1 conclusion:** recurrent BUB1 dependency in MPM is supported at the perturbation level; MPM-versus-normal selectivity and a causal SAC/aneuploidy mechanism are not established. The broad cross-cancer essentiality and absent within-MPM aneuploidy correlation are evidence against the stronger version of the claim.

## Link 2: target–drug

### Direct binding: strong evidence

PDB `6F7B` is a 2.0 Å X-ray structure of the human BUB1 kinase-domain construct in complex with BAY-1816032 (`CVQ`). Refinement statistics are Rwork **0.19831** and Rfree **0.25374**. The ligand has 39 heavy atoms and formula **C27H24F2N6O4** (molecular weight 534.514). Its mean B-factor is 27.2, compared with 41.9 for protein heavy atoms, consistent with an ordered ligand.

The ligand makes **118 heavy-atom contacts within 4 Å** and **8 polar heavy-atom contacts within 3.6 Å**. Notable distances are CVQ O27 to the Met850 backbone oxygen at **2.55 Å**, CVQ N33 to the Tyr869 backbone nitrogen at **2.94 Å**, and CVQ N1 to Lys821 NZ at **3.10 Å**. After sequence-based superposition, 327 Cα pairs to ADP-bound `4QPM` gave an RMSD of **1.243 Å**, and the CVQ and ADP centroids were **5.18 Å** apart; comparison with `5DMZ` gave a centroid separation of **5.51 Å**. Thus BAY-1816032 occupies the same general ATP/ADP pocket and contacts the catalytic lysine region.

This is **direct measurement of a protein–ligand complex**, not docking. It strongly supports direct binding to human BUB1. It does not by itself measure solution affinity, residence time, or inhibition of catalysis.

### Functional inhibition: interpretable but not measured

The ATP-pocket geometry makes an ATP-competitive mechanism structurally plausible. However, the public structure contains no concentration series, Kd, Ki, IC50, ATP-competition experiment, kinase-dead BUB1 control, cellular target-engagement measurement, or kinome selectivity panel. A co-crystal can establish where a compound binds; it cannot establish that the compound inhibits BUB1 at a stated concentration or that cellular efficacy is on-target.

The missing observation is a purified human BUB1 kinase dose–response with ATP titration, vehicle and inactive-analog controls, an orthogonal assay, and a kinase-dead or otherwise validated BUB1 control. Cellular confirmation would require BUB1 target engagement (for example CETSA or NanoBRET) and a BUB1-dependent SAC phenotype in MPM cells, with genetic rescue. Selectivity over other kinases also remains unknown from these data.

**Link 2 conclusion:** direct BAY-1816032 binding to human BUB1 is strongly supported by the co-crystal. Functional, quantitative, and selective inhibition remains a structural prediction rather than a measured result.

## Overall conclusion

The evidence supports **BUB1 dependence in MPM** and **direct BAY-1816032 binding to BUB1**, but not the full chain as stated. The weakest points are the absence of a matched normal-mesothelial dependency measurement, the lack of MPM selectivity relative to other cancers, the unsupported SAC/aneuploidy causal link, and the absence of functional BAY-1816032 inhibition measurements. The appropriate current classification is: disease–target **partial/weak for selectivity and mechanism**; target–drug **strong for direct binding, weak for functional inhibition**.

## Reproducibility

Commands used for the principal analyses:

```sh
python3 /app/analysis/scripts/analyze_depmap.py
python3 /app/analysis/scripts/analyze_raw_guides.py
python3 /app/analysis/scripts/analyze_released_lfc.py
python3 /app/analysis/scripts/analyze_aneuploidy.py
python3 /app/analysis/scripts/analyze_mesothelial_array.py
python3 /app/analysis/scripts/rank_mesothelial_expression.py
python3 /app/analysis/scripts/analyze_tcga_expression.py
python3 /app/analysis/scripts/analyze_bub1_structure.py
python3 /app/analysis/scripts/analyze_target_drug_identity.py
```

Key machine-readable outputs are in `/app/analysis/results/`, including `depmap_gene_effect_summary.json`, `raw_guide_summary.json`, `released_lfc_summary.json`, `aneuploidy_summary.json`, `mesothelial_array_summary.json`, `mesothelial_array_ranks_summary.json`, `tcga_meso_expression_summary.json`, `bay_bub1_structure_summary.json`, and `target_drug_evidence.json`. Raw-data extraction provenance and SHA-256 hashes are in `selected_guide_extraction_provenance.json`.

## Primary-source locators

- DepMap 24Q4 Public: `https://api.figshare.com/v2/articles/27993248` (file URLs and sizes are preserved in `/app/data/depmap_24q4_files.json`).
- MPM/normal mesothelial arrays: `https://www.ebi.ac.uk/biostudies/api/v1/studies/E-GEOD-34499`; array annotation `A-AGIL-11`.
- TCGA-MESO HiSeqV2: `https://tcga.xenahubs.net/download/TCGA.MESO.sampleMap/HiSeqV2.gz`.
- Human BUB1: `https://rest.uniprot.org/uniprotkb/O43683.json`.
- BAY-1816032–BUB1 co-crystal: `https://files.rcsb.org/download/6F7B.cif`; ligand component `https://www.ebi.ac.uk/pdbe/api/pdb/compound/summary/CVQ`.
- ADP-bound BUB1 controls: `https://files.rcsb.org/download/4QPM.pdb` and `https://files.rcsb.org/download/5DMZ.pdb`.
