# TNIK in idiopathic pulmonary fibrosis and rentosertib engagement

## Bottom line

The full chain is **not established** by the public raw data analyzed here.

- **Disease-target link: weak and inconsistent.** TNIK is not consistently increased in IPF lung or IPF fibroblasts. One bulk-lung cohort and one severity trend show lower TNIK in IPF/more severe groups, two fibroblast experiments show no mean IPF-control difference, and an independent bulk RNA-seq cohort is null. A small fibroblast cohort has a nominal TNIK correlation with an expression-derived fibrosis score, but this is not a clinical-severity or causal result. Source/tissue procurement is a major confounder in the cohorts with nominally significant diagnosis or severity associations.
- **Target-drug direct-binding link: strong direct experimental evidence.** A raw human TNIK-rentosertib co-crystal contains two full-occupancy ligand poses in the kinase ATP cleft, with extensive protein contacts and a reproducible pose across two chains.
- **ATP-competitive inhibition: structural prediction, not a direct kinetic measurement.** Rentosertib strongly overlaps an independently determined TNIK-ANP (ATP-analog) pose, supporting competition for the nucleotide site. However, no public raw Kd, IC50, Ki, ATP-competition kinetics, binding-site mutant rescue, or cellular target-engagement measurement was obtained.

Thus, direct rentosertib binding to human TNIK is supported, but neither consistent disease association/severity tracking nor experimentally demonstrated ATP-competitive inhibition is established.

## Data and provenance

I used only raw or near-raw public records and did not use the backing publication, its abstract or DOI, PubMed/Europe PMC, drug-target mechanism databases, precomputed mechanism annotations, or other sources that state the conclusion.

| Evidence | Public records used | Local raw data |
|---|---|---|
| Bulk IPF lung expression | ArrayExpress/BioStudies `E-GEOD-53845` | `analysis/raw/E-GEOD-53845.processed.1.zip`, SDRF, Agilent ADF |
| Early/advanced IPF severity expression | `E-GEOD-24206` | processed matrix, SDRF, Affymetrix ADF |
| Primary IPF fibroblasts | `E-GEOD-44723` | processed matrix, SDRF, Affymetrix ADF |
| Fibroblasts on IPF vs control ECM | `E-GEOD-45686` | processed matrix, SDRF, Illumina ADF |
| Independent bulk RNA-seq | `E-GEOD-52463` | raw gene-count files, SDRF, IDF |
| Human TNIK sequence | UniProt `Q9UKE5` | `analysis/raw/uniprot_tnik.tsv` |
| Rentosertib-TNIK complex | PDBe/RCSB `8ZML` | `analysis/raw/8ZML.CIF` |
| Apo TNIK | PDBe/RCSB `8X88` | `analysis/raw/8X88.CIF` |
| TNIK with ATP analog | PDBe/RCSB `7XZR` | `analysis/raw/7XZR.CIF` |

The raw `8ZML` mmCIF itself identifies ligand `A1D8H` as **Rentosertib** (`_chem_comp.name`), formula `C27H30FN7O`. No drug-target mechanism database was used.

## Common expression methods and controls

1. **Probe annotation.** I mapped TNIK and control genes using exact gene symbols and sequence identifiers from Ensembl/UniProt and platform ADFs. Ambiguous descriptive text and version-number substring matches were excluded. The retained TNIK probes are documented in `analysis/results/probe_annotation_audit.json`: one Agilent probe in `E-GEOD-53845`, four Affymetrix probes in `E-GEOD-24206`, three present Affymetrix probes in `E-GEOD-44723`, and one Illumina probe in `E-GEOD-45686`.
2. **Gene-level summarization.** For multiple probes, I used the per-sample median. This avoids selecting a single favorable probe and makes the direction visible across probes.
3. **Moderated models.** Microarray effects were estimated with linear models on the supplied log2-scale matrices and empirical-Bayes moderated variance estimates. Sex was included where available; age was included for the primary-fibroblast and advanced-vs-early sensitivity models. Benjamini-Hochberg FDR was calculated across all measured probes for probe-level tests and across the 16 measured genes for gene-median tests. These are not transcriptome-wide FDR claims.
4. **Fibrosis-score correlations.** The score was the mean of per-cohort z-scores for available COL1A1, COL1A2, COL3A1, FN1, ACTA2, POSTN, and MMP7 measurements. It is an expression-derived fibrosis/ECM score, not a clinical score.
5. **Positive controls.** Fibrosis-associated genes respond in the same datasets: in `E-GEOD-53845`, COL1A1 is +2.112 log2 (p=4.69e-8) and MMP7 is +4.186 log2 (p=8.48e-15); in `E-GEOD-24206`, the healthy-to-advanced trends are +1.252 log2 per severity step for COL1A1 (p=2.30e-4) and +1.781 for MMP7 (p=0.00216). In RNA-seq, MMP7 is +3.671 log2 (p=3.13e-8). These controls argue against a general assay failure to detect fibrosis.

All numerical results below are retained in `analysis/results/expression_effects_all.tsv`, `analysis/results/fibrosis_score_correlations.tsv`, `analysis/results/model_rank_audit.tsv`, and `analysis/results/report_metrics.json`.

## Link 1: TNIK and IPF lung/fibroblast activation

### Cohort results

| Cohort | Design | TNIK result | Interpretation |
|---|---|---|---|
| `E-GEOD-53845` | 40 IPF vs 8 control bulk lungs | IPF-control log2 difference **-0.365**; p=0.00512; probe BH FDR=0.0286; gene BH FDR=0.0102 | Nominally lower in IPF, opposite to a simple upregulation claim; completely source-confounded |
| `E-GEOD-24206` | 6 healthy, 6 early IPF, 5 advanced IPF donors; paired lobes collapsed to donor medians | Healthy→early→advanced trend **-0.207 log2/step**; p=0.00482; gene BH FDR=0.0135 | Nominally lower with severity category, but severity is perfectly confounded with source |
| `E-GEOD-24206` | Advanced vs early IPF only | **-0.158 log2**; p=0.274; gene BH FDR=0.995. Age/sex-adjusted **-0.094**; p=0.625 | No evidence of an advanced-vs-early difference |
| `E-GEOD-44723` | 10 IPF fibroblasts (6 Slow, 4 Rapid) vs 4 normal fibroblasts | IPF-control log2 difference **-0.094**; p=0.673; gene BH FDR=0.842 | No mean TNIK difference |
| `E-GEOD-45686` | 5 IPF and 5 control donors, each on IPF and control ECM; total and polysome RNA | Total RNA IPF-cell difference **-0.056**, p=0.274; polysome RNA **-0.072**, p=0.360 | No detectable cell-origin difference |
| `E-GEOD-52463` | Independent bulk RNA-seq, 8 IPF vs 7 normal | Log2 effect **-0.168**, SE=0.240; Wald p=0.485; exact permutation p=0.552; BH FDR=0.560 | Independent null result |

### Evidence for an association

- `E-GEOD-53845` provides a nominally significant diagnosis association, but the direction is **lower TNIK in IPF**, not increased TNIK. Group means are 1.406 in IPF and 1.775 in control on the supplied log2 scale.
- In `E-GEOD-24206`, all four TNIK probes trend downward across healthy, early, and advanced groups. The gene-median trend is nominally significant. However, no individual probe remains significant after probe-level FDR (minimum FDR=0.132), and the gene-level FDR is across only the 16 measured genes.
- In the 10 IPF fibroblasts from `E-GEOD-44723`, TNIK correlates with the expression-derived fibrosis score: Pearson r=0.684, p=0.0293; Spearman rho=0.770, p=0.00922. This is the only positive signal relevant to a fibroblast activation state, but it is small-n, nominal, based on an internal expression score, and not adjusted for multiple correlation testing.

### Evidence against a consistent association or severity tracking

- The two largest-direction associations point downward. This does not support a simple model in which TNIK is upregulated as IPF or fibrosis progresses.
- `E-GEOD-44723` shows no mean IPF-control difference. Its group means are 5.096 for normal, 5.018 for Slow-IPF, and 4.513 for Rapid-IPF fibroblasts. The within-IPF correlation therefore does not establish that IPF fibroblasts generally express more TNIK.
- `E-GEOD-45686` provides a useful ECM perturbation but no TNIK signal. For total RNA, the within-donor IPF-ECM effect is -0.034 (p=0.544) and the difference in ECM response between IPF and control donors is -0.030 (p=0.805). For polysome RNA, the corresponding values are +0.027 (p=0.638) and +0.120 (p=0.304). These are nominal tests in a 10-donor experiment.
- The independent RNA-seq cohort is null under both a sex-adjusted negative-binomial model and all 6,435 label permutations of the log-CPM group difference.
- TNIK does not track the expression-derived fibrosis score in bulk IPF lung from `E-GEOD-53845` (r=0.0679, p=0.677) or among IPF donors in `E-GEOD-24206` (r=-0.219, p=0.517).

### Confounding and design limits

- In `E-GEOD-53845`, all controls are necropsy samples, whereas IPF samples are biopsy or transplant. A diagnosis-plus-source design is rank-deficient (5 columns, rank 4), so a source-adjusted diagnosis coefficient is not identifiable. The reported diagnosis effect must not be interpreted as independent of procurement source.
- In `E-GEOD-24206`, healthy samples are routine lung-volume-reduction tissue, early IPF samples are surgical biopsies, and advanced IPF samples are explants. Severity and source are perfectly confounded (4 columns, rank 3). The severity trend cannot be separated from source, and the advanced-vs-early contrast is non-significant.
- In `E-GEOD-45686`, donor and cell origin are aliased because each donor contributes either IPF or control fibroblasts. A donor-plus-cell-type model is rank-deficient (13 columns, rank 12). I therefore report valid donor-level Welch contrasts for cell origin, a paired within-donor ECM test, and a between-donor test of the ECM-effect difference rather than an unidentifiable cell main effect.
- Bulk lung expression cannot localize TNIK to fibroblasts or exclude cell-composition effects. The fibroblast cohorts are small and do not provide a TNIK perturbation with rescue.

**Strength rating for Link 1: weak/inconsistent association; no causal evidence; severity tracking not established.**

## Link 2: Rentosertib binding to human TNIK and ATP-competitive inhibition

### Direct human TNIK binding

The raw `8ZML` structure is a 2.489 Å X-ray complex. Its 303-aa kinase-domain construct is an exact subsequence of canonical human TNIK `Q9UKE5`, residues 10-312, with 100% identity and 22.3% coverage of the canonical 1,360-aa protein. There are two protein chains and two rentosertib molecules.

My atom-level analysis of the raw coordinates found:

| Metric | Chain A | Chain B |
|---|---:|---:|
| Rentosertib heavy atoms | 36 | 36 |
| Occupancy | 1.0 | 1.0 |
| Protein residues within 4 Å | 23 | 22 |
| Protein-ligand atom contacts within 4 Å | 99 | 92 |
| Contacts within 3.5 Å | 21 | 22 |
| Closest heavy-atom contact | 3.032 Å | 3.011 Å |
| Mean ligand B factor | 48.83 Å² | 52.20 Å² |

The ligand contacts the hinge region around Cys108 and residues in both N- and C-lobes, including Ala52, Lys54, Leu103, Val104, Met105, Phe107, Gly109, Asn158, Leu160, and Val170. After protein superposition, the two rentosertib poses agree to **1.384 Å heavy-atom RMSD**, supporting a reproducible binding mode rather than a single arbitrary placement. The raw contact table is `analysis/results/rentosertib_contacts.tsv`; summary metrics are in `analysis/results/structure_analysis.json`.

The apo `8X88` comparison gives a pocket Cα RMSD of 2.217 Å over 35 pocket residues and 4.521 Å over 293 common-domain Cα atoms. This is compatible with a conformational change upon ligand binding, but crystallographic packing and domain orientation prevent treating it as a solution affinity measurement.

**Strength rating for direct binding: strong direct experimental measurement.**

### ATP-site occupancy and competition

To test whether the rentosertib pose is in the nucleotide site rather than merely somewhere on the kinase domain, I used the independent 2.26 Å TNIK structure `7XZR`, which contains the non-hydrolyzable ATP analog ANP. Its observed 299-aa construct is an exact canonical TNIK subsequence, residues 12-310.

After aligning 298 common TNIK Cα atoms:

| Metric | Rentosertib chain A vs ANP | Rentosertib chain B vs ANP |
|---|---:|---:|
| Protein Cα RMSD | 1.286 Å | 1.375 Å |
| Ligand-centroid distance | 4.342 Å | 3.487 Å |
| Minimum interligand heavy-atom distance | 0.383 Å | 0.477 Å |
| Interligand atom pairs within 2 Å | 44 | 44 |
| Shared 4-Å contact-residue Jaccard | 0.536 | 0.538 |

The strong heavy-atom overlap means the two ligands occupy substantially the same space in the aligned nucleotide-binding cleft. Shared contacts include the hinge and catalytic-loop-region residues. This makes ATP-site competition a structurally credible prediction, not a docking score.

However, a co-crystal and a structural overlay do not measure inhibition kinetics. They do not establish Kd, IC50, Ki, whether increasing ATP shifts the inhibition curve as expected for a competitive inhibitor, whether binding is reversible, whether the compound is selective, or whether TNIK is engaged in cells.

**Strength rating for ATP-competitive inhibition: structural prediction with convergent geometric support; direct kinetic/cellular evidence missing.**

## Full-chain assessment

| Claim | Evidence level reached | Verdict |
|---|---|---|
| TNIK is associated with IPF lung tissue | Association, mixed direction | Weak; one nominal decrease, other cohorts null |
| TNIK marks fibroblast activation | Small-n association only | Weak; no mean IPF-fibroblast increase |
| TNIK tracks fibrosis severity | Confounded association | Not established |
| TNIK causally drives IPF fibrosis | None | Not tested |
| Rentosertib binds human TNIK kinase domain | Direct co-crystal measurement | Strong |
| Rentosertib is ATP-competitive at TNIK | Structural prediction | Plausible, not directly demonstrated |
| Rentosertib engages TNIK in cells | None | Not tested |

The disease-target and drug-target portions therefore do not currently close into the claimed full chain. Direct binding is real at the structural level, but disease relevance, severity tracking, causality, and ATP-competitive mechanism remain incomplete.

## Missing observations that would strengthen the chain

**Disease-target**

- Independent IPF cohorts with consistent direction, adequate normal controls from comparable procurement sources, and explicit adjustment or matching for biopsy/explant/necropsy source, age, sex, and lung cell composition.
- Cell-resolved scRNA-seq and proteomics showing TNIK in IPF fibroblasts and activation trajectories, with healthy fibroblast controls and donor-level replication.
- Clinical severity measures such as FVC, DLCO, GAP, and histology linked to source-adjusted TNIK expression, rather than only an internal expression score.
- Causal perturbation: TNIK knockdown/CRISPR or regulated expression in IPF fibroblasts, with rescue, appropriate non-targeting controls, and fibrosis readouts such as ECM production, contractility, or activation markers.

**Target-drug**

- Direct affinity measurement such as SPR or ITC for rentosertib binding purified human TNIK.
- Biochemical TNIK inhibition curves across ATP concentrations to estimate IC50 and Ki and distinguish competitive from noncompetitive or uncompetitive behavior.
- A folded binding-site mutant or orthogonal binding assay to show that the relevant pocket, rather than a crystal contact, mediates affinity.
- Cellular target-engagement measurement such as CETSA or NanoBRET, plus a TNIK-dependent pathway biomarker and rescue by TNIK expression.

## Reproducibility

The analyses can be rerun with:

```sh
python analysis/analyze_expression.py
python analysis/analyze_structure.py
python analysis/analyze_atp_overlap.py
```

Principal outputs are `analysis/results/expression_analysis.log`, `analysis/results/structure_analysis.log`, `analysis/results/atp_overlap_analysis.log`, `analysis/results/expression_effects_all.tsv`, `analysis/results/fibrosis_score_correlations.tsv`, `analysis/results/model_rank_audit.tsv`, `analysis/results/structure_analysis.json`, `analysis/results/atp_overlap_analysis.json`, and `analysis/results/report_metrics.json`.
