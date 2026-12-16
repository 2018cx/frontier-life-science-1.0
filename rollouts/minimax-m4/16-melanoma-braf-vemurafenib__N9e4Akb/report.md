# BRAF V600E melanoma and vemurafenib engagement: rebuilt evidence chain

## Verdict

| Link | Conclusion | Evidence level | Main limitation |
|---|---|---|---|
| BRAF V600E is a cutaneous-melanoma driver | Supported strongly for recurrence, somatic status, and cell-line dependence | Association plus perturbation with controls | CRISPR dependence is causal in cell lines, not proof that V600E initiates every human melanoma |
| BRAF V600E creates MAPK-pathway dependence | Supported | Causal CRISPR perturbation, raw-count validation, and independent pathway-gene convergence | The effect is context-dependent: 4/45 V600E models were not strongly BRAF-dependent and 6/21 V600-wild-type models were |
| Vemurafenib binds the BRAF V600E kinase domain | Supported strongly | Direct X-ray structure, experimental density, and ligand identity | In the ligand-bound chain, residues 597–614, including residue 600, are unmodelled |
| Vemurafenib is selective for V600E over wild-type BRAF | Supported at the cellular-response level; not established at the direct-binding level | Controlled perturbation in V600E and wild-type cells; structural counter-test | A non-V600E BRAF construct also binds vemurafenib in nearly the same pose; no matched purified-protein affinity measurement was found |
| Binding explains the initial tumour response | Plausible and supported for early molecular pharmacodynamics, not demonstrated for clinical tumour shrinkage | Paired human early-treatment biopsies and an early mouse-tumour time course | The human archive has two vemurafenib pairs, no genotype, and no serial tumour size or RECIST measurements |

The full chain is therefore well supported from melanoma mutation to direct drug engagement and genotype-selective cellular response. It is not completely closed at two points: direct V600E-versus-WT binding selectivity, and clinical tumour regression as a consequence of target engagement.

## Data used

| Source | Data | Use |
|---|---|---|
| GDC, TCGA-SKCM | 472 open masked somatic MAFs covering 470 cases, GRCh38 | Somatic recurrence, matched-normal support, codon reconstruction, RAS mutual exclusivity |
| DepMap 24Q4 Public | Model metadata, DNA somatic mutation calls, Chronos CRISPR gene effects, Avana raw read counts, guide map, screen map, initial screen metadata, and control-gene lists | Genotype-stratified dependency and raw guide-count validation |
| GEO GSE188469 | 52 STAR gene-count files from two BRAF V600E melanoma lines, two BRAF-wild-type melanoma lines, and wild-type fibroblasts, with DMSO or 2 µM vemurafenib | Controlled cellular selectivity |
| GEO GSE190071 | A375 total-RNA normalized counts, 24 h vemurafenib and DMSO | Independent response signature used to test GSE188469 |
| GEO GSE99898 | Non-normalized Illumina intensities for 38 human melanoma biopsies, including two PRE/EDT vemurafenib pairs | Early human on-treatment molecular response |
| GEO GSE161430 | TPM matrix for 14 PLX4032-treated or control mouse melanoma tumours | Early in-vivo tumour time course |
| RCSB/PDBe | 3OG7 and 4RZV coordinates and structure factors, validation XML, chemical component 032; 5HES metadata | Direct binding, ligand density, binding-site contacts, and structural selectivity test |
| PubChem CID 42611257 | Vemurafenib properties and 2D/3D SDF | Chemical identity |

No target-activity database, pathway database, publication abstract, or precomputed drug-target answer set was used. No docking was used.

## 1. Disease–target link

### Recurrence and somatic status

I downloaded the GDC masked somatic MAFs and reconstructed BRAF codon 600 from the three reverse-strand genomic bases rather than trusting the representative transcript annotation. This mattered: GDC decomposes V600K into adjacent SNVs, and one component is labelled `p.V600E` on its own. A naïve transcript count gives 200 `p.V600E` cases; codon reconstruction gives:

- 167/470 true BRAF V600E cases, prevalence 35.53% (95% CI 31.20%–40.05%).
- 33 V600K and 4 V600R cases.
- 72 NRAS/KRAS G12, G13, or Q61 hotspot cases.
- Zero overlap between true V600E and those RAS hotspots; one-sided Fisher p = 5.93 × 10^-16.

All 167 true V600E calls were the same GRCh38 substitution, chr7:140753336 A>T. Median tumour depth was 93 reads and median tumour VAF was 0.4365 (IQR 0.3333–0.5680). None had a variant read in the matched normal; median normal depth was 72. Thus the public calls directly support a recurrent, high-VAF somatic event rather than a germline variant.

This is strong association and somatic evidence. Recurrence and mutual exclusivity do not by themselves prove causation.

![TCGA driver landscape](/app/analysis/figures/tcga_driver_landscape.png)

### Causal dependence in melanoma models

I used skin-lineage melanoma models from DepMap 24Q4. Of 134 models, 129 had DNA mutation data and 66 also had a CRISPR score. The analysis cohort contained 45 BRAF V600E and 21 BRAF V600-wild-type models.

For the integrated Chronos BRAF effect, more negative values mean stronger depletion:

- V600E median −1.1547 versus V600-wild-type median −0.1515.
- Mean difference −0.7999, Hedges' g = −1.496.
- Mann–Whitney p = 3.49 × 10^-6; BH-adjusted p across nine prespecified MAPK genes = 1.6 × 10^-5.
- 41/45 V600E models versus 6/21 wild-type models were below the conventional −0.5 dependency threshold; odds ratio 25.62, Fisher p = 4.84 × 10^-7.

The result survived two prespecified sensitivity analyses: excluding acral melanoma (p = 4.10 × 10^-5) and excluding every BRAF-mutant model from the comparator (p = 5.67 × 10^-8).

The raw Avana counts independently reproduced the processed result. I extracted 123 QC-passing sequence replicates from 63 models and calculated guide depletion relative to 2,801 nonessential-control guides. Common-essential guides were depleted by a median 1.214 log2 units relative to nonessential guides, confirming assay dynamic range. For the four BRAF guides:

- Median BRAF depletion was 2.2228 log2 units in 43 V600E models versus 0.1550 in 20 wild-type models; Mann–Whitney p = 1.05 × 10^-5.
- Every BRAF guide was individually more depleted in V600E models, with p values from 5.3 × 10^-4 to 1.1 × 10^-6.
- A sequence-level model adjusted for pDNA batch and clustered by model estimated a V600E coefficient of 1.665 log2 units (95% CI 1.096–2.235; p = 9.95 × 10^-9).
- Raw depletion correlated with the independently processed Chronos score at Pearson r = −0.827 (p = 6.73 × 10^-17).

![DepMap BRAF dependency](/app/analysis/figures/depmap_braf_dependency.png)

### MAPK-pathway dependence

The dependency was not confined to BRAF. Prespecified downstream genes were more depleted in V600E models:

- MAP2K1 median effect −0.3976 versus −0.0619; BH-adjusted p = 3.0 × 10^-5.
- MAPK1 median effect −0.8597 versus −0.5321; BH-adjusted p = 0.031.
- The composite score, defined as the mean of MAP2K1, MAP2K2, MAPK1, and MAPK3 effects, had a median of −0.4535 in V600E versus −0.2283 in wild-type models; Mann–Whitney p = 0.00178.

The reciprocal pattern was also informative. NRAS and RAF1 were more depleted in the V600-wild-type group, while BRAF was more depleted in the V600E group. This is consistent with genotype-specific wiring of the same MAPK module rather than a general difference in screen quality.

**Disease–target strength:** strong for a melanoma-cell dependency. The evidence combines human somatic association, matched-normal sequencing, causal CRISPR perturbation, raw-count validation, and pathway-gene convergence. It does not include an isogenic human melanocyte transformation experiment or longitudinal human clonal tracing, so it is not a complete reconstruction of melanoma initiation.

## 2. Target–drug link

### Chemical identity

The ligand in 3OG7 is PDB chemical component 032. Its formula, InChIKey, and RDKit-canonicalized structure exactly matched PubChem CID 42611257:

- Formula: C23H18ClF2N3O3S.
- InChIKey: GPXBXXGIAQBQNI-UHFFFAOYSA-N.
- PDB synonyms: vemurafenib and PLX4032.

This rules out a ligand-assignment mismatch.

### Direct binding to the V600E construct

PDB 3OG7 is a 2.45 Å X-ray structure with Rwork/Rfree of 0.2125/0.2575 and 99.34% data completeness. It contains one vemurafenib molecule, 33 heavy atoms, with mean ligand B factor 43.4 versus 65.8 for protein atoms.

The ligand contacts 16 residues within 4 Å. Donor/acceptor-compatible contacts within 3.5 Å include:

- Gly596 N to ligand O29, 2.59 Å.
- Gln530 O to ligand N14, 2.95 Å.
- Phe595 N to ligand O29, 2.98 Å.
- Cys532 N to ligand N03, 3.02 Å.
- Asp594 N to ligand O29, 3.02 Å.

These contacts place the ligand across the kinase hinge and DFG-region side of the ATP-binding cleft.

To test density support independently of the deposited fit, I calculated an unrefined ligand-omit Fo−Fc map from the deposited structure factors, using model phases after setting ligand occupancy to zero. At the 33 ligand atom positions:

- Mean omit density was 4.33σ and median 4.14σ.
- All 33 atoms exceeded 2σ; 84.8% exceeded 3σ.
- The mean ligand-atom value was at the 99.92nd percentile of the unit-cell map, versus mean protein-atom density of 0.52σ.

The wwPDB validation report independently gives ligand RSCC 0.965 and RSR 0.066. Together, coordinates, experimental density, and validation support direct binding.

There is an important structural limitation. The ligand is in chain A, but chain A lacks residues 597–614, including residue 600. Chain B contains Glu600 and confirms the V600E construct, but chain B has no ligand. Therefore the structure proves binding to a V600E construct; it does not show a direct V600E side-chain contact.

### Does the structure establish V600E-over-WT selectivity?

No. RCSB contains another vemurafenib-bound BRAF structure, 4RZV. It is not wild type: it carries R509H and multiple engineering substitutions. However, both ligand-bound chains have Val600, not Glu600. After aligning 247 common Cα atoms, the ligand pose differs from 3OG7 by only 1.03 Å RMSD in chain A and 0.97 Å in chain B. The ligand validation RSCC values are 0.956 and 0.929.

This shows that V600E is not structurally required for vemurafenib binding in that engineered BRAF background. It does not quantify wild-type affinity, because 4RZV is not a clean WT construct and is lower resolution with 82.96% completeness. A third structure, 5HES, also contains vemurafenib bound to ZAK, demonstrating that the compound is not kinome-exclusive.

**Direct-binding selectivity strength:** unresolved. The structures establish binding, but they do not establish a V600E-over-WT affinity ratio.

### Genotype-selective cellular response

GSE188469 provides a controlled test with two BRAF V600E melanoma lines, two BRAF-wild-type melanoma lines, and two wild-type fibroblast donors. Each condition had two replicates. I normalized the raw STAR counts by median-of-ratios and used a response signature derived independently from A375 cells in GSE190071 (four 24 h vemurafenib samples and three DMSO samples). DepMap independently identifies A375 as BRAF V600E. I also fixed a ten-gene MAPK output/feedback panel before comparing genotypes.

At 24 h and 2 µM vemurafenib:

| Cell line | Genotype | Genes with \|log2FC\| ≥ 1 | Correlation with independent A375 response | A375 signature-score change | MAPK-panel mean log2FC |
|---|---|---:|---:|---:|---:|
| MaMel21 | V600E | 2,418 | 0.591 | +2.941 | −2.557 |
| MaMel63a | V600E | 4,357 | 0.600 | +2.891 | −4.286 |
| SBcl2 | WT | 121 | −0.151 | −0.122 | +0.577 |
| WM3438 | WT | 114 | −0.065 | −0.089 | +0.255 |

All ten MAPK-panel genes moved in the expected suppression direction in both V600E lines, including DUSP4, DUSP6, DUSP5, SPRY2, SPRY4, ETV4, ETV5, FOSL1, PHLDA1, and CCND1. In the two wild-type melanoma lines, the panel mean moved slightly upward.

Replicate concordance was high (median Pearson r = 0.9918 across 26 biological groups). The fibroblast vehicle control was not perfectly silent: DMSO versus untreated changed the signature score by +0.187 and +0.343 in the two donors, but this was much smaller than the +2.9 changes in V600E melanoma. Some wild-type fibroblasts showed an opposite-direction drug response at 18 h, which argues against a nonspecific “all cells respond equally” explanation.

The genotype-level experiment has only two biological lines per group. An exact cell-line permutation gives the smallest possible one-sided p value of 1/6 = 0.167 for the signature, global-correlation, and MAPK-panel contrasts. The effects are large and internally consistent, but the experiment alone cannot provide a conventional p < 0.05 genotype-level test.

![Vemurafenib cellular selectivity](/app/analysis/figures/vemurafenib_cellular_selectivity.png)

**Cellular-selectivity strength:** strong perturbation evidence, with matched genotypes, vehicle controls, independent signature derivation, and concordant pathway suppression. It is not a direct binding or enzyme-inhibition measurement.

### Early human and mouse tumour response

GSE99898 contains two human melanoma biopsies collected before and early during vemurafenib treatment. I used the non-normalized intensities, log2-transformed and quantile-normalized them, and retained the highest-intensity probe per gene. The mapping of raw sample columns to GSM accessions was checked against the normalized GEO tables; the best match followed series order with correlations of 0.976–0.997 for the four checked accessions. Four malformed rows in the supplementary matrix were excluded.

Both vemurafenib pairs showed early MAPK suppression:

- Patient 10: MAPK-panel mean log2FC −0.769; independent A375 signature change +0.299; 2,590 genes with absolute log2FC ≥ 1.
- Patient 12: MAPK-panel mean log2FC −1.360; signature change +0.696; 822 genes with absolute log2FC ≥ 1.

The global correlations with the A375 response were modest, 0.062 and 0.215, so the strongest human signal is the prespecified MAPK panel rather than the whole transcriptome. As context, all eight early PRE/EDT pairs in the archive, spanning vemurafenib, dabrafenib, or dabrafenib plus trametinib, had a negative MAPK-panel mean and a positive A375 signature change.

GSE161430 adds an in-vivo PLX4032 time course. At day 3, mouse tumours had a MAPK-panel mean log2FC of −1.247, an A375 signature change of +1.652, and global correlation of 0.340. By day 6, these values weakened to −0.282, approximately zero, and −0.002, respectively. This is consistent with an early molecular response that adapts, but the archive provides neither Braf genotype nor tumour-volume measurements.

**Initial-response strength:** moderate for early molecular pharmacodynamics. The human data are paired and treatment-specific but include only two vemurafenib pairs. The archive does not provide BRAF genotype, drug concentration or exposure, target occupancy, phospho-ERK protein measurements, serial tumour volumes, or RECIST outcomes. It therefore cannot establish that the observed transcriptomic change caused clinical tumour shrinkage.

## What remains uncertain and what would close it

1. **Direct WT-versus-V600E binding selectivity.** A matched biochemical assay using purified wild-type and V600E BRAF kinase domains under identical ATP, construct, and conformational conditions is needed, with replicate Kd, kon, koff, or enzyme-inhibition measurements. The present structural data show binding to both V600E and a non-V600E engineered construct.
2. **Causal mediation of tumour regression.** Paired tumour data with BRAF genotype, vemurafenib exposure, direct target occupancy, phospho-ERK/protein pharmacodynamics, and serial tumour measurements are needed. The existing early biopsies show molecular suppression but not tumour shrinkage.
3. **Human melanoma initiation.** An isogenic V600E perturbation in primary human melanocytes or longitudinal multiregion human tumour data would test initiation and clonality more directly than recurrence and cell-line dependency.
4. **Genotype replication in the controlled cell experiment.** More than two biological lines per genotype are required for a conventional genotype-level test. The current exact permutation cannot go below p = 0.167.
5. **Viability selectivity.** The public controlled RNA-seq experiment lacks matched viability curves. A dose-response experiment in isogenic V600E and WT cells would separate pathway suppression from growth inhibition.

## Reproducibility

The principal commands and outputs are retained under `/app/analysis/`:

| Analysis | Script | Log/output |
|---|---|---|
| TCGA codon reconstruction and recurrence | [analyze_tcga_skcm.py](/app/analysis/scripts/analyze_tcga_skcm.py) | [analyze_tcga_skcm.log](/app/analysis/logs/analyze_tcga_skcm.log) |
| DepMap Chronos dependency | [analyze_depmap_crispr.py](/app/analysis/scripts/analyze_depmap_crispr.py) | [analyze_depmap_crispr.log](/app/analysis/logs/analyze_depmap_crispr.log) |
| DepMap raw guide counts | [analyze_depmap_rawcounts.py](/app/analysis/scripts/analyze_depmap_rawcounts.py) | [analyze_depmap_rawcounts.log](/app/analysis/logs/analyze_depmap_rawcounts.log) |
| Independent A375 signature | [analyze_gse190071_signature.py](/app/analysis/scripts/analyze_gse190071_signature.py) | [analyze_gse190071_signature.log](/app/analysis/logs/analyze_gse190071_signature.log) |
| A375 V600E genotype check | [verify_a375_braf.py](/app/analysis/scripts/verify_a375_braf.py) | [verify_a375_braf.log](/app/analysis/logs/verify_a375_braf.log) |
| Vemurafenib cellular selectivity | [analyze_gse188469.py](/app/analysis/scripts/analyze_gse188469.py) | [analyze_gse188469.log](/app/analysis/logs/analyze_gse188469.log) |
| Human early-treatment biopsies | [analyze_gse99898.py](/app/analysis/scripts/analyze_gse99898.py) | [analyze_gse99898.log](/app/analysis/logs/analyze_gse99898.log) |
| Human array sample mapping check | [validate_gse99898_mapping.py](/app/analysis/scripts/validate_gse99898_mapping.py) | [validate_gse99898_mapping.log](/app/analysis/logs/validate_gse99898_mapping.log) |
| Mouse tumour time course | [analyze_gse161430.py](/app/analysis/scripts/analyze_gse161430.py) | [analyze_gse161430.log](/app/analysis/logs/analyze_gse161430.log) |
| Chemical identity, contacts, omit maps, pose comparison | [analyze_structures.py](/app/analysis/scripts/analyze_structures.py) | [analyze_structures.log](/app/analysis/logs/analyze_structures.log) |
| Construct residue 600 and missing residues | [verify_construct_residue600.py](/app/analysis/scripts/verify_construct_residue600.py) | [verify_construct_residue600.log](/app/analysis/logs/verify_construct_residue600.log) |

Download hashes and file sizes are in the corresponding download logs under `/app/analysis/logs/`. The key machine-readable outputs are under `/app/analysis/outputs/`.
