# AAK1, SARS-CoV-2, and baricitinib: independent evidence audit

## Bottom line

- **Disease–target link: not established.** Two raw CRISPR-screen datasets do not give reproducible support for AAK1 as a proviral host dependency. The GeCKOv2 A549-ACE2 screen shows AAK1 guide **depletion**, whereas known proviral entry factors ACE2 and CTSL are **enriched**, as expected for a survival/Resistant-cell screen. In an independent matched Brunello A549-ACE2 knockout screen, only one non-low-complexity AAK1 guide is evaluable and its direction reverses between constructs. The evidence is therefore **weak/ambiguous perturbation evidence**, not causal or independently convergent evidence.
- **Target–drug link: strong for intact AAK1, incomplete for the isolated kinase domain.** Raw Kinobead competition proteomics shows strong, dose-dependent baricitinib-dependent depletion of human AAK1, including kinase-domain peptides. This is **direct affinity-competition/target-engagement evidence for AAK1 protein in lysate**. It is not a biochemical measurement on a purified AAK1 kinase domain, and no AAK1–baricitinib co-structure is available. Domain-specific engagement is strongly suggested by peptide coverage and docking, but remains **prediction/inference** at the domain level.
- **Full chain as worded: not fully established.** Baricitinib engagement of AAK1 is credible; a reproducible causal role for AAK1 in SARS-CoV-2 infection is not established by the public raw perturbation data analyzed here.

## Data and processing

### 1. Baricitinib–AAK1 chemical proteomics

I used PRIDE **PXD005336**, including the raw MaxQuant `proteinGroups.txt` and `peptides.txt` tables and the independently supplied `Baricitinib_supplement_final.csv`. The experiment used a four-cell-line human lysate, Kinobeads, DMSO, and baricitinib at 3, 10, 30, 100, 300, 1,000, 3,000, and 30,000 nM. Project metadata states 45-minute compound preincubation at 4 °C, LC-MS/MS, MaxQuant 1.5.3.30, label-free quantification, and match-between-runs. There is one LC-MS/MS run per concentration.

I recomputed AAK1/Q2M2I8 LFQ ratios directly from MaxQuant rather than using the supplied EC50, Kd, classification, or fit statistics. I also mapped AAK1 peptides to UniProt **Q2M2I8**, whose protein kinase domain is residues **46–315**. The recomputed ratios match the supplied CSV to a maximum absolute difference of `4.44e-16`. The CSV SHA-256 is `c1b52b64278d260df3692ba8d8c4515acc3adb494cf1276a33e7e9769d7e1242`.

### 2. GeCKOv2 SARS-CoV-2 screen

I downloaded and integrity-checked the four raw FASTQs for **GSE158298 / PRJNA664769 / SRP284267**:

- `SRR12682936`: GeCKOv2 plasmid library, 76,252,831 reads.
- `SRR12682937`: pre-infection control, 71,469,833 reads.
- `SRR12682938`: SARS-CoV-2 MOI 0.01, 68,570,847 reads.
- `SRR12682939`: SARS-CoV-2 MOI 0.3, 58,842,386 reads.

All four files passed gzip integrity checks; URLs, sizes, and SHA-256 values are in `analysis/raw/fastq/download_manifest.json`. I extracted the 20-nt guide immediately preceding the U6 scaffold, counted guides, normalized to parsed guide reads, and computed CPM and log2 fold changes as `log2((sample CPM + 0.1)/(baseline CPM + 0.1))`. Candidate AAK1, ACE2, CTSL, GAK, BMP2K, and TMEM41B guides were generated from Ensembl GRCh38 gene regions. The parsed guide-read totals were 70,702,136; 63,031,358; 60,187,783; and 51,344,699, respectively.

### 3. Independent matched Brunello A549-ACE2 screen

I used four raw FASTQs from **PRJNA798057**: infected and uninfected A549-ACE2 Cas9KO populations for two constructs (`SRR17761012/13` and `SRR17761011/14`). All passed gzip integrity checks; checksums are in `analysis/raw/fastq_brunello_a549/download_manifest.json`. Parsed guide-read totals were 17,205,630 and 15,740,283 for construct 1, and 20,923,824 and 18,715,050 for construct 2.

The reads use the Brunello forward-primer structure. I counted only panel-gene guides, tested both valid 20-nt guide placements around the primer/scaffold boundary, excluded guides with homopolymers of eight or more bases, required at least five counts in both uninfected controls, and compared infected with matched uninfected populations within each construct using the same 0.1-CPM pseudocount.

### 4. Structures and docking

I used RCSB chemical component **3JW**, whose CIF names it **Baricitinib** and gives formula `C16H17N7O2S` and exact mass `371.116443784`. I examined six ligand-bound human AAK1 kinase-domain structures: `9QB5`, `5TE0`, `5L4Q`, `4WSQ`, `8GMC`, and `8GMD`. None contains 3JW. RCSB baricitinib-entry search returned `4W9X` (BMP2K), `6VN8`, and `6WTO` (JAK2). I used these as chemical-identity references and used `4W9X` and `6VN8` as redocking controls.

I docked 3JW with Smina into all six AAK1 structures, redocked native AAK1 ligands, and redocked baricitinib in BMP2K `4W9X` and JAK2 `6VN8`. Docking scores and pose similarities are treated only as structural predictions, not binding measurements.

## Link 1: Is AAK1 a SARS-CoV-2 host dependency or functional target?

### Directionality and controls

This is a survival/Resistant-cell screen: genomic DNA is recovered from cells remaining after infection, rather than from sorted infected cells. Accordingly, knockout of a proviral entry factor should **enrich** its guides. The data validate this direction: in the GeCKO screen, median infected/pre-infection log2 fold changes are **+0.678 and +0.105 for ACE2** and **+1.980 and +1.620 for CTSL** at MOI 0.01 and 0.3. In the Brunello screen, median-of-construct log2 fold changes are **+1.468 for ACE2** and **+1.699 for CTSL**.

### GeCKOv2 observations

For AAK1, 12 guides passed the primary evaluability rule of at least 1 CPM in both plasmid and pre-infection. Median log2 fold change versus pre-infection was:

| MOI | AAK1 median log2FC | AAK1 guides with log2FC < -1 | Background median log2FC | AAK1 median percentile vs background |
|---|---:|---:|---:|---:|
| 0.01 | -0.975 | 50.0% | -0.399 | 33.25 |
| 0.3 | -0.848 | 41.7% | -0.204 | 26.79 |

A descriptive AAK1-versus-background Mann–Whitney comparison gave `p=0.391` at MOI 0.01 and nominal `p=0.028` at MOI 0.3. This is not a replicated gene-level test: guides are not independent, there are no biological replicates, and no multiple-testing framework was applied. A high-count sensitivity analysis requiring at least 20 reads in both plasmid and pre-infection left 18 AAK1 guides and gave median log2 fold changes of **-1.049** and **-0.848**, so the conclusion did not change.

The AAK1 pattern is not the expected proviral-hit pattern. It could reflect a general fitness/essentiality effect, an anti-viral role, guide-specific noise, or context dependence. Only 2 of 12 evaluable AAK1 guides were depleted by more than two-fold at both MOIs, and guide-level responses correlated poorly across MOIs (Pearson `r=0.195`). AAK1 was already modestly depleted in pre-infection versus plasmid (median log2FC `-0.510`), further confounding infection-specific interpretation.

### Independent Brunello observations

After quality control, only **one** non-low-complexity AAK1 guide, `GCATGTTCTCACTCATAGGT`, was represented in both uninfected controls. Its counts were 57→117 in construct 1 and 329→229 in construct 2, giving log2 fold changes of **+0.891** and **-0.679**, respectively. The construct-1 result is weakly directionally compatible with a proviral role, but it reverses in construct 2 and rests on a single guide.

A second non-low-complexity AAK1 candidate, `TCAGGAGTTCGAGACCAGCC`, had 1,403 reads in infected construct 2 and zero reads in all three other samples. I did not count this as a reproducible hit: it has no baseline representation, and 51 panel-gene sequences show the same zero-uninfected-baseline/present-infected-construct-2 pattern, indicating a construct-specific library or representation problem. A poly-A AAK1 sequence was also excluded as a low-complexity artifact.

### Assessment and missing evidence

**Strength: weak/ambiguous perturbation evidence; no causal establishment.** The public raw data do not show the reproducible, multi-guide AAK1 proviral dependency needed to support the first link. What is missing is:

1. Multiple independent AAK1 guides with consistent **enrichment** across biological replicates and relevant human cell types.
2. A time-matched mock-infected GeCKO control to separate infection-specific selection from baseline fitness effects.
3. Orthogonal AAK1 knockout/knockdown with infection, cell-viability, and rescue controls.
4. Ideally, convergence in an independent screen with adequate AAK1 guide representation.

## Link 2: Does baricitinib directly engage human AAK1?

### Direct affinity-competition measurement

Raw MaxQuant AAK1 LFQ intensities, normalized to DMSO, were:

| Baricitinib | AAK1 relative LFQ | Depletion |
|---:|---:|---:|
| 3 nM | 1.119 | -11.9% |
| 10 nM | 0.805 | 19.5% |
| 30 nM | 0.694 | 30.6% |
| 100 nM | 0.531 | 46.9% |
| 300 nM | 0.234 | 76.6% |
| 1 µM | 0.139 | 86.1% |
| 3 µM | 0.0547 | 94.5% |
| 30 µM | 0.0704 | 93.0% |

The dose–response is monotonic through 3 µM, with a slight rebound at 30 µM. Spearman dose-versus-intensity `rho=-0.976`. An anchored three-parameter fit gave an apparent half-depletion concentration of **0.07995 µM** with `R²=0.9649`; an isotonic half-depletion estimate was **0.12065 µM**. These are model-dependent competition metrics, **not a purified-domain Kd or IC50**.

The effect is large relative to data-derived flat-response protein controls. Among 235 proteins with flat raw LFQ responses, the 3 µM median normalized intensity was **1.0593** (IQR 0.9693–1.1339); AAK1 was at the **0th percentile**. Related NAK-family kinases were also depleted but generally less strongly at 3 µM: BMP2K `0.1491` and GAK `0.6404`.

Peptide-level data support a protein-wide, domain-inclusive effect. AAK1 had 38 unique peptides, 24 detected in DMSO. Seventeen unique peptides overlapped residues 46–315, of which 10 were detected in DMSO. At 300 nM, 22/24 DMSO-detected peptides and 9/10 kinase-domain peptides were below half DMSO; at 1 µM, **24/24 and 10/10** were below half DMSO.

### Structural prediction

Smina docking produced best scores from **-7.32 to -8.27 kcal/mol** across the six AAK1 structures. In three structures, the top-pose centroid was close to the native ligand centroid: `4WSQ` 0.67 Å, `8GMC` 1.43 Å, and `8GMD` 1.82 Å. Poses contacted ATP-site residues including Cys129, Glu180, and Asp194. This makes kinase-domain binding geometrically plausible.

However, docking controls were mixed. Redocking recovered native KSA in `4WSQ` at 0.70 Å heavy-atom RMSD and baricitinib in BMP2K `4W9X` at 2.43 Å, but baricitinib redocking in JAK2 `6VN8` failed at 10.27 Å RMSD. Therefore the docking is **supportive prediction only**, not proof of binding or pose correctness.

### Limitations and missing evidence

The chemical-proteomics experiment has one run per dose and no biological replicates. It measures competition in a complex lysate, not binding to a purified AAK1 kinase domain. Protein- and peptide-level summaries are also not independent because they derive from the same MaxQuant runs. No AAK1–baricitinib co-structure exists in the examined RCSB data.

To establish the domain-specific statement directly, the missing observation is a concentration-dependent binding measurement on purified human AAK1 kinase domain—e.g., SPR, ITC, MST, or a well-controlled thermal-shift assay—with orthogonal validation and, ideally, an AAK1–baricitinib co-crystal or cryo-EM structure.

### Assessment

**Strength: strong direct affinity-competition evidence for intact AAK1; domain-specific direct engagement remains inferred.** The data support baricitinib engagement of human AAK1 protein much more strongly than they support docking alone. They do not, by themselves, prove direct binding to the isolated kinase domain.

## Overall conclusion

The two links have different strengths. **Baricitinib–AAK1 engagement is supported by direct competition proteomics**, with peptide-level and structural plausibility for kinase-domain engagement. **AAK1 as a reproducible SARS-CoV-2 host dependency is not established by the two raw CRISPR screens analyzed here**; the observed guide behavior is inconsistent, directionally discordant, and confounded by fitness/library-representation issues. Consequently, the full causal chain “SARS-CoV-2 requires AAK1, and baricitinib treats infection by directly inhibiting the AAK1 kinase domain” is **not established** by these public raw data.

## Reproducibility and integrity notes

Key commands and outputs are under `/app/analysis/`:

- `scripts/analyze_maxquant_aak1.py` → `results/maxquant_aak1_analysis.json`, `results/analyze_maxquant_aak1.log`, `results/aak1_peptide_intensities.csv`.
- `scripts/analyze_crispr_screen.py` → `results/crispr_gene_summary.csv`, `results/crispr_panel_guide_metrics.csv`, `results/crispr_screen_analysis.json`.
- `scripts/analyze_brunello_a549.py` → `results/brunello_a549_gene_summary.csv`, `results/brunello_a549_library_guide_metrics.csv`, `results/brunello_a549_analysis.json`.
- `results/crispr_combined_summary.log` contains the consolidated numerical summary used above.
- `results/docking_results.json` and `results/baricitinib_identity.json` contain the structural and chemical-identity outputs.
- FASTQ provenance and checksums are in the two `download_manifest.json` files.

The PRIDE MaxQuant ZIP required local repair of two unrelated `msms*` members; the `proteinGroups.txt` and `peptides.txt` members used here passed CRC checks. Because the repaired archive's MD5 does not match the archive-advertised checksum, I do not claim archive-level MD5 verification; instead I report the local SHA-256 and the exact agreement between recomputed MaxQuant ratios and the independently supplied CSV. No publication abstract, target/activity database, or precomputed conclusion was used to infer either link.
