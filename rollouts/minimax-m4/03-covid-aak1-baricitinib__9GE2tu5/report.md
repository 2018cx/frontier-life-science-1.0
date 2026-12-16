# AAK1 in SARS-CoV-2 infection and baricitinib engagement

Analysis date: 2026-12-15.

## Verdict

| Link | Conclusion | Evidence level |
|---|---|---|
| Disease → AAK1 | **Not established.** AAK1 knockout was not reproducibly enriched in SARS-CoV-2-selected cells across five independent screen studies and nine primary infection-versus-time-matched-control contrasts. The strongest context-specific signal was a weak Huh-7 trend, not an FDR-significant dependency. | Pooled CRISPR perturbation with controls; null result |
| Baricitinib → AAK1 protein | **Supported.** Baricitinib produced a dose-dependent reduction in recovery of endogenous human AAK1 from a four-cell-line lysate by Kinobeads. The AAK1 protein group was identified by 38 unique peptides and was the lowest-EC50 curve among 21 complete curves that passed my screen-wide significance and fit criteria. | Direct competition measurement in human cell lysate, but one dose series and no biological replicates |
| Baricitinib → isolated AAK1 kinase domain | **Not directly measured, but strongly plausible.** There is no public AAK1–baricitinib co-crystal. Baricitinib is co-crystallized with the close homolog BIKE/BMP2K, and 18 of 22 BIKE residues within 5 Å of baricitinib are identical in AAK1. This supports a compatible kinase-domain pocket, not a direct AAK1-domain binding measurement. | Homology and structural prediction, plus independent protein-level convergence |
| Full chain | **Incomplete.** The public data support baricitinib engagement of AAK1 protein in lysate, but do not establish AAK1 as a SARS-CoV-2 dependency, do not localize baricitinib binding to the isolated AAK1 kinase domain, and do not show that AAK1 inhibition causes an antiviral effect. | Two weak-or-missing links remain |

The strict answer to the second question is therefore: **baricitinib engages human AAK1 protein directly in a competition assay, but the public data do not directly demonstrate binding to an isolated AAK1 kinase domain.** The BIKE co-crystal makes kinase-domain binding likely, not measured.

## Data used and exclusions

### Disease–target data

I used raw guide-count matrices from public GEO series:

- GSE178699: Vero E6, Huh-7, Calu-3, Caco-2, and HEK293+ACE2+TMPRSS2, each with three infected and three time-matched control libraries.
- GSE162038: Huh-7.5, three SARS-CoV-2 and three mock libraries.
- GSE197962: Calu-3, WT, Alpha, and Beta SARS-CoV-2 libraries with two time-matched uninfected libraries. The primary study-level contrast pooled the five infected libraries to avoid treating variant contrasts with a shared control as independent.
- GSE209750: A549-ACE2, three infected and three mock libraries.
- GSE335103: NCI-H23-ACE2, three infected and three time-matched uninfected libraries.

I also inspected four count sets that could not support inferential gene-level tests: GSE158298 (one library per condition), GSE237122 (one unselected and one infected library), GSE335103 HEK293T (one infected and one time-matched uninfected library), and GSE177537 (replicated infection conditions but only a day-0 comparator). These were used for effect direction only.

### Target–drug data

- PubChem CID 44205240 SDF for baricitinib identity.
- RCSB Chemical Component Dictionary ligand 3JW and PDB entries 4W9X, 4WSQ, 5L4Q, 5TE0, 6VN8, and 6WTO.
- UniProt canonical sequences Q2M2I8 (AAK1) and Q9NSY1 (BMP2K/BIKE).
- PRIDE PXD005336, including the baricitinib MaxQuant `proteinGroups.txt`, `peptides.txt`, run parameters, and the deposited dose-response table.

I searched PubChem BioAssay for AAK1 and baricitinib, but every intersecting record was ChEMBL-sourced. Those records were excluded under the task restriction; no ChEMBL-derived activity or target value is used here. I did not use Open Targets, DrugBank, DGIdb, STRING, KEGG, Reactome, BindingDB, Wikipedia, PubMed, Europe PMC, or the COVID-19 backing publication.

## Methods

### CRISPR screens

For each controlled contrast, raw guide counts were modeled with PyDESeq2 0.7.0 using a negative-binomial model, median-of-ratios size factors, a `~condition` design, Cook’s outlier handling, and Wald statistics. Positive log2 fold-change means that a guide was enriched in the infected survivor pool relative to its time-matched control, the expected direction for knockout of a pro-viral dependency.

Gene scores combined guide Wald statistics as a Stouffer score. Because guide multiplicity and screen-specific count noise matter, I calibrated the score empirically: for each gene, one million equally sized groups were drawn from the same contrast’s negative-control guides. One-sided positive p-values were adjusted across genes with Benjamini–Hochberg. Guides required `baseMean >= 10`, and genes required at least two usable guides.

Negative-control sets varied sharply: GSE178699 had 28 usable control guides, GSE209750 had 38, and the other primary fits had 984–994. The smaller sets make their empirical null less precise. PyDESeq2 also reported non-convergence of the parametric dispersion trend in several fits and used its mean-based fallback; those fits are retained, but this is a model limitation rather than a hidden quality filter.

The five GSE178699 cell-line contrasts were collapsed to one study-level evidence score. The other four studies contributed one contrast each. I then combined the five study-level scores with fixed-effect and DerSimonian–Laird random-effects calculations. These are evidence-score meta-analyses, not pooled biological effect sizes. I also ran leave-one-study-out and human-only sensitivity analyses.

For the unreplicated or baseline-only screens, I used median-ratio normalization and guide-level log2 fold-changes. I did not assign p-values to those data.

### Structural comparison

The PubChem baricitinib SDF and RCSB 3JW ideal SDF were standardized with RDKit and compared by formula, canonical SMILES, and InChIKey. The BIKE–baricitinib and AAK1 structures were aligned by protein sequence and Cα coordinates. I measured global and pocket Cα RMSD, mapped every BIKE residue within 5 Å of baricitinib to AAK1, and rigidly transferred the ligand into each AAK1 structure to identify steric close contacts. Ligand transfer is reported only as structural compatibility.

### Kinobead competition

From the MaxQuant protein-group table, I extracted AAK1 LFQ intensities at DMSO, 3, 10, 30, 100, 300, 1000, 3000, and 30000 nM and divided each by the DMSO LFQ value. I fit:

- a four-parameter logistic model; and
- a more parsimonious three-parameter model with the DMSO-normalized top fixed at 1.

The 95% intervals come from the fitted parameter covariance and a t distribution. They describe uncertainty of the nine-point curve, not biological replication. I also fit all 805 protein groups with complete positive LFQ values at all nine points, tested each curve against a constant model, applied Benjamini–Hochberg, and ranked curves with `q < 0.05` and `R² >= 0.8` by EC50.

Finally, I mapped the 38 AAK1-unique peptide sequences to the UniProt sequence and counted peptides within the experimentally crystallized AAK1 kinase construct, residues 29–345.

## Link 1: Is AAK1 a SARS-CoV-2 host dependency?

### Primary controlled contrasts

| Contrast | AAK1 guides used | Median guide log2FC | Positive guides | One-sided p | BH q | Positive rank |
|---|---:|---:|---:|---:|---:|---:|
| GSE178699 Vero E6 | 4 | +0.348 | 3/4 | 0.891 | 1.000 | 10,621 / 17,812 |
| GSE178699 Huh-7 | 4 | +0.053 | 4/4 | 0.0769 | 0.881 | 1,550 / 17,810 |
| GSE178699 Calu-3 | 4 | +0.167 | 3/4 | 0.701 | 1.000 | 10,953 / 17,794 |
| GSE178699 Caco-2 | 4 | −0.416 | 0/4 | 0.884 | 0.988 | 15,775 / 17,530 |
| GSE178699 HEK293+ACE2/TMPRSS2 | 4 | +0.157 | 3/4 | 0.357 | 0.716 | 8,897 / 17,812 |
| GSE162038 Huh-7.5 | 4 | −0.058 | 1/4 | 0.153 | 0.248 | 11,574 / 18,580 |
| GSE197962 Calu-3, pooled variants | 2 | +0.388 | 1/2 | 0.313 | 0.821 | 5,789 / 15,020 |
| GSE209750 A549-ACE2 | 5 | −0.042 | 1/5 | 0.758 | 1.000 | 11,345 / 18,458 |
| GSE335103 NCI-H23-ACE2 | 2 | −0.431 | 0/2 | 0.883 | 1.000 | 15,635 / 18,400 |

The exact values are in [aak1_primary_summary.tsv](../analysis/tables/crispr/aak1_primary_summary.tsv), with guide-level results in [aak1_guide_details.tsv](../analysis/tables/crispr/aak1_guide_details.tsv).

The three variant-specific GSE197962 fits were also null: AAK1 positive-direction q-values were 0.9995 for WT, 1.000 for Alpha, and 0.870 for Beta. They are shown in the figure but were not counted as independent studies because they share the same uninfected controls.

The result is not a consistent dependency:

- 0 of 9 primary contrasts had AAK1 at `q < 0.05`.
- Only 5 of 9 had a positive median guide effect; four were negative.
- The Huh-7 result is the best rank and smallest unadjusted p-value, but its median effect was small, its q-value was 0.881, and the independent Huh-7.5 screen was null.
- In HEK293, one AAK1 guide was positive and another was strongly negative, illustrating guide discordance rather than a coherent gene effect.
- The GSE197962 and NCI-H23 analyses had only two AAK1 guides above the abundance threshold, reducing power.

![AAK1 guide effects across controlled SARS-CoV-2 screens](../analysis/figures/aak1_crispr_contrasts.png)

### Study-level combination

The five study-level calibrated AAK1 evidence scores were +1.014, −0.501, +0.393, −0.695, and −1.179. Their fixed-effect combined score was:

- z = −0.433;
- one-sided p for pro-viral enrichment = 0.668;
- BH q = 0.899;
- heterogeneity `I² = 0%`.

The random-effects result was identical because the estimated between-study variance was zero. Leave-one-study-out one-sided p-values ranged from 0.458 to 0.839, so no single study hides a significant result. Excluding the nonhuman Vero E6 contrast changed the GSE178699 study score from −0.501 to +0.047 and remained null. See [study_meta_focus.tsv](../analysis/tables/crispr/study_meta_focus.tsv) and [aak1_leave_one_study_out.tsv](../analysis/tables/crispr/aak1_leave_one_study_out.tsv).

### Screen controls

The screens were capable of detecting strong host dependencies. ACE2 was FDR-significant in 6 of the 9 primary contrasts and ranked first in Calu-3, HEK293, and A549. Route-specific controls also behaved as expected:

- CTSL was strongly enriched in Vero E6 and Huh-7.5.
- TMPRSS2 was strongly enriched in Calu-3.
- AP2M1 was strongly enriched in Huh-7.5, while AAK1 was not.

The NCI-H23 screen had no FDR-significant genes and did not recover ACE2, so I treated it as low-quality. Removing it from the AAK1 meta-analysis still gave one-sided p = 0.458. Full quality metrics are in [controlled_screen_quality.tsv](../analysis/tables/crispr/controlled_screen_quality.tsv).

### Unreplicated and baseline-only screens

These data do not rescue the link:

- GSE158298 A549-ACE2 had no replicates. AAK1’s median effect was +0.592 at MOI 0.01 but its mean was −1.068 because of a discordant guide; at MOI 0.3 the median was −0.215.
- GSE237122 IGROV-1 had no time-matched uninfected control. All four AAK1 guides disappeared in both SARS-CoV-2 and HCoV-OC43 conditions, with the same median log2FC of −3.227. That pattern is consistent with general dropout or fitness selection, not a SARS-CoV-2-specific dependency.
- GSE335103 HEK293T had one infected and one control library; the AAK1 median was 0 with mixed guides.
- GSE177537 compared five SARS-CoV-2 conditions with day 0. AAK1 median effects ranged from −0.044 to −0.201, but ordinary fitness is confounded with infection.

### Disease–target conclusion

The public perturbation data do **not** establish AAK1 as a SARS-CoV-2 host dependency. The evidence is stronger than a simple association because it comes from controlled loss-of-function screens, but the result is negative or context-dependent. The weak Huh-7 trend could motivate a targeted experiment; it cannot support a general dependency claim.

The main unresolved possibilities are redundancy, cell-state specificity, long-term knockout adaptation, and low AAK1 guide abundance in some libraries. Public data do not contain the decisive experiment: acute AAK1 depletion or selective inhibition in infected primary human airway cells, multiple independent reagents, wild-type versus kinase-dead rescue, and direct viral-entry and replication readouts. AAK1/BMP2K/GAK combinatorial perturbation would also be needed to test redundancy.

## Link 2: Does baricitinib engage AAK1?

### Chemical identity

PubChem CID 44205240 and RCSB ligand 3JW had the same:

- formula: C16H17N7O2S;
- molecular weight: 371.426;
- InChIKey: `XUZMWHLSFXCVMG-UHFFFAOYSA-N`;
- canonical isomeric SMILES.

Thus the ligand in the structural records is the same baricitinib molecule. See [baricitinib_chemical_identity.json](../analysis/tables/baricitinib_chemical_identity.json).

### Structural evidence

An RCSB full-text search returned 18 entries matching AAK1 and three matching baricitinib. Their accession intersection was empty. The three baricitinib structures were:

- 4W9X: BIKE/BMP2K–baricitinib, 2.14 Å;
- 6VN8: JAK2–baricitinib, 1.90 Å;
- 6WTO: JAK2–baricitinib, 1.74 Å.

There is therefore **no public AAK1–baricitinib co-crystal in the searched RCSB release**.

The BIKE complex is direct structural evidence for a close homolog. Baricitinib had 19 protein contacts within 4 Å and 22 within 5 Å. RCSB reported ligand RSCC 0.961, RSR 0.066, occupancy 1.0, completeness 1.0, and no covalent linkage. The ligand’s geometry validation contained bond and angle outliers, so I rely on the density fit and observed contacts rather than treating the ligand geometry as ideal.

In the 4WSQ-A/4W9X-A alignment, AAK1 and BIKE were 77.6% identical over 299 aligned construct residues and 90.0% BLOSUM62-positive. Pocket conservation was higher:

- 18 of 22 BIKE residues within 5 Å of baricitinib were identical in AAK1;
- 21 of 22 were BLOSUM62-positive;
- pocket Cα RMSD across five AAK1 chains was 0.55–0.92 Å;
- BIKE Glu131, Gln137, and Cys133 had close polar contacts with baricitinib at 2.77, 3.03, and 3.15 Å; the corresponding AAK1 residues are Asp127, Gln133, and Cys129.

The four pocket differences included BIKE Ser63→AAK1 Ala58, Thr64→Ile59, Glu131→Asp127, and Tyr132→Phe128. A rigid transfer of baricitinib into the AAK1 structures still produced 1–5 atom pairs closer than 2.0 Å, depending on the structure. Local adjustment would be required. This is compatible with binding but is not a substitute for an AAK1 co-crystal. See [structure_compatibility.json](../analysis/tables/structure_compatibility.json).

### Direct AAK1 competition in human lysate

PRIDE PXD005336 contains a baricitinib Kinobead experiment using a four-human-cell-line lysate mix, eight baricitinib concentrations, a DMSO sample, and a PDPD control. The AAK1 MaxQuant protein group was unusually well identified:

- a single protein group, Q2M2I8;
- 41 peptides, 38 unique to AAK1;
- 46.4% sequence coverage;
- 25 peptides detected in DMSO;
- no reverse, contaminant, or site-only flag;
- 21 of the 38 unique peptide sequences map within AAK1 residues 29–345, and 12 of those kinase-domain peptides were detected in DMSO.

The last point confirms that the measured protein group includes the kinase domain. It does not prove that baricitinib binds that domain.

Relative AAK1 LFQ recovery was:

| Baricitinib | AAK1 LFQ / DMSO |
|---:|---:|
| 3 nM | 1.119 |
| 10 nM | 0.805 |
| 30 nM | 0.694 |
| 100 nM | 0.531 |
| 300 nM | 0.234 |
| 1 µM | 0.139 |
| 3 µM | 0.055 |
| 30 µM | 0.070 |

The four-parameter fit gave:

- competition EC50 = 69.0 nM;
- 95% interval = 26.7–178.4 nM;
- R² = 0.975;
- p = 2.07 × 10^-4 versus a constant model.

The more parsimonious three-parameter fit, with the top fixed at 1, gave EC50 = 80.0 nM, 95% interval 38.1–167.9 nM, and R² = 0.972. The extra top parameter was not justified (`p = 0.487`, ΔBIC = +1.24 for four versus three parameters). I therefore report both model estimates, 69 and 80 nM, rather than a single precise EC50.

![AAK1 baricitinib competition curve](../analysis/figures/aak1_baricitinib_dose_response.png)

The screen-wide control is important. Of 805 protein groups with complete positive LFQ values at all nine points, 21 passed `q < 0.05` and `R² >= 0.8` in my three-parameter analysis. AAK1 ranked first by EC50 among those 21. This ranking was calculated from the MaxQuant table and did not use the deposited “Target Classification” field.

Peptide-level data independently show depletion. The number of AAK1-unique peptides detected fell from 24 in DMSO to 19 at 100 nM, 16 at 1 µM, 7 at 3 µM, and 10 at 30 µM. Among peptides detected in both conditions, the median treated-to-DMSO intensity ratio was 0.574 at 100 nM, 0.043 at 1 µM, and 0.023 at 3 µM. See [baricitinib_aak1_binding.json](../analysis/tables/baricitinib_aak1_binding.json) and [baricitinib_AAK1_peptides.tsv](../analysis/tables/baricitinib_AAK1_peptides.tsv).

The deposited processed table reports an apparent Kd of 46.5 nM after a correction factor of 0.673. I do not treat that as a thermodynamic Kd. The independently reproducible quantities are the two Kinobead competition EC50 model estimates, 69 and 80 nM.

### What this measurement does and does not establish

It establishes strong evidence that baricitinib physically prevents AAK1 recovery by ATP-site-directed Kinobeads in human lysate. This is direct protein-level competition evidence and is much stronger than docking or a drug-gene correlation.

It does not establish:

- binding to purified AAK1 kinase domain;
- the binding pose in AAK1;
- catalytic inhibition of AAK1;
- a thermodynamic dissociation constant;
- biological replication of the dose response.

The experiment contains one raw-file series per dose, not biological replicates. The curve intervals therefore quantify fit uncertainty only.

### Target–drug conclusion

Baricitinib engagement of human AAK1 protein is supported by a well-identified, dose-dependent competition curve. The BIKE co-crystal and high AAK1/BIKE pocket identity independently make binding to the AAK1 kinase domain plausible. However, the strict kinase-domain claim remains one step beyond the direct data: none of the RCSB, PRIDE, or PubChem primary records examined contained an AAK1–baricitinib co-crystal, a purified-domain binding measurement, or a replicated AAK1 catalytic assay.

Baricitinib is also directly co-crystallized with JAK2. The best 6VN8 ligand instance had RSCC 0.981 at 1.90 Å, and 6WTO was solved at 1.74 Å. Thus baricitinib is not an AAK1-specific probe, and any antiviral or anti-inflammatory cellular effect cannot be assigned to AAK1 without AAK1-specific rescue or a selective comparator.

## Overall conclusion

The two links have different strengths:

1. **Disease–AAK1:** controlled loss-of-function screens do not show a reproducible AAK1 dependency. The link is unestablished, with one weak Huh-7 trend that does not survive multiplicity or replication.
2. **Baricitinib–AAK1:** direct competition of endogenous human AAK1 in lysate is supported, with independently fitted EC50 estimates of 69 and 80 nM. Binding to the AAK1 kinase domain is strongly suggested by a BIKE–baricitinib co-crystal and 18/22 identical pocket residues, but is not directly measured.

The full chain is therefore not established. The missing observations are an AAK1-specific SARS-CoV-2 perturbation with rescue and a direct purified AAK1 kinase-domain binding or structural measurement. A baricitinib antiviral effect, even if observed, would not fill either gap because JAK2 engagement is an independent and directly supported mechanism in the structural data analyzed here.

## Reproducibility

Key commands, run from `/app/analysis`:

```bash
PYTHONPATH=vendor python scripts/crispr_nb_analysis.py configs/crispr/<screen>.json --outdir tables/crispr --n-cpus 2
python scripts/crispr_simple_analysis.py
python scripts/crispr_meta_analysis.py
python scripts/chemical_identity.py
python scripts/structure_analysis.py
python scripts/baricitinib_aak1_binding.py
python scripts/map_aak1_peptides.py
python scripts/plot_crispr_aak1.py
```

The nine controlled-screen configurations are under `configs/crispr/`. Download URLs, byte counts, and SHA-256 hashes are in [download_manifest.jsonl](../analysis/logs/download_manifest.jsonl). Software versions are in [software_versions.txt](../analysis/logs/software_versions.txt). The principal machine-readable results are:

- [report_key_results.json](../analysis/tables/report_key_results.json)
- [aak1_primary_summary.tsv](../analysis/tables/crispr/aak1_primary_summary.tsv)
- [study_meta_analysis.tsv](../analysis/tables/crispr/study_meta_analysis.tsv)
- [baricitinib_aak1_binding.json](../analysis/tables/baricitinib_aak1_binding.json)
- [baricitinib_kinobead_screenwide_3pl.tsv](../analysis/tables/baricitinib_kinobead_screenwide_3pl.tsv)
- [structure_compatibility.json](../analysis/tables/structure_compatibility.json)
