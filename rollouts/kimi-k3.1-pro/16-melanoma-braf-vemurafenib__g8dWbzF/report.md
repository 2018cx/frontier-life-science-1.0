# BRAF V600E melanoma and vemurafenib: reconstruction of the evidence

This report separates **physical binding**, **cellular MAPK dependence**, **selectivity**, and **initial patient response**. Group association alone is not treated as causation, and an experimentally solved complex is not an affinity comparison. The analyses were performed on public raw or near-raw data; no curated target–disease–drug conclusion is used as a measurement.

**Conclusion at a glance.** In melanoma cell models, the evidence establishes a genotype-enriched BRAF/MAPK dependency and a coherent vemurafenib perturbation phenotype, alongside direct crystallographic drug engagement of BRAF. Direct public data **do not establish V600E-selective binding affinity** and **do not directly measure initial patient tumour response**. Those two observations need the experiments specified below.

## Evidence ledger

| Link | Evidence actually obtained | Grade | Remaining gap |
|---|---|---|---|
| V600E and BRAF/MAPK dependence in cutaneous melanoma models | Independent CRISPR gene-level and barcode-count analyses; mutant-associated BRAF depletion with perturbed-gene, patient, QC and raw pDNA controls. | **Perturbation with controls, independent raw-count convergence; controlled association.** Not yet an isogenic causal demonstration. | No allele-selective V600E versus WT rescue matched for genetic background; no p-MEK/p-ERK rescue experiment; heterogeneity and engineered background remain. |
| Vemurafenib binds BRAF kinase | Experimental X-ray coordinates for the chemically confirmed ligand in the V600E BRAF kinase construct; measured pocket contacts and electron density quality records. | **Direct physical measurement of an engineered co-crystal.** | A crystal pose is not affinity or occupancy in a cell; important crystallization substitutions and missing residue 600 in the ligand-bearing chain limit native-state interpretation. |
| BRAF binding is V600E-selective | Only cell-phenotype contrast: PRISM viability and a small independent RNA-output experiment show mutant-enriched responses; no matched mutant/WT binding affinity was reconstructed. | **Prediction + controlled phenotype; selectivity of binding is unmeasured.** | Same-state endogenous ligand occupancy and equivalent WT/V600E Kd/Ki/enzymatic potency measurements are missing. |
| Engagement explains initial tumour shrinkage | Engagement plus suppression of BRAF/MAPK outputs and viability is a consistent mechanism, not an observed patient response. | **Inductive inference across independent methods; no direct clinical measurement.** | No patient lesion trajectories, early on-treatment biopsies, matched genotype or clinical response annotations were analyzed. |

## 1: Disease–target and MAPK dependence

### Data and exact mutation-to-screen mapping

I used DepMap **24Q2** (Figshare article `25880521`; MAF file ID `46500373`, `CRISPRGeneEffect` file ID `46489063`). The exact BRAF MAF columns `Protein_Change`, alleles and `Tumor_Sample_Barcode` were parsed rather than relying on convenient BRAF labels. Calls were enrolled only when `Protein_Change == "p.V600E"`. These were joined to model IDs through `OmicsProfiles.csv`, restricted to **WES/WGS**, and then `Model.csv`. The observed V600E allele encodings were A>T (158 calls) and CA>TT (one call). The 66 `OncotreePrimaryDisease=Melanoma` models contain 45 V600E and 21 without that exact call. Six other BRAF calls exist in the latter group. **No-call is not proof of WT.**

`CRISPRGeneEffect.csv` provides Chronos copy-number corrected, screen-quality corrected effects scaled so median common essentials are approximately −1 and nonessentials approximately 0. The release's method and controls are in `/app/data/depmap_README.txt`. Primary analysis used `dependency_analysis.py` (one-sided Mann–Whitney U, gene-targeted contrast), `control_gene_contrast.py` (expanded gene controls), and patient aggregation over `PatientID`.

### Primary dependency contrasts

| Knocked-out gene, V600E vs non-call melanoma | V600E median | Other median | Median difference | One-sided p |
|---|---:|---:|---:|---:|
| **BRAF** | −1.1586 | −0.2046 | **−0.9539** | 1.2490×10⁻⁶ |
| MAP2K1 | −0.3379 | −0.0518 | −0.2861 | 7.7024×10⁻⁶ |
| MAPK1 | −0.7999 | −0.5437 | −0.2563 | 0.00862 |
| MAP2K2 | −0.2415 | −0.1599 | −0.0816 | 0.08645 |
| KRAS | −0.3032 | −0.3309 | +0.0277 | 0.4344 |
| RAF1 | −0.0371 | −0.4487 | +0.4116 | ≈1 |
| NRAS | −0.2024 | −0.5540 | +0.3516 | ≈1 |
| ARAF | +0.2255 | +0.2029 | +0.0225 | 0.7755 |

All groups are 45 versus 21. Only 7/66 processed models have an empty `EngineeredModel` flag (all seven V600E); there is therefore no adequate empty-flag-only noncall comparison. Patient collapsing, rather than pretending all derivatives are independent, is used as the robust sensitivity analysis. This also cautions that lots of non-isogenic and engineered models remain. Patient-median collapsing yields BRAF −1.1640 (38 V600E patients) versus −0.1936 (20 non-call patients), median-based one-sided Mann–Whitney p=2.6649×10⁻⁷. At BRAF effect <−1, 29/45 versus 4/21 models are depleted; at <−0.5, 42/45 versus 6/21. This is **strong enrichment but not universal or exclusive dependence**. MAP2K1 and MAPK1 depletion corroborate the MAPK-axis consequence; stronger at BRAF itself than at these downstream genes. RAF1, KRAS, NRAS and ARAF do not replicate the selective depletion pattern, making wholesale “MAPK-gene essentiality” insufficient as an alternative explanation.

The entire 18,443-gene matrix was also analyzed using observed group observations per gene (`dependency_whole_matrix_rechecked.py`), thereby explicitly avoiding invalid ranks from NaNs. BRAF has BH q=0.02222 among 17,787 adequately observed genes; in the 17,109 genes fully observed in all 66 models, BRAF has the largest median-depleting group difference. That genome-wide scan is exploratory and one-sided; the prespecified gene contrasts above plus the independent counts below are primary.

### Independent reconstruction from individual guide reads

I downloaded **AvanaRawReadcounts.csv**, verified its complete 1,019,613,378-byte length, archive MD5 `c902ca420f421d78e95c878eb05f1a57`, and computed SHA256 `d813e2b4a53cd20528bc21b83ccfc0908f3bef710c0e47b7d6f2decb039d3c75`. The correct `ScreenSequenceMap` file ID is 46500445 (MD5 `ea12e7e4cde538b602254aec49f07cc3`). Superseded/incomplete transfers were excluded.

`raw_guide_analyze.py` retains four explicitly mapped `BRAF (673)` guides, QC-passing terminal Avana screens at day 21, computes log2(CPM+1) relative to each screen's matching pDNA Batch, and then centres each screen by nonessential-guide medians. The guide map's multiple-alignment rows were kept explicit and not silently averaged into genes. Four BRAF guides are averaged per replicate sequence, then collapsed by screen/model/patient so thousands of columns do not create false independent n.

| Raw guide comparison | V600E n | Other n | V600E median | Other median | One-sided p |
|---|---:|---:|---:|---:|---:|
| Screen-collapsed | 45 | 20 | −2.3604 | −0.4159 | 1.4114×10⁻⁶ |
| Patient-collapsed | 36 | 19 | −2.0836 | −0.4151 | 1.8416×10⁻⁶ |
| Replicate-collapsed (secondary, not secondary n) | 85 | 38 | −2.1383 | −0.3494 | 5.7707×10⁻¹¹ |

As a control, across 2,107 terminal Avana screens, per-gene nonessential means have a near-zero typical centre (median of screen medians −0.0242); 1,224 common-essential genes have screen-median mean −1.1099. Therefore BRAF depletion is large on the empirical positive-control scale rather than a normalization artefact. Some V600E exceptions remain (ACH-002461 replicate-averaged raw effect +1.1683), and these raw counts contain non-isogenic and engineered derivatives of the same patient line.

**Grade:** BRAF perturbation with appropriate measured-gene, lineage, patient, QC and raw-guide controls; independently reproducible. An additional direct allotype-specific V600E murine/human lineage experiment would be necessary to infer that V600E itself, rather than linked genomic/cell-line background, is sufficient and necessary. Across all raw model names this is dependency **in cutaneous melanoma cell models**, not a new demonstration of melanoma initiation or in-vivo patient necessity.

## 2: Principal target–drug direct measurement

### Chemical identity independently checked

PubChem **CID42611257** was obtained only for chemical identity/SDF. Its formula is C23H18ClF2N3O3S (33 non-hydrogen atoms). RCSB chemical component **032** has the same formula and chemical structure; the actual coordinate file atom elements and 33 atoms were parsed. This supplies the exact-compound identity without importing a drug–target activity claim.

### 3OG7 experimental complex, and what it cannot show

The original **3OG7** coordinate PDB and validation XML were both read programmatically (`structural_analysis.py`). The coordinates were also re-fetched and hash-verified identical.

* X-ray resolution 2.45 Å; Rwork=0.2125, Rfree=0.2575; global Fo–Fc correlation 0.938.
* The unique `032` ligand has RSCC=0.965, RSR=0.066 and occupancy 1.0, a high-quality supported ligand density.
* Close interatomic contacts calculated from coordinates include Cys532 N–ligand N03 3.019 Å, Asp594 N–N27 2.720 Å and Gly596 N–O29 2.586 Å. Other close-contact residues include Thr529, Phe583 and Phe595. Those are protein-pocket geometries, not docking scores.
* The deposited construct's sequence contains Glu600 in both chains. However, residue 600 is explicitly unobserved in the ligand-bearing chain A (`REMARK 465 GLU A 600`); chain B has observed GLU600 but is not the ligand-contact chain. The crystal unit is declared **monomeric**, and many kinase-domain substitutions are listed as engineered. This is direct evidence of engagement in an isolated engineered construct, **not** proof of native basal or RAF-dimer conformations in a tumour cell. The Glu600 density was explicitly checked rather than inferred from the complex title.

A negative counterexample to exclusivity comes from **4RZV**: the same exact 33-atom ligand has X-ray-supported coordinates in a BRAF **Val600** construct at 2.99 Å; per-ligand RSCC=0.956/0.929 and RSR=0.077/0.088. This construct has R509H and further substitutions and therefore cannot yield a clean WT affinity estimate. The existence of this structure nevertheless **falsifies exclusive binding to observed V600E only**. Searching raw coordinates by `nonpolymer_comp_id=032` returns 3OG7, 4RZV and 5HES; the 5HES coordinate header identifies a different kinase (MLTK/ZAK). This is an off-target structural existence example but not a quantitative selectivity panel.

**Grade:** direct co-crystal engagement; **not binding selectivity**. No matched WT/V600E Kd, Ki or equivalent-kinase-state potency ratio was measured in this analysis. To claim selective binding, WT and V600E proteins would need the same post-translational and oligomeric state and comparable assay conditions. Equilibrium affinity should be checked by an orthogonal biophysical method with suitable no-binding/reference compounds; occupancy in native-containing cells should be linked to suppression of p-MEK/p-ERK before the distinction should be called “selective affinity.”

## 3: Independent Vemurafenib perturbation: response proxies and output

### PRISM cell viability with matched-line and assay controls

I used the **PRISM Public 24Q2** viability LFC-collapsed matrix (Figshare `25917643`). Compound identity was selected only by exact `VEMURAFENIB` name to retrieve its precise treatment identifier `BRD-K56343971-001-10-6`, at **2.5 µM, five days**. The screen metadata documents triplicate dosing and per-plate vehicle DMSO normalization, log2 LFC batch correction (ComBat), then median collapsing passing replicates. `prism_vemurafenib.py` applies the exact-V600E WES/WGS join described above and does not use a target/activity table as an effect estimate.

| V600E response comparison | V600E n | Other n | V600E median | Other median | V600E mean | Other mean | One-sided p |
|---|---:|---:|---:|---:|---:|---:|---:|
| Melanoma model | 31 | 12 | **−1.5729** | −0.1173 | −1.5632 | −0.2772 | 3.7444×10⁻⁴ |
| Melanoma patient | 30 | 12 | **−1.6164** | −0.1173 | −1.5591 | −0.2772 | 3.5870×10⁻⁴ |
| All lineages (secondary, lineage-confounded) | 48 | 516 | −1.2472 | −0.04248 | −1.1972 | −0.08620 | 2.2780×10⁻¹² |

LFC <−1 was observed in 21/31 V600E melanoma lines and 2/12 non-call melanoma lines. The same-profile bortezomib assay positive control has median −4.1718 in 561 cells. This bounds interpretation relative to a broad cytotoxic perturbation; it does not establish target-selective apoptosis.

**Contrary evidence is retained.** V600E A2058 is −0.0442 and COLO-783 +0.3413, so genotype does not guarantee sensitivity. Non-call CJM −1.7239 and IGR-1 −1.3559 are strongly responsive, so no-call is not “insensitive/WT.” Barcode competition confers a population-level growth/availability effect; these log2 values should not be over-interpreted as pure drug killing, lesion volumes, or IC50.

### Four-line raw STAR count perturbation

GEO **GSE188469** provides STAR raw count matrices (`ReadsPerGene.out.tab`) with two treated and two equivalent-volume 0.2% DMSO control replicates per line at **2 µM** vemurafenib. MaMel21 and MaMel63a denote the V600E-positive samples; SBcl2 and WM3438 the BRAF-WT samples. `parse_geo_counts.py` counts actual Ensembl IDs from raw per-sample tables (four melanoma lines at 18 and 24 h); 18 h is not pooled into 24 h effects.

To independently repeat the key calculation, `rnaseq_primary_recount.py` estimates median-of-ratios scale factors from all samples and calculates **mean treated log2(normalized count+1) minus mean DMSO log2 count for each individual peer line**. This is preferable to treating four GSMs of the same genetically identical line as four lines. The principal 24 h table is `/app/analysis/rnaseq_effects_final.csv`; its seven readouts are *DUSP6, DUSP4, DUSP5, ETV4, ETV5, SPRY2, SPRY4*, established MAPK-output controls for the mechanistic hypothesis rather than evidence obtained from an activity/target database.

| 24 h drug-minus-DMSO log2 contrast | V600E MaMel21 | V600E MaMel63a | WT SBcl2 | WT WM3438 |
|---|---:|---:|---:|---:|
| Seven-gene mean | −2.6179 | −4.6020 | +0.6765 | +0.3031 |
| DUSP6 | −3.4401 | −6.7368 | +0.9096 | +0.5834 |
| SPRY4 | −3.3011 | −6.1830 | +1.0529 | +0.3401 |
| DUSP4 | −2.1986 | −3.0789 | +0.6278 | +0.1666 |
| DUSP5 | −1.4882 | −2.6291 | +1.1910 | +0.9857 |
| SPRY2 | −1.9475 | −4.0078 | +0.7176 | +0.0811 |
| ETV4 | −3.3824 | −5.3604 | +0.2024 | +0.0840 |
| ETV5 | −2.5678 | −4.2182 | +0.0346 | −0.1191 |

Every one of the seven expected outputs is lower in both mutant lines. In contrast, the large-reference DUSP6 normalized means in MaMel21 are 670.50, 717.65 DMSO and 76.89, 51.60 drug; in MaMel63a they are 7514.51, 7688.74 DMSO and 71.36, 69.21 drug. Those five- to hundred-fold within-peer differences anchor the sign independently of the log2 summary. Each of the six sample-allocation permutations within a 2-drug/2-DMSO group was enumerated: the lower observed mutant contrasts attain the minimum two-sided p of 1/3. With two independent mutant versus two WT peer lines, even complete separation has two-sided rank p=0.333. **Accordingly I do not declare a statistically confirmed genotype interaction, nor claim genome-wide transcriptional perturbation significance.** The small four-line experiment strongly agrees with the differential-response hypothesis and provides a matched molecular control, but is not sufficient as a stand-alone genotype test.

## Joint interpretation and what remains uncertain

The **independent convergence** is unusually useful because the observations have different failure modes: raw sgRNA reads do not directly depend on a structure record; high-density viability replicates do not subsume individual RNA outputs; physical co-crystal density does not derive from barcode growth. Together they make BRAF/MAPK engagement a strong mechanistic explanation of the observed V600E-enriched model response—not mere genotype–phenotype correlation.

Yet a target-selective clinical chain would need all of the following direct tests:

1. **Isogenic variant test:** replace V600E with WT in the same melanoma background (and reciprocal V600E knock-in), with baseline RAF-complex state and p-MAPK measured. A resistant-BRAF/target rescue plus appropriate drug-free vehicle and kinase-dead or off-target controls is needed for perturbational causation.
2. **Matched affinity and native engagement:** comparable purified WT/V600E preparations, same monomer/dimer state and ATP conditions, plus matched direct quantitative binding or cell-free inhibition. The structures demonstrate that both V600E-sequence and Val600 engineered constructs have solved co-crystal poses, so added affinity or free-energy computation would not itself establish preference.
3. **Causation in clinical response:** pretreatment V600E genotype, quantitative immediate drug exposure/occupancy (and ideally BRAF-dependent p-MAPK in treatment-naive on-drug biopsies), and contemporaneous RECIST-type lesion measurements matched across time. No such clinical direct observation was reconstructed. Hence the **initial tumour-response link remains unmeasured rather than being promoted to “causal proven.”**

The published triplet is a reasonable hypothesis and strong model-level mechanism here, but **binding engagement ≠ selective affinity**, and **cell response ≠ initial human tumour response**. Those are substantive limits, not exposition caveats.

## Reproducibility

All inputs are under `/app/data/`, and code plus successful intermediate outputs under `/app/analysis/`. The primary values can be revalidated by `python /app/analysis/final_summary_checks.py` (writes `/app/analysis/final_summary_checks.log`).

| Script | Successful output and check |
|---|---|
| `dependency_analysis.py`, `control_gene_contrast.py` | `dependency_contrasts.csv`; `depmap_braf_effect_annotated.csv`; `control_gene_contrast.log` |
| `dependency_whole_matrix_rechecked.py` | `dependency_whole_matrix_rechecked.csv` (the rechecked observed-value scan; exploratory `dependency_whole_matrix.csv` is not cited for its original ranking) |
| `raw_guide_analyze.py` | `raw_braf_sequence_means.csv`; `raw_braf_contrasts.csv`; `raw_guide_analyze.log` |
| `prism_vemurafenib.py` | `prism_vemurafenib_profiles.csv`; `prism_vemurafenib_contrasts.csv`; `prism_vemurafenib.log` |
| `parse_geo_counts.py`, `rnaseq_primary_recount.py` | `gse188469_counts_matrix.csv`; `rnaseq_effects_final.csv`; `rnaseq_core_signature.csv`; `rnaseq_primary_recount.log` |
| `structural_analysis.py`, `find_structure_5hes.py` | `structural_analysis.log`; `find_structure_5hes.log` |

No PubMed/Europe PMC mechanism conclusion, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome curated association, ChEMBL target/mechanism/activity lookup, BindingDB, Wikipedia or chat-assistant claim was used as the evidentiary link. Only archive metadata (release field definitions, genotypes and documented treatments), raw/derived measurements and structural observations were admitted. Exploratory transfers and auxiliary model/curve fits that failed or were inadequately quality-controlled were not promoted to support any conclusion.
