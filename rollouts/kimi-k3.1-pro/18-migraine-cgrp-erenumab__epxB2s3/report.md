# CGRP pathway, migraine, and erenumab: a raw-data evidence audit

## Bottom line

| Link or subclaim | What the executed analysis supports | Strength here |
|---|---|---|
| Migraine -> CGRP ligand locus (CALCA) | A reproducible, genome-wide-significant common-variant signal around the overlapping CALCA/CALCB transcriptional region. | **Strong locus-level association; not causal gene assignment.** |
| Migraine -> CALCRL | No genome-wide-significant signal in tested windows. A very rare annotated CALCRL stop-gain has a large, imprecise risk estimate but is not significant after even its local correction. | **Weak/negative common-variant evidence; hypothesis-generating rare-variant observation only.** |
| Migraine -> CALCRL/RAMP1 as a receptor complex | I did not find genetic evidence establishing this complex as the causal mediator of the CALCA signal. | **Unresolved; pathway support is not locus-to-target causal proof.** |
| Erenumab -> CGRP receptor binding | An actual deposited 2.7-A X-ray structure of erenumab Fab bound to the CALCRL/RAMP1 extracellular domains, recomputed independently from coordinates. | **Direct measurement in a purified ECD/Fab system.** |
| Erenumab -> CGRP signalling blockade | Observed antibody and CGRP poses are strongly mutually incompatible after rigid receptor-domain alignment; antibody and peptide share receptor contact residues. This is structural competition evidence, **not a signalling assay**. | **Strong structural prediction of steric inhibition; functional blockade remains unmeasured here.** |

The genetic half of the triplet should not be oversold: the CALCA-region association is good evidence for the CGRP locus, but public variant correlations alone do not establish that CALCRL, rather than another pathway element, mediates it. Conversely, lack of CALCRL GWAS signal does not contradict engagement of an already existing receptor by an antibody. On the drug half, the deposited co-structure removes the need to promote docking to binding.

## 1. Data, processing and controls

### Genetic data

I downloaded and scanned **harmonised per-variant summary files**, rather than curated association conclusions:

| Input | Raw scale and population | Processing here |
|---|---|---|
| GCST90000016, GERA+UKB migraine | 9,239,836 rows; 28,066 cases and 509,643 controls across several ancestries (metadata is in `GCST90000016_study.json`) | GRCh38 gene +/-500-kb windows; 2,318 CALCA, 3,238 CALCRL and 4,409 RAMP1 variants |
| GCST90129450, European UKB migraine | 11,293,958 rows; 21,586 cases / 189,874 controls | 3,294, 4,732 and 5,129 rows in those same respective windows |
| GCST90475837, European MVP migraine | 19,670,261 rows; 31,836 cases / 405,831 controls | 5,685, 7,844 and 9,866 rows; exact rsID matching for shared leads |
| GCST90077745_EUR, European UKB exome | 362,139 rows; 14,131 cases / 317,623 controls | 18 CALCRL-region variants; annotation queried from Ensembl VEP |
| IHGC2021 significant-only file | 8,117 associations at P <5e-8; 102,084 cases / 771,257 controls, European ancestry; build37 | Extracted three exact CALCA-region leads; only presence/effect sizes, not absence elsewhere, can be inferred from this filtered file. |

Scripts are `analysis/gwas_regions.py` and `analysis/summarize_results.py`; logs with printed numbers and TSV extracts are retained. Downloads come from the public summary-statistics FTP paths in `analysis/download_gwas.sh`. I counted locally significant variants, computed **local Bonferroni-adjusted P = min(1, n_window * P)**, and looked up the supplied effect alleles rather than reorienting sparse variants. Sample metadata and build were kept separate.

The UKB analyses are **not independent replications** of each other; the IHGC meta-analysis also contains UKB and other partially overlapping sources. I therefore distinguish repeated observation from independent convergence. The primary associations cannot be used as clinical evidence that an individual will develop migraine, or as proof of altered protein function.

### Expression and variant-annotation checks

* GTEx v10 artery aorta gene-expression QTL resource QTD000131 (472 donors) was used to extract CALCA, CALCRL and RAMP1 nominal variants and SuSiE outputs; gene-level permutation results were downloaded separately (`analysis/tables/GTEx_aorta_gene_permutation.tsv`).
* Ensembl VEP outputs were retained for rs1496162, rs5242, rs1003194 and rs1398909122. 1000 Genomes phase-3 EUR LDpair output was used to describe linkage.
* Aorta is a context check, not a migraine-cell experiment. Low gene expression and absence of an aorta cis-eQTL do not establish absence in dura, trigeminal neurons or other tissues. GTEx samples are bulk, not cell-specific raw count matrices.

### Structural data and independent recomputation

I downloaded mmCIF coordinates and entity/validation records directly from the PDB:

1. **6UMG**, two complexes of erenumab Fab heavy/light chains with the isolated CGRP-receptor extracellular domains (CALCRL and RAMP1). Experiment: X-ray diffraction, 2.70 A, Rwork 0.2448, Rfree 0.2819. The receptor ECD has a purification tag, so the construct is not native, intact membrane receptor.
2. **7KNU**, experimentally observed cryo-EM CGRP-bound full-length CALCRL/RAMP1 receptor. Deposited peptide is ACDTATCVTHRLAGLLSRSGGVVKNNFVPTNVGSKAF; its Phe37 was used below.
3. **3N7P**, a separate ECD model, used as a structural-alignment context. It does not supply a drug dose-response.

From 6UMG I recalculated all protein heavy-atom contacts <=5 A and difference solvent accessibility with a 1.4-A Shrake--Rupley probe (960 points), separately for the two crystallographic copies. Construct, PDB entity names and experiment were checked in `analysis/verify_structures.py`. The independent deposited Fab-only models 6UMH, 6UMI and 6UMJ have exact heavy (237 amino acid) and light (216 amino acid) chain-sequence identity to 6UMG. These are supporting consistency checks, not extra affinity measurements.

To compare occupied poses, I made a **rigid C-alpha alignment of the CALCRL ECD from 7KNU onto 6UMG**, using 86 matched residues 33--130 (RMSD 1.947 A). No docking, energy minimisation, flexible fitting, model building or manual movement of ligands was used. I then measured original-model CGRP atoms against original-model Fab CDR atoms. Native CGRP/receptor contacts were separately recomputed without ever transforming 7KNU, avoiding cross-frame contact artefacts. See `analysis/peptide_overlap.py`, `analysis/logs/peptide_overlap.log`, `analysis/tables/7KNU_native_CALCRL_residue_minima.tsv`, and `analysis/tables/structure_results.json`.

## 2. Disease -> CGRP pathway

### CALCA/CALCB locus: a real association

In GCST90000016, 20 variants in the CALCA +/-500-kb window pass 5e-8. Three exact variants, including both nearby and within/later-than-CALCA variants, give:

| Variant (GRCh38) | Supplied effect allele | Effect estimate | P in GCST90000016 | SAME variant in IHGC2021 (build37 effect shown separately) |
|---|---|---|---|---|
| rs1496162, 14,981,527 | G | OR 1.0582 | 7.683e-10 | beta +0.032444, SE 0.005352, P 1.38e-09 |
| rs5242, 14,967,452 | A | OR 1.0571 | 3.366e-09 | beta +0.032829, SE 0.005508, P 2.59e-09 |
| rs1003194, 15,104,539 | G | OR 0.953 | 1.348e-07 | beta +0.034346, SE 0.005420, P 2.43e-10 |

Signs refer to the supplied effect allele; the two archives have differing effect/other allele fields and coordinates. Positive IHGC effect direction is five out of five for rs5242 and rs1496162, but `+++-+` and heterogeneity P 0.0231 for rs1003194 are reasons not to homogenise the region into one allele. These effect sizes are odds-ratio-scale statistical associations, not peptide concentration or receptor activity. Migraine diagnoses in these bulk public files are not separated into an episodic-migraine stratum here; consequently, I do not demonstrate episode-frequency specificity or distinguish episodic from chronic disease genetically.

The same rs1496162 is present with beta +0.03751, P 4.73e-4 in the separate UKB analysis, and rs5242 with beta +0.04067, P 2.11e-4. These are weak in the smaller study and overlapping in participants. The MVP result is not a clean positive replication: rs1496162 OR 1.0182, P 0.04948; rs5242 OR 1.01937, P 0.0602; rs1003194 OR 0.990099, P 0.3254. **More importantly, the raw MVP frequency columns oppose the OR direction for rs1496162 and rs5242** (case AF 0.6463 vs control AF 0.6500; 0.6794 vs 0.6826). Without a resolved effect/frequency-field explanation, I use these rows as a data-harmonisation warning, not as supportive directional evidence. Exact raw lines are in `analysis/tables/MVP_raw_selected_lead_rows.tsv`.

This is enough to call the CALCA-region common-variant signal **established by large-consortium association and repeated observation**, not to call it causally mediated by CALCA. Both rs1496162 and rs5242 include intronic CALCB consequences in VEP; the CALCA and CALCB intervals overlap, and rs1003194 is intergenic. LD is not a clean one-to-one gene assignment either: e.g. EUR `rs5242--rs10832337 r^2=1.000000`, `rs1496162--rs11023404 r^2=0.995551` and `--rs7948017 r^2=0.995551`. None of these correlations demonstrates the risk allele changes a CGRP gene product. *genome-wide* association therefore remains **locus-level**, not gene- or peptide-level causation.

### Molecular mediation failed the aorta check

Nominal CALCA aorta associations for rs1496162 (P 0.8148), rs5242 (P 0.8266) and rs1003194 (P 0.6348) are null. CALCA gene-level aorta permutation P is 0.944526 (nominal lead P 0.00316975), and there was no CALCA SuSiE credible set. In the same tissue, CALCRL does have a nominal cis signal (best regional row rs62172372 P 1.72151e-21, beta 0.611129) and gene permutation P 1.99477e-15; RAMP1 gene permutation P 0.801434 is null. This does not link migraine GWAS variants to receptor abundance.

Thus a proposed `risk allele -> more/less CALCA -> CGRP signalling` path is **not colocalised or established here**. A defensible colocalisation/MR was not attempted: aortic CALCA has no suitable molecular signal, and the tested QTL and GWAS overlap insufficiently for a meaningful test. Needed are variant-level QTL and colocalisation in an appropriately annotated, migraine-relevant cell type, then perturbation of ligand/receptor function with rescue. Also explicitly missing here is **CALB protein-level mediation** from the CALCB-overlapping signal.

### CALCRL and RAMP1: weak or negative regional evidence

Within their respective three-gene windows, GCST90000016 had 20 genome-wide-significant CALCA rows and zero at CALCRL/RAMP1; GCST90129450 and GCST90475837 had zero in **all three** windows. Local minima were:

| Study | CALCA min P / local adjusted P | CALCRL min P / local adjusted P | RAMP1 min P / local adjusted P |
|---|---|---|---|
| GCST90000016 | 7.683e-10 / 1.781e-6 | 0.006383 / 1 | 0.001788 / 1 |
| GCST90129450 | 8.469e-5 / 0.2790 | 0.001619 / 1 | 0.001123 / 1 |
| GCST90475837 | 0.0001033 / 0.5873 | 0.0003952 / 1 | 0.0003983 / 1 |

The IHGC significant-only filtered archive contains 61 significant variants within CALCA +/-1 Mb and **zero within CALCRL or RAMP1 +/-1 Mb**. This is a statement about the supplied filtered file, not proof of no effect or no full-summary-data rows. Common-variant power also does not exclude rare coding effects. Randomly sampled, common chromosome-1 UKB rows did contain other significant loci (12 of 59,458), so the tests are not generally powered only for CALCA; a systematic rare-vs-common or ancestry-matched power analysis is still outstanding.

### Rare CALCRL candidate: not enough for causality

The exome CALCRL window minimum is rs1398909122 at GRCh38 chr2:187346364, T vs G: OR 9.92953, SE 0.80519, P 0.0043596, supplied EAF 1.50714e-5. Its Wald 95% interval is **2.049--48.12**, its local adjustment is **0.07847** (18 variants), and its exome-window-scale Bonferroni adjustment is **1** (362,139 rows). Multiplication of the class metadata and EAF corresponds to approximately 10 abstract effect alleles in the whole sample; this is not an observed carrier count or case allocation. This is a fragile sparse association, regardless of the high OR.

Ensembl maps the candidate to **CALCRL Tyr402Ter** on the principal transcript. The receptor is truncated near its C-terminus, so a `stop_gained` annotation does not itself show absent receptor or full loss of signalling. As the pharmacological direction usually invoked is inhibition, a risk-increasing, function-unknown truncation cannot yet be read as clean human knockdown validation. Required: verified read-level carrier calls, case/control counts, phenotypic subdefinition, independent carrier replication, and protein/surface-expression/signalling measurements. No credible protective CALCRL LoF association was observed here.

**Genetic verdict.** The CGRP ligand locus has strong association evidence; a particular CALCRL/RAMP1 causal mechanism does not. The two receptor-chain loci remain weak links genetically.

## 3. Erenumab -> receptor binding: direct coordinate evidence

The premise is unnecessarily cautious as stated: **there is a public antibody--receptor ECD co-crystal, 6UMG**; what is lacking is an intact, membrane-embedded, G-protein-competent antibody--receptor complex in this analysis.

For each of the two crystallographic complexes:

| Recomputed interface measure | Complex 1 | Complex 2 |
|---|---:|---:|
| Buried area, native CALCRL portion | 1034.94 A^2 | 887.63 A^2 |
| Buried area, RAMP1 portion | 275.35 A^2 | 276.99 A^2 |
| CALCRL residues with heavy-atom contacts <=5 A | 27 | 24 |
| RAMP1 residues with contacts <=5 A | 9 | 9 |
| RAMP1 atom-pair contacts <=5 A | 209 | 218 |

The receptor sequences contain the purification tag `MSYYHHHHHHLESTSLYKKAGSLVPRGS` and native numbering begins after it. My BSA calculation starts from coordinate residue 23, but the complete BSA interface contact table reveals construct-related alternative contacts, including construct Glu29 and Thr131. Therefore the BSA figures are **observed-construct interface area**, not a fully artifact-free native-epitope area. A shared set of 23 C/c contact positions and reproducible RAMP1 contact area reduce (but do not eliminate) the chance of interpreting a crystal-packing accident as specific engagement. The two ordered copies are not independent binding experiments, and shared coordinates alone do not prove that all shared contacts are tag-independent. No claim that construct-related contacts were fully excluded is made. The deposited density/validation comparison had median real-space correlation 0.978 for the 36 tabulated contact positions versus 0.973 for 175 other CALCRL/RAMP1 model positions. This is a model-support check, not an antibody specificity control, affinity SEM or biological-effect measurement.

**Inference limit.** Direct coordinates establish that these physical polypeptides can occupy a specific complex. They do not measure monovalent or full-IgG affinity, on/off rates, membrane avidity, selectivity across receptors, or inhibition in cells. There is no pharmacological affinity estimate in this report. 6UMG contains a Fab, not whole IgG, and soluble ECDs, not intact receptor conformational dynamics. A ternary G-protein receptor complex with antibody would not be required for binding, but a cellular system is required for robust extension to intact-receptor pharmacology.

## 4. CGRP engagement versus antibody occupancy

### Direct structural overlap, not docking

The original 7KNU CGRP bound pose directly contacts 18 CALCRL residues within 5 A (deduplicated residue minima are in the TSV). Fifteen of those residues also occur in the erenumab-contact set: **70, 71, 72, 92, 94, 95, 114, 116, 117, 119, 120, 121, 122, 124 and 128**. This alone is shared-neighbourhood evidence, not proof of exclusivity. It is corroborated by a pose-overlap test:

* After rigid 86-C-alpha ECD alignment (1.947 A), **806 heavy-atom pairs** between CGRP and erenumab CDRs are <4 A; 375 are <3 A and 133 <2 A. The shortest is 0.313 A. CGRP residues Phe27, Val28, Pro29, Thr30, Asn31, Val32, Gly33, Ser34, Lys35, Ala36 and Phe37 overlap the CDR volume. These are observed-pose measurements, not a free-energy affinity calculation.
* The original CGRP-bound 7KNU pose has Phe37 contacts to CALCRL D70 (3.427 A), W72 (3.687 A), T120 (4.845 A), W121 (3.106 A), T122 (3.043 A) and Y124 (3.435 A). These critical-region residues lie within the antibody's receptor-contact region.

The very extensive clash is a deliberately stringent falsifiable result: erenumab need not overlap all those atoms for competitive binding; rather, the deposited poses cannot plausibly coexist under this rigid fit. It supports steric exclusion even without asserting the kinetic route. The calculations did not perform dynamics, receptor deformations or entropic/energetic analysis, and cannot distinguish exactly how occupancy evolves in a membrane.

**Competition strength: strong structure-based prediction plus two directly measured receptor ligand complexes, not a competition binding experiment.** It is stronger than inferred target binding from docking. It is **not itself** a cyclic-AMP suppression observation or direct proof of G-protein signalling blockade. The observation needed to raise the signalling claim is missing here (next section).

## 5. Evidence against, observability limits, and next experiments

### Controls actually used

* All three candidate loci were tested in several files under the same window rule, with variant-count-adjusted local minima rather than selective reporting of a lead.
* Overlapping UKB cohorts were not counted as independent; the IHGC file is explicitly recognised as significant-only.
* Shared exact rsIDs, effect alleles and effect directions were checked. MVP internal OR/frequency inconsistency is reported rather than hidden.
* Tissue-matched nominal **and gene-permutation** QTL checks were used before making a mechanism claim. Absence of CALCA aorta signal is reported, and no MR/colocalisation claim was manufactured from it.
* Crystallographic biological-copy consistency, construct identity, deposited sequence identity, native numbering, PDB method and real-space density statistics were inspected. No docking was used to fill an evidence gap.
* Public GEO/GDS esearch queries for `erenumab` and alias `"AMG 334"` returned **zero records**, and NCBI BioSample erenumab returned no records. These narrow archive searches do not prove global absence of every proprietary or public assay; they simply did not supply a raw functional benchmark here.

### Missing observations, precisely

1. **Disease-to-receptor genetics:** There is no robust protective/risk CALCRL variant with an established receptor-function consequence. Required: a powered rare-variant association with directly verified allele counts, independent carrier replication and measured CGRP response; or common-variant fine mapping plus molecular QTL colocalisation in the appropriate migraine-relevant cell type. For CALCA, the causal transcript/protein must be resolved against CALCB and LD before gene-specific genetic causality is claimed.
2. **Human signalling:** No executed experiment establishes that erenumab reduces CGRP-stimulated cyclic AMP, beta-arrestin recruitment, G-protein activation, or downstream cell response. Required: intact CALCRL/RAMP1-expressing cells, CGRP concentration-response with erenumab pretreated arms, vehicle and nonbinding isotype controls, a receptor-knockout/knockdown negative control, rescue, approximately 10-point concentration series, replicates/models with IC50 and CI, and an unrelated peptide or receptor selectivity arm. Bystander suppression alone is not sufficient.
3. **Clinical bridge:** These analyses do not establish reduced episodic-migraine attacks under erenumab versus placebo, nor an exposure-response or proof that clinical effect depends on CALCRL occupancy. Those require raw individual randomised controlled-trial measurements with predefined endpoints and placebo controls; they were not part of the requested two-link analysis and were not used here.
4. **Construct-to-intact receptor bridge:** Full antibody binding to native membrane receptor, measured by SPR/BLI/radioligand or cell-binding competition, with unrelated-antibody controls, would complement the observed soluble-ECD Fab crystal. Structural clashes predict occupancy competition but do not supply ligand-binding Ki, antibody affinity, or functional IC50.

## Final assessment

**CGRP pathway and migraine:** Supported at a **CALCA/CALCB locus association** level by independently downloaded large summary datasets; the large IHGC meta-analysis provides repeated association with measured effect sizes. This is not yet a complete genetically causal chain into CALCRL/RAMP1. The candidate rare CALCRL stop-gain remains weak and directionally ambiguous.

**Erenumab and CGRP receptor:** **Direct, strong binding evidence in the deposited ECD/Fab co-crystal**, independently confirmed by recomputed interchain buried area, contacts, biological-copy agreement and model-density checks. **CGRP displacement/blockade is strongly supported structurally**, because native CGRP and Fab poses share receptor contact sites and are geometrically incompatible under rigid alignment. But the public raw data processed here support only **prediction of signalling blockade**, not a measured, controlled functional perturbation. The latter remains a clearly identified gap, rather than being promoted from a structural correlation.

All main numerical outputs are retained beneath `analysis/`; source, script and exact command purpose are mapped in `analysis/README.md`.
