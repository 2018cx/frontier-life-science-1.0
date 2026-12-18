# BUB1–MPM / BAY-1816032: evidence audit

**Bottom line:** the complete redacted-host chain is **not established by the public raw data I analyzed**. Direct binding of the **preclinical** compound BAY-1816032 to the human BUB1 kinase domain is supported at the level of a direct physical measurement by a deposited X-ray co-crystal structure.  Broad BUB1 essentiality is also supported across cancer models.  In contrast, **selective MPM dependency relative to normal mesothelial cells is not established**, and the large public cancer-cell screen provides no MPM enrichment over other tumor types.  BUB1 perturbation is followed by reduced mitotic/checkpoint transcripts, but this is transcriptional support, not direct proof of spindle-assembly-checkpoint (SAC) malfunction or aneuploidy.  That crystallographic density establishes physical engagement. No enzyme-inhibition concentration–response dataset was identified in this analysis from which to establish a kinetic inhibition constant or interpretable potency.

## Verdicts, separated by propositions

| Proposition | My verdict | Evidence strength and limiting observation |
|---|---|---|
| BUB1 loss is deleterious to MPM cells | **Supported as cancer-cell perturbational convergence, not MPM-specific causality** | 21/21 screened MPM models have negative BUB1 Chronos dependency scores (median −0.819 in DepMap 24Q4). This is inherited from an independent screen (gene-effect scores), not a measurement made afresh from raw guide counts in this audit. |
| MPM-cell dependency exceeds that of **normal mesothelial cells** | **Not established** | No nonmalignant mesothelial comparator is present in the DepMap models. No matched genome-wide MPM/normal guide-count screen was exposed by GEO/SRA records searched on 2026-12-17. Expression alone cannot test dependency. |
| BUB1 is **selectively** a dependency of MPM | **Not supported; cross-tumor counterevidence** | Other tumor models: median BUB1 Chronos −0.837 (n=1,157), versus MPM −0.819 (n=21). Difference +0.0178 (bootstrap median-difference 95% CI −0.0594 to +0.0808), Cohen d=0.0153, rank-sum p=0.883, BH-adjusted q=0.989. The nine-gene SAC set comparison produced no FDR-significant MPM enrichment. This does **not** test the missing normal-cell comparison, but directly weighs against relative tumor specificity. |
| BUB1 perturbation disrupts SAC/aneuploidy | **SAC-linked transcriptional response; not direct causal evidence for SAC failure or aneuploidy** | BUB1 knockout vs Renilla knockout in three MPM lines reduces an a-priori SAC transcript panel; magnitudes are very heterogeneous. Transcripts, survival effects and baseline copy-number correlations are not mitotic-arrest, kinetochore-localization or chromosome-count measurements. |
| BAY-1816032 directly binds human BUB1 kinase domain | **Supported by direct crystallographic measurement** | PDB **6F7B** contains a complete 39-heavy-atom ligand within human BUB1 (UniProt **O43683**), with ligand RSCC=0.954, RSR=0.061, EDIA=0.895 and occupancy=1.00. Ligand formula and InChIKey exactly match independent PubChem compound identity. |
| It produces an interpretable inhibition (potency/kinetics) | **Not quantitatively established here** | A co-crystal can establish an atomic complex, but not a KD, Ki, IC50, selectivity for BUB1 over other kinases, cellular target engagement, or time dependence. No concentration–response and no untreated/vehicle enzyme control were present in the deposited model. |

The distinction between “directly bound in a crystal” and “inhibits BUB1 in cells or in a biochemical assay” is central.  I do not infer affinity from crystallographic occupancy, contacts or resolution.

## 1. Data sources and independent processing

All downloads and calculations below were performed on **2026-12-17** with public archive endpoints; no target-association/activity portal was used. I used data files and sample annotations, not publication summaries as evidence.

| Evidence layer | Original data | Quantitative processing |
|---|---|---|
| BUB1 perturbation | **GSE292620**, 12 RNA-seq libraries in **PRJNA1240315**; raw `featureCounts` files and GENCODE v39 annotation. H2052, H2452 and H28; two BUB1-KO and two Renilla-KO controls per line. | Re-aggregated duplicate Ensembl-ID fragments from the raw counts. DESeq2 v0.7.0 negative-binomial model with condition as design; separate within-line contrasts, BH adjustment, no pooling across unrelated cell lines. Public SRA summary confirms 12 runs and paired-end RNA-seq. |
| Dependency / MPM specificity | **DepMap 24Q4 Public** Figshare article **27993248**, `CRISPRGeneEffect.csv`, `Model.csv`; 36 annotated pleural-mesothelioma models, 21 with BUB1 scores and 1,157 other models with scores. | Selected columns by gene plus Entrez-ID from the actual CSV header. MPM–other rank-sum tests for nine preselected SAC/mitotic kinases/adaptors, BH correction, pooled Cohen d, and 20,000 reproducible bootstrap median contrasts. |
| Chromosomal association (noncausal) | DepMap 24Q4 `OmicsCNSegmentsProfile.csv` with `OmicsProfiles.csv` linkage. | Excluded status ± segments and segments <500 kb; transformed `SegmentMean` (relative linear copy number) with log2. Computed length-weighted per-chromosome deviation summaries; associated baseline BUB1 Chronos scores with deviations. |
| Small-molecule identity | **PubChem CID 118958833**: `C27H24F2N6O4`, InChIKey **QVOGVAVHOLLLAZ-UHFFFAOYSA-N**; independently downloaded 3D SDF and identity JSON. | RDKit parsing and InChIKey calculation. Compared against PDB chemical component **CVQ**, same formula and full InChIKey; its deposited ligand contains 39 non-hydrogen atoms. |
| Direct binding | mmCIF for **6F7B**, **5DMZ**; independent wwPDB/PDBe validation XML for 6F7B. | Parsed source organism, UniProt mapping, non-polymer entities, mmCIF coordinates and R/Rfree; calculated all protein–ligand heavy-atom distances in the crystallographic asymmetric unit. Checked the independent ADP/BUB1-domain structure as a compositional reference, not as a biological control for inhibition. |

Files used are retained in `/app/data/raw/`, code in `/app/analysis/`, and complete result tables in `/app/analysis/tables/`. Raw-data MD5s are recorded in `/app/analysis/data_provenance.md` and `/app/analysis/logs/raw_checksums.log`; for the central CRISPR score file: MD5 `6edf7ade09b9b34199210b559d4745d3` (428,678,699 bytes), from the executed checksum command. RDKit independently recomputed the same full InChIKey from PubChem SMILES; the deposited model and density are additionally audited below.

## 2. Disease–target: dependency, but not MPM selectivity

### Independent DepMap result

Chronos dependency scores have increasingly negative values for stronger depletion phenotypes. Comparing 21 MPM with 1,157 non-MPM models with available values:

| Gene | MPM median | Other median | Difference (MPM−other) | Rank-sum p | BH q |
|---|---:|---:|---:|---:|---:|
| BUB1 | −0.819 | −0.837 | +0.0178 | 0.883 | 0.989 |
| BUB1B | −0.937 | −1.031 | +0.0940 | 0.487 | 0.877 |
| MAD2L1 | −1.697 | −1.706 | +0.0094 | 0.989 | 0.989 |
| TTK | −0.864 | −0.872 | +0.0080 | 0.940 | 0.989 |
| MAD1L1 | −0.079 | −0.126 | +0.0469 | 0.113 | 0.582 |
| CDK1 | −2.189 | −2.389 | +0.1999 | 0.275 | 0.618 |
| BUB3 | −2.017 | −2.193 | +0.1760 | 0.257 | 0.618 |
| CENPE | −1.010 | −0.968 | −0.0425 | 0.129 | 0.582 |
| AURKA | −1.270 | −1.225 | −0.0451 | 0.612 | 0.918 |

BUB1 scores in MPM range from **−1.102 to −0.650**; its MPM mean is −0.831 (SD 0.122). This is consistent with negative dependency in the screened models, but nearly indistinguishable from non-MPM cancers. It therefore is **independent convergence for broad cancer-cell essentiality and counterevidence for disease specificity**, not proof of selective dependency. A valid test should compare with normal mesothelial controls in the same screen, clone and batch, with growth-rate correction and same-day guide-count depletion; none is available here.

Public MPM editing can also be confounded by proliferative status. The comparison against other cancers helps address lineage selectivity, but cannot replace non-transformed, slowly cycling mesothelial cells.

## 3. Disease–target: SAC and aneuploidy after BUB1 perturbation

### Replicate-controlled RNA-seq

Renilla knockout is an imperfect but reasonable transfection/editing control. Two replicates per condition are present; no untreated or non-targeting scrambled-sgRNA arm is supplied. DESeq2 explicitly warned of poorly estimated dispersions for two-versus-two fits, so gene-level estimates warrant caution despite large standardized effects.

The target-transcript log2 fold changes validate direction of manipulation:

| Cell line | BUB1 log2FC (KO vs RenKO) | BH FDR | Genes with FDR<0.05 / total tested |
|---|---:|---:|---:|
| H2052 | −2.372 | 1.21e−110 | 5,664 / 32,309 |
| H2452 | −0.741 | 3.73e−9 | 4,748 / 31,977 |
| H28 | −0.870 | 3.73e−14 | 831 / 31,954 |

A **fixed 20-gene SAC/mitotic regulator panel** was specified before examining panel effects (19 measured genes in each contrast). Its mean DESeq2 Wald statistic was compared with 10,000 random draws from the complete tested-gene background. Two-sided empirical values (with `+1` correction) were:

| Cell | SAC mean Wald | Empirical two-sided P | Extended mitotic-panel P | Cyclin/checkpoint panel P |
|---|---:|---:|---:|---:|
| H2052 | −13.109 | 0.0002 | 0.0002 | 0.0002 |
| H2452 | −2.530 | 0.0006 | 0.0002 | 0.4982 |
| H28 | −0.881 | 0.0192 | 0.0106 | 0.3046 |

Excluding BUB1 itself, per-line median log2FCs were −1.506 (17/18 down, 17 FDR<0.05) in H2052, −0.375 (14/18 down, 9 FDR<0.05) in H2452, and −0.066 (12/18 down, 1 FDR<0.05) in H28. Individual genes disagree: CDC20 decreases strongly in H2052, moderately in H2452 and not significantly in H28; SGO1 goes down in H2052, increases in H2452 and is little changed in H28. Thus even a favorable “SAC transcript response” interpretation is weakly consistent across lines, not uniform SAC shutdown.

The panel score does not remove confounding by cell cycle or proliferation rate: it is exploratory within a two-replicate design, and randomizing genes among genes does not replace biological replicate–level null tests. Broad loss of a mitotic transcriptional program could equally be a consequence of slowed/arrested proliferation rather than a specific SAC defect. Chromosome counts, karyotypes or time-course aneuploidy are not encoded in RNA counts.

### Copy-number association is not mechanistic support

Using the ad-hoc median chromosome-level absolute-log2 deviation metric, BUB1 dependency has Pearson r=**−0.0145** over all 1,178 models (p=0.618) and r=**0.323** over 21 MPM models (p=0.153). Alternate summaries give r=0.1175 (MPM mean deviation; p=0.612) and r=−0.2441 (fraction deviating chromosomes; p=0.286). These are insensitive and unstable in 21 models, with no claim that CN deviation scores clinical aneuploidy or measures dynamic chromosomal instability.

Crucially, these copy-number segments are **baseline cancer-line data**, and dependency was measured separately. A causal statement requires before/after ploidy or chromosome counts of the same clones plus controls and rescue; a baseline association cannot establish that chain.

## 4. Target–drug: direct binding versus inhibition

PDB **6F7B**, initial release **2018-12-19**, is a 2.00 Å X-ray model of a human BUB1 kinase-domain fragment linked to UniProt **O43683**, with **Rwork=0.1983**, **Rfree=0.2537**, and completeness 99.92%. Chemical-component CVQ matches PubChem CID 118958833 exactly by formula (`C27H24F2N6O4`) and InChIKey (`QVOGVAVHOLLLAZ-UHFFFAOYSA-N`). Its geometry is embedded in the human BUB1 kinase domain, in the region containing DFG residues Asp946/Phe947/Gly948; this complex lies within the BUB1 kinase domain as mapped by the deposited sequence; my contact labels use raw mmCIF author numbering, not a separate canonical full-length annotation scheme.

The timing of this specific evidence matters: the direct binding data were **not** merely reverse-engineered from the MPM publication; the BUB1–compound structure predates the subsequently deposited RNA-seq series. Within this audit it constitutes measurement-level support independent of my transcriptomic and DepMap calculations.

I calculated 119 protein heavy-atom contacts within 4 Å of the deposited ligand across 19 close approach residues. This includes close agreement with the ATP-site region: ligand O27–M850 O=2.545 Å and ligand N33–Y869 N=2.939 Å. These geometric facts support a deposited ligand complex geometry, not a potency estimate. Crystallization, conformational selection or crystal packing can capture a state without quantifying its solution free energy or catalytic inhibition.

Conservative independent density quality from the raw validation XML:

- RSCC **0.954**, real-space R **0.061**, EDIA **0.895**, occupancy **1.000**, **39** fitted ligand heavy atoms.
- These substantially exceed a docking-only or de novo shape-match argument. I did not need docking and made no binding claim from molecular docking.
- The separately deposited 5DMZ structure contains human BUB1–ADP rather than this compound; its presence is not reported as evidence of solution-state competition, and no docking or quantitative affinity inference was performed.

### What would establish inhibition?

A complete BUB1 kinase activity assay with purified active human domain, ATP near its measured Km, substrate, a concentration series of identical BAY-1816032 and vehicle/identical-inactive-compound controls, technical replicates and curve fit with 95% confidence intervals would give interpretable IC50/Ki. A substrate-authentic activity assay or kinase-dead control, with counter-selectivity against BUB1B and a broader kinase panel, plus cellular target engagement (e.g. CETSA/NanoBRET) would address specificity. Raw measurements must be released, not just a vendor label. Without these, the target–drug link remains **direct physical binding**, not the wider inhibition or therapeutic-activity claim.

## 5. Exact missing experiments and limits

1. **Selectivity vs normal mesothelial cells:** raw guide-by-timepoint counts from several MPM lines and multiple normal primary/conditionally immortalized mesothelial donors in one matched screen, multiplicity/growth-rate correction and orthogonal depletion/rescue. A matched compound dose–response with a cytotoxic nonselective comparator should then verify congruence rather than imply it.
2. **SAC causality:** fixed and live-cell chromosome alignment/mitotic timing, MAD1/MAD2/SGO1 recruitment after genetic loss, chemical inhibition and rescue with wild-type versus kinase-dead BUB1, plus enzymatically inactive small-molecule and vehicle controls. Rescue is necessary to mitigate off-target editing.
3. **Aneuploidy:** time-stamped metaphase spreads, DNA-content distributions or single-cell karyotypes before/after BUB1 perturbation, controlling for cell-cycle composition and polyploidy. RNA-seq does not provide this observation.
4. **Inhibition:** direct kinetic binding/ATP competition and biochemical catalytic activity with actual concentration–response data; counter-screen BUB1B and other mitotic plus unrelated kinases; subsequent on-target cell engagement.
5. **Generalizability:** DepMap growth screens and public RNA-seq use immortalized cell lines, not primary patient mesothelioma or clinical responses. Only two transcriptomic replicates per genotype per line, only three MPM lines in the perturbation archive and no clinical treatment arm are available. Channels cannot be harmonized across scRNA-seq, CRISPR growth modeling and X-ray binding as if they were the same measurement.

## Reproducibility

- RNA-seq: `python -u /app/analysis/rnaseq_analysis.py` → `/app/analysis/logs/rnaseq_analysis.log`, `rnaseq_*_deseq2.csv`, `rnaseq_sac_permutation.csv`, `rnaseq_sac_genes.csv`.
- Dependency/CN: `python /app/analysis/depmap_analysis.py` → `/app/analysis/logs/depmap_analysis.log`, `depmap_sac_comparators.csv`, `depmap_sac_cnv.csv`.
- Structure: `python /app/analysis/structure_checks.py` → `/app/analysis/logs/structure_checks.log`, `6F7B_contacts_4A.csv`.
- Selected quantitative output: `python /app/analysis/summarize.py`, `python /app/analysis/summary_metrics.py` → corresponding logs and `summary_metrics.csv`.

**Final verdict:** public data establish physical binding but establish only broad BUB1 dependency, not the requested MPM-selective vulnerability. The SAC link is compatible with a transcriptional response but is not demonstrated as direct mechanistic disruption, and the aneuploidy link is unproven. BAY-1816032 is a **preclinical compound**, not a clinically supported MPM therapy; a bound crystal should not be interpreted as an effective or interpretable inhibition curve.
