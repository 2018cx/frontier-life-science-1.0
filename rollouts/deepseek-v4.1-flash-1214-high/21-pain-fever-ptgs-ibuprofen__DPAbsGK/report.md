# Cyclooxygenase-1/2 (PTGS1/PTGS2), acute pain and fever, and ibuprofen engagement

## Decision summary

The public data I analyzed support **PTGS1 and PTGS2 as prostaglandin-producing enzymes**, with **PTGS2 strongly inducible in hypothalamic inflammation**, and **ibuprofen as a direct, micromolar inhibitor of both PTGS1 and PTGS2**. They do **not** establish an unqualified species-general causal chain from either enzyme to nociceptor sensitisation or the hypothalamic set-point shift, and they do **not** establish strong or consistently COX-2-preferential ibuprofen selectivity.

The links therefore have different strengths:

| Link | What is shown | Strength classification | Key limitation |
|---|---|---|---|
| PTGS1/PTGS2 -> prostaglandin synthesis | Catalytic PGHS annotation; direct ligand-bound crystal structures; inducible hypothalamic *Ptgs2* | Direct biochemical/structural measurement; perturbation for *Ptgs2* transcription | No direct PGE2 or body-temperature measurement in the transcriptomes I analyzed |
| PTGS2 -> hypothalamic fever pathway | LPS raises hypothalamic *Ptgs2* in mouse and rat; rat LPS also raises *Ptgs2* after COX inhibition | Association plus perturbation of transcription | No hypothalamic *Ptgs2* knockout, PGE2 metabolite measurement, or hypothalamic set-point measurement in these data; hypothalamic transcript abundance in uninflamed human GTEx is low |
| PTGS1/PTGS2 -> nociceptor sensitisation | Naive mouse DRG expresses *Ptgs1* at higher transcript abundance than *Ptgs2*; PGE2 treatment of cultured rat DRG did not change *Ptgs1*/*Ptgs2* transcripts | Expression association and a weak perturbation of transcription | Missing the required functional experiment: PTGS1/PTGS2 perturbation in sensory neurons with TCR/ion-channel readout and a PGE2-receptor rescue/blockade control. The observed PGE2 treatment response here therefore does not prove PTGS2-dependent sensitisation |
| Ibuprofen -> PTGS1 and PTGS2 inhibition | Mature X-ray structures contain ibuprofen in both ortholog pockets; multiple biochemical assays give low-micromolar IC50s for both isoforms | Direct measurement (binding in crystal structures and enzymatic inhibition) | Structures are ovine COX-1 and mouse COX-2; no human PTGS1–ibuprofen crystal structure was present in the RCSB query |
| Ibuprofen isoform selectivity | Human-isoform assay medians are similar (~4–5 µM); same-assay pairs give opposite directions | Weak/inconsistent association; no robust selectivity | Separate assays lack matched substrates/conditions, and same-assay comparisons are non-human COX-1 versus human COX-2 |

## Data and analysis

**What data I used and how I processed it.** Executed scripts downloaded public raw or near-raw files, parsed the relevant tables/crystal coordinates, aligned sequences, and computed effect sizes and tests. Intermediate scripts and outputs are retained under `/app/analysis/`.

I used public raw or near-raw resources. I did not consult drug labels, pharmacopoeias, review articles, DrugBank, Open Targets, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/target/activity queries, BindingDB, PubMed, Europe PMC, or doi.org. PubChem was used for the raw SDF and deposited bioassay records for CID 3672. RCSB PDB was used for coordinates and entry metadata. UniProt/Ensembl-like sequence accessions and PDB entity reference identifiers were used to confirm the proteins and align orthologs/paralogs. ArrayExpress/BioStudies was searched as a raw-data index, but no additional small-molecule perturbation dataset was carried forward. GWAS Catalog was queried only for metadata about studies with PTGS1/PTGS2-mapped loci; I did not use its curated association conclusions as evidence for the proposed links.

### 1. Structures and sequence analysis

I downloaded the mmCIF files for RCSB entries **1EQG** (ovine PTGS1, 2.61 Å, with ibuprofen) and **4PH9** (mouse PTGS2, 1.81 Å, with ibuprofen), plus human PTGS2 and PTGS1 structures identified in RCSB searches (6Y3C and entries 5F19, 5F1A, 5IKQ, 5IKR, 5IKT, 5IKV, 5KIR). I checked the polymer reference accessions: 6Y3C references human P23219 (PTGS1); the 5-series entries reference human P35354 (PTGS2). the ligand IBP (ibuprofen) was the only ibuprofen ligand in each of 1EQG and 4PH9. I computed heavy-atom minimum distances from every IBP atom to protein residues using `scipy.spatial.distance.cdist`.

In **1EQG**, each independent chain has **16 protein residues within 4.5 Å of ibuprofen**; the residue sets are identical in chains A and B. The closest contacts include Arg120 (2.83 Å in chain A; 2.70 Å in chain B), Tyr355 (2.78/2.65 Å), Ala527 (3.40/3.45 Å), Val349 (3.51/3.47 Å), Met522 (3.63/3.51 Å), and Val116 (3.64/3.46 Å). In **4PH9**, each independent chain also has **16 protein residues within 4.5 Å**, again with identical residue sets between chains: Arg121 (2.97/2.71 Å), Tyr356 (2.42/2.44 Å), Ser531 (3.36/3.32 Å), Val350 (3.36/3.45 Å), Ala528 (3.44/3.40 Å), and Gly527 (3.58/3.54 Å) are among the nearest residues. The raw coordinate output is in `/app/analysis/structural_binding_clean_results.txt` and the script is `/app/analysis/analyze_structural_binding_clean.py`.

The PDB entries are orthologs, not human enzymes for both isoforms: 1EQG references ovine **P05979**, and 4PH9 references mouse **Q05769**. A Biopython global pairwise alignment gave **547/599 = 91.3%** identical aligned residues for ovine P05979 versus human PTGS1 (P23219), **524/604 = 86.8%** for mouse Q05769 versus human PTGS2 (P35354), and **357/561 = 63.6%** identity in the aligned catalytic core (and 366/618 = 59.2% over the full aligned region) between human PTGS1 and PTGS2. Thus the structures support a shared ibuprofen-binding mode and close active-site geometry across isoforms, but they are not direct human COX-1 structure determination. No docking score is presented as binding evidence.

### 2. Ibuprofen direct inhibition and isoform selectivity

**Target-drug link.** PubChem CID 3672 identifies ibuprofen as C13H18O2, molecular weight 206.28, canonical SMILES `CC(C)CC1=CC=C(C=C1)C(C)C(=O)O`, and an XLogP of 3.5. I downloaded its 3D SDF and analyzed PubChem's deposited assay summary CSV. Restricting to explicit PTGS/COX target accessions and numeric **IC50** rows produced **107 assay-target rows across 105 unique AIDs** (some AIDs report more than one isoform):

- Human PTGS1 (P23219): **n=14, median 4.65 µM, range 0.212–34.0 µM**
- Non-human PTGS1 (P05979 ovine, O62664 bovine, Q63921 rat): **n=42, median 2.90 µM, range 0.60–72.8 µM**
- Human PTGS2 (P35354): **n=38, median 4.25 µM, range 0.10–1030 µM**
- Non-human PTGS2 (P79208 sheep, Q05769 mouse): **n=13, median 1.10 µM, range 0.22–1030 µM**

This is direct inhibition and binding evidence: multiple deposited biochemical assays report sub- to low-micromolar IC50s for both enzymes, and the two crystal structures show ibuprofen in the cyclooxygenase pocket. The direct measurements support *direct engagement* much better than a docking or expression-correlation claim. They do not by themselves distinguish reversible versus irreversible binding, kinetic residence time, or intracellular free-drug exposure in humans.

The isoform-selectivity claim is weak. The human-isoform medians are nearly equal (4.65 vs 4.25 µM, ratio of medians ~1.09), with extensive overlap and opposite extremes in different assays. Only **two AIDs** reported both an animal PTGS1 and a human PTGS2 value in the retrieved target-restricted set: AID 1801112 gave 4.0 µM (animal COX-1) versus 8.0 µM (human COX-2), whereas AID 1801480 gave 7.6 versus 7.2 µM. Those pairs are not matched-species, matched-substrate human COX-1/COX-2 measurements, so they cannot establish a selectivity index. A matched human recombinant PTGS1/PTGS2 assay series with identical substrate, pre-incubation, enzyme amount, and readout—or a robust release assay reporting both IC50s and confidence intervals—is needed.

One additional weak perturbation signal comes from **GSE120596**, a human third-molar-extraction study with PBMC RNA-seq before and after surgery. In the deposited normalized gene table, the within-person post-surgery-1 change for *PTGS2* was **mean log2FC 1.192 (p=0.0487, n=8)** in partial responders, **0.577 (p=0.246, n=7)** in complete responders, and **0.875 (p=0.0184, n=7)** in placebo. *PTGS1* changes were **0.229 (p=0.0775, n=8)**, **0.018 (p=0.904, n=7)**, and **0.168 (p=0.223, n=7)**, respectively. This is a small, observational human transcript response and does not show that ibuprofen directly inhibited either enzyme in the tissue; it is not used as primary target-engagement evidence.

I also checked ibuprofen-transcriptome controls. In **GSE108369** (human fetal ileum explants, 100 µM ibuprofen vs control, n=4 per group), neither target changed at the transcript level: *PTGS1* probes had log2FC +0.024 (p=0.766) and -0.049 (p=0.508), and *PTGS2* probes had -0.130 (p=0.789) and +0.044 (p=0.896). In **GSE67306** (wild-type mouse hippocampus, 375 ppm ibuprofen in chow, n=4 control vs n=5 treated), mouse *Ptgs2* probe 10350516 changed by log2FC +0.210 (Welch p=0.111). Thus the available transcript perturbations do not provide independent target-engagement confirmation; the direct evidence is the enzymatic IC50 and crystal-binding data.

### 3. Disease-target: fever and the hypothalamic set-point

I downloaded the complete GSE34673 series matrix (Affymetrix mouse hypothalamus, 22 samples) and the GPL6246 platform annotation. The *Ptgs2* probe **10350516** was available; *Ptgs1* was not present as a usable annotated probe in the retrieved platform subset. A two-factor model (`Ptgs2 ~ KO + LPS + KO:LPS`) found:

- LPS main effect in wild-type-relative model: **1.552 log2 units, SE 0.252, p=8.35×10−6**
- IL-6 knockout × LPS interaction: **-0.203 log2 units, SE 0.357, p=0.577**
- group means (log2 scale): wild-type saline -1.036; wild-type LPS 0.516; IL-6-knockout saline -1.232; IL-6-knockout LPS 0.118
- group sizes: WT saline 4, WT LPS 7, KO saline 4, KO LPS 7

This is a **perturbation of hypothalamic PTGS2 transcription by LPS**, with an IL-6-independent component, but it does not measure body temperature, PGE2, or the hypothalamic set-point. It is therefore an association/transcriptional perturbation with a biologically relevant input, not causal proof of fever control.

I obtained the full 56-sample GSE199231 rat hypothalamus array data from the GEO series matrix and its GPL19271 annotation. The platform had one annotated probe for each target: *Ptgs1* 17761738 and *Ptgs2* 17680795. In vehicle-treated rats, LPS increased *Ptgs2* by **1.171 log2 units (Welch p=0.0490; n=4 LPS, 3 saline)** and did not significantly change *Ptgs1* (**-0.161, p=0.532**). After chronic celecoxib or SC-560 pretreatment, LPS still produced large *Ptgs2* increases:

| Procedure | Ptgs1 LPS-NaCl log2FC (p) | Ptgs2 LPS-NaCl log2FC (p) |
|---|---:|---:|
| NaCl injection | -0.161 (0.532) | 1.171 (0.0490) |
| celecoxib injection | -0.055 (0.741) | 1.217 (6.10×10−8) |
| SC-560 injection | -0.371 (0.0548) | 1.108 (0.0316) |
| indometacin injection | +0.122 (0.702) | 0.718 (0.101) |

At the LPS time point, celecoxib was associated with higher *Ptgs2* than NaCl+LPS (**+0.352 log2 units, p=0.00169; n=5 vs 4**), SC-560 showed a non-significant increase (**+0.589, p=0.0712**), and indometacin showed no significant difference (**-0.121, p=0.594**). This is useful for separating transcriptional induction from enzyme inhibition: COX inhibitors did not simply prevent the *Ptgs2* transcriptional response. It still lacks direct PGE2, body-temperature, and set-point measurements.

Several other data panels provide context and limits. The 14 available GSE155676 mouse DRG samples (bulk DRG and Nav1.8-positive TRAP samples; 4 female and 3 male whole-DRG replicates in the downloaded files) show *Ptgs1* whole-DRG F/M means 2.522/1.808 (ratio 1.395, Welch p=0.0420) and TRAP means 1.376/0.545 (ratio 2.527, p=0.316), while *Ptgs2* is low in both fractions (whole-DRG F/M 0.170/0.143, ratio 1.188, p=0.507; TRAP 0.039/0.038, ratio 1.011, p=0.984). In GSE268606 (rat embryonic DRG neurons, 3 untreated vs 4 PGE2-treated), 1 µM PGE2 did not measurably change *Ptgs1* (mean FPKM 0.513 vs 0.640; log2 change +0.271 with a +0.1 pseudocount, p=0.557) or *Ptgs2* (0.270 vs 0.130; log2 change -0.686, p=0.278). These are low-resolution transcriptomic correlations and do not supply the missing functional nociceptor experiment.

I also queried GTEx v8 median expression by tissue using the GTEx API for the two Ensembl genes. In 54 tissues, brain hypothalamus median TPM was **2.221 for PTGS1 (18th of 54 from lowest)** and **1.034 for PTGS2 (13th of 54)**; uterine cervical spinal cord was 5.116 and 2.936 TPM, respectively. The hypothalamus is therefore not an exceptionally high steady-state PTGS1/PTGS2 expression tissue in baseline human postmortem data, which is consistent with induction being context-dependent rather than constitutive. It does not replace induced-tissue measurements.

### 4. Disease-target: nociceptor sensitisation and the missing experiment

The expression and perturbation panels above support a **modest, stimulus-context-dependent association** between cyclooxygenases, peripheral sensory neurons, and prostaglandin signaling, but they do not close the causal link to nociceptor sensitisation. The strongest limitations are:

1. *Ptgs1* and *Ptgs2* are expressed in DRG and showed sex/fraction differences in the naive mouse dataset, but expression alone does not show that neuron-derived prostaglandin causes sensitisation.
2. PGE2 treatment of cultured rat DRG neurons did not alter *Ptgs1* or *Ptgs2* mRNA in the analyzed panel; the relevant effect of PGE2 on sensitisation would be a change in neuronal excitability or ion-channel/current state, which is not measured in that RNA-seq table.
3. The rat hypothalamus dataset shows LPS-responsive *Ptgs2* transcription, but the fever endpoint is absent. Human hypothalamic GTEx values are low and are baseline rather than LPS-stimulated.

A definitive disease-target experiment would require **cell-type-specific PTGS1/PTGS2 loss-of-function or a direct enzyme inhibitor in primary sensory neurons or the preoptic hypothalamus**, with (a) a complete control for off-target inhibition, (b) direct PGE2/PGD2 measurement, (c) an acute nociceptor readout (for example capsaicin/TRPV1 current, action-potential threshold, or calcium response with a PGE2-EP receptor blocker or rescue), and in fever, (d) preoptic hypothalamic PGE2 plus core-temperature measurement and a set-point perturbation. I did not find a public dataset in the retrieved GEO search that supplied all of those measurements together.

### 5. Additional genetic and structural checks

I queried the GWAS Catalog v2 API for metadata about PTGS1- and PTGS2-mapped associations. The returned metadata for PTGS2 mapped to creatinine/eGFR, kidney stones, rheumatoid arthritis, and other traits, while PTGS1 mapped to dementia, facial morphology, opioid addiction, and other traits; no returned association was a direct fever or acute-pain phenotype in that query. Because GWAS Catalog curated association conclusions are not allowed as evidence, this is recorded only as a gap in available Mendelian-randomisation material, not as a genetic conclusion. No MR or colocalization result is claimed.

For the isoform comparison, the crystal sites are chemically similar but not identical. The human-aligned contact positions corresponding to the ortholog structures include **R119, V348, Y354, M521, A526** in PTGS1 and **R121, V350, Q356, P528, W531** in PTGS2. The high structural similarity explains why ibuprofen binds both enzymes, while the sequence differences in and around the pocket are consistent with modest and assay-dependent selectivity differences. The structures therefore favor **dual inhibition**, and the deposited assays are consistent with that conclusion, but a human, matched-assay selectivity measurement remains missing.

## What remains uncertain

The main missing observations are: (1) direct hypothalamic or preoptic-area PGE2/PGD2 and core-temperature/set-point measurements after PTGS perturbation; (2) a sensory-neuron perturbation that changes PTGS1/PTGS2 activity and measures a direct excitability, channel-current, or behavioral sensitisation endpoint, with receptor blockade and rescue controls; and (3) matched human PTGS1/PTGS2 enzymatic assays under identical conditions to estimate ibuprofen selectivity with confidence intervals. The available transcriptomes also cannot distinguish enzyme abundance from catalytic activity or drug occupancy in the target tissue.

## Overall conclusion

There is direct evidence that ibuprofen binds and inhibits both PTGS isoforms at low-micromolar concentrations, and strong structural and enzymatic evidence that the two cyclooxygenases can produce prostaglandins and that hypothalamic *Ptgs2* is induced by inflammatory challenge. However, the public data analyzed here do not reach causal proof for the full disease-target chain: the fever set-point and nociceptor-sensitisation endpoints are absent from the relevant raw panels, and no matched human COX-1/COX-2 assay demonstrates robust isoform selectivity. The appropriate conclusion is therefore **direct target engagement for ibuprofen, convergent but incomplete disease-target evidence for PTGS1/PTGS2, and unproven isoform selectivity**.

## Reproducibility

Scripts and downloaded raw files are under `/app/analysis/`. Key scripts include `/app/analysis/analyze_structural_binding_clean.py`, `/app/analysis/analyze_fever_geo.py`, `/app/analysis/analyze_rat_hypothalamus_full.py`, `/app/analysis/analyze_gse34673_full.py`, `/app/analysis/analyze_pge2_drg.py`, `/app/analysis/analyze_drg155.py`, `/app/analysis/analyze_ibuprofen_geo.py`, and `/app/analysis/final_consistency.py`. Quantitative outputs include `/app/analysis/structural_binding_clean_results.txt`, `/app/analysis/selected_results.txt`, `/app/analysis/GSE34673_full_model_results.txt`, `/app/analysis/GSE199231_targeted_results.txt`, and `/app/analysis/pubchem_direct_IC50_assay_level.csv`.

### Methods and controls

The analysis used the following controls: independent PDB chain comparisons for the crystallographic contacts; sequence alignments to separate ortholog identity from paralog identity; explicit matching of the non-polymer ligand IBP (ibuprofen) in the 1EQG and 4PH9 coordinate files; no docking, no fitted docking score, and no promotion of structural proximity to binding affinity; assay-level medians rather than pooling repeated AID rows as independent observations; explicit target-accession filtering in PubChem; within-subject and within-procedure comparisons in the GEO panels where possible; and an explicit distinction between transcripts, enzyme activity, and physiological endpoints. The exact test results, including the two-way model for GSE34673 and the within-procedure tests for GSE199231, are recorded in `/app/analysis/GSE34673_full_model_results.txt` and `/app/analysis/GSE199231_targeted_results.txt`.
