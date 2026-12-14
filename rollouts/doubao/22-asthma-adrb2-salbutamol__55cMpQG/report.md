# ADRB2 in acute bronchospasm and salbutamol engagement — evidence rebuilt from raw data

Generated 2026-12-13 (UTC). All quantitative claims below were produced by commands run in this workspace; scripts are under `/app/analysis/scripts/`, machine-readable outputs under `/app/analysis/tables/`, full terminal output under `/app/analysis/logs/`, and a file-by-file provenance manifest (URLs, sizes, MD5) is in `/app/analysis/tables/data_manifest.json`. No curated mechanism/target database, review, label, or literature conclusion was used; inputs are PubChem, UniProt, Ensembl, GTEx, GEO raw/near-raw matrices, RCSB PDB, FinnGen summary statistics, and gnomAD.

## Grading vocabulary (as requested)

- **Association** — co-occurrence/expression without intervention.
- **Prediction** — computed from a model (docking, fingerprint); not a measurement.
- **Perturbation with controls** — drug vs matched untreated samples in a designed experiment.
- **Direct measurement** — structural coordinates or raw genotype/phenotype statistics measured at the entity of interest.
- **Independent convergence** — the same finding from unrelated datasets/designs.
A link is reported at the *highest grade its own data support*; missing observations are named explicitly rather than filled from curated knowledge.

---

# LINK 1 — Disease–target: is β2-adrenergic signalling the dominant brake on airway smooth-muscle bronchoconstriction?

## 1.1 ADRB2 is the β-adrenergic receptor expressed in human airway smooth muscle (direct measurement, replicated)

**Primary human airway smooth muscle (HASM) cells**, the cell type that contracts in bronchospasm, from two independent GEO RNA-seq series:

- `GSE58434` (18 lung donors, 6 asthma / 12 control; FPKM matrix from the archive, baseline samples): mean baseline FPKM across the adrenoceptor family — ADRB2 **0.412** (control 0.330, asthma 0.574), ADRB1 **0.0004**, ADRB3 **0.0022**; α-receptors ADRA1A 0.050, ADRA1B 2.05, ADRA1D 1.06, ADRA2A 3.78, ADRA2B 0.083, ADRA2C 0.238. Within the Gs-coupled **β branch, ADRB2 accounts for ~99% of β-adrenergic transcripts**; ADRB1 and ADRB3 are effectively absent. Cell identity is confirmed by smooth-muscle marker abundance (TAGLN 784, ACTA2 308, MYLK 90, CNN1 45 FPKM).
- `GSE52778` (four independent donor-derived HASM lines, untreated arm): ADRB2 **0.318** FPKM, ADRB1 **0.000**, ADRB3 **0.000** (TAGLN 355, ACTA2 128 FPKM).

Two unrelated donor series give the same answer — **independent convergence at the expression level**. Asthma status does not remove the receptor: ADRB2 remains expressed in asthmatic-donor HASM (0.574 FPKM), which is a precondition for a rescue drug working during an attack.

**In-vivo tissue context (GTEx v8 median TPM, `/app/analysis/logs/gtex.log`):** ADRB2 is broadly expressed with high levels in lung (16.73 TPM, rank 7,302/56,200), subcutaneous adipose (25.6), breast (27.4) and skin (31.9). In smooth-muscle-rich vascular tissues ADRB2 dominates ADRB1 (tibial artery ratio 23.3×, aorta 16.3×, uterus 26.0×, bladder 8.5×), whereas in heart the pattern reverses (left ventricle ADRB1 14.09 vs ADRB2 2.55; atrium 14.60 vs 3.47). ADRB2 > ADRB1 in 34/54 tissues. Important caveat: **bulk lung itself shows ADRB1 24.3 > ADRB2 16.7 TPM**, because lung is a cell mixture (nerves, endothelium, immune cells); the cell-resolved HASM data are therefore the decisive localization, and bulk GTEx cannot by itself assign the receptor to smooth muscle.

*Grade for target presence/localization: direct measurement of transcript abundance in the exact target cell, independently replicated. It establishes receptor availability, not functional dominance.*

## 1.2 Human genetics does not support ADRB2 as a causal asthma-susceptibility gene (association tested → null)

Using FinnGen R10 summary statistics (`finngen_R10_J10_ASTHMA_MAIN_EXMORE`, remote tabix query via a local index; `/app/analysis/logs/finngen_region.log`):

- Inside the ADRB2 gene body (GRCh38 chr5:148,826,611–148,828,623, Ensembl): 16 variants, minimum p = 0.0365, and that lead is a near-singleton (AF 9.4×10⁻⁵). The two common, much-studied missense variants are null: **rs1042713 (Arg16Gly, AF 0.43) p = 0.272, β = 0.009**; **rs1042714 (Gln27Glu, AF 0.62) p = 0.879**; rs1800888 (Thr164Ile) p = 0.307. In a ±100 kb window (1,510 variants) the best p is 0.0016 — ~four orders of magnitude short of genome-wide significance (5×10⁻⁸), and driven by rare variants with unstable effects.
- ADRB1 is similarly null: the common Arg389Gly variant rs1801253 (AF 0.75) has p = 0.330.
- gnomAD constraint (`/app/analysis/logs/`, gnomAD API GRCh38): ADRB2 LOEUF = **0.590** (90% CI 0.395–0.908), with 15 observed loss-of-function alleles vs 25.4 expected. ADRB2 is at most modestly constrained; heterozygous loss is segregating in healthy populations rather than being lethal or strongly deleterious.

*Grade: direct measurement of genotype–phenotype association statistics, yielding a null (no common-variant asthma-risk signal at either receptor locus). This does not contradict a therapeutic target — drugs act pharmacologically on an existing pathway, and need not modify disease risk — but it removes Mendelian/genetic support for "ADRB2 variation causes asthma."*

## 1.3 The actual "dominant brake, trigger-independent relaxation" claim is not testable with these data — and stays ungraded as causal

Nothing in transcriptomics or genetics measures airway *tone* or relaxation across different spasmogens. The decisive experiment — contract human airway tissue with several independent bronchoconstrictors (e.g. histamine, methacholine, leukotriene), then show (i) β2 agonism relaxes all of them and (ii) selective ADRB2 blockade or CRISPR knockout abolishes that relaxation with ADRB1/ADRB3 loss having no effect — is **absent from the public archives used here and was not performed**. Organ-bath or ex-vivo precision-cut lung-slice physiology with receptor-null controls is what would be required. gnomAD's tolerance of LoF (1.3.2) further shows that population genetics cannot substitute for that acute-pharmacology experiment.

**Link 1 overall grade: strong direct/independently-replicated evidence for ADRB2 being the available β-receptor in airway smooth muscle (association/expression level), a measured null for genetic disease causality, and an explicitly missing causal/functional layer for "dominant brake." The dominant-brake statement is a mechanistic hypothesis that this dataset collection cannot promote to causal.**

---

# LINK 2 — Target–drug: does salbutamol activate ADRB2, with β2/β1 selectivity, and does that drive bronchodilation?

## 2.1 Drug identity and chemical neighborhood (PubChem + RCSB CCD)

PubChem CID 2083: formula C13H21NO3, MW 239.31, XLogP 0.3, IUPAC 4-[2-(tert-butylamino)-1-hydroxyethyl]-2-(hydroxymethyl)phenol; 3-D SDF downloaded and used as the docking ligand. The PDB chemical component `68H` ("SALBUTAMOL") has Morgan-fingerprint Tanimoto 1.000 and MACCS Tanimoto 1.000 to the PubChem structure (`/app/analysis/tables/ligand_similarity.csv`), confirming identity. Salbutamol is chemically closer to the adrenergic agonists co-crystallized in these receptors (Morgan Tanimoto vs L-epinephrine 0.475, isoprenaline 0.452, norepinephrine 0.366) than to the antagonist carazolol (0.175) — an association consistent with, but not proof of, agonist behavior.

## 2.2 Salbutamol occupies the ADRB2 orthosteric pocket in an active Gs-coupled state (direct structural measurement)

RCSB PDB inventory via the UniProt cross-references: 146 human ADRB2 structures and 7 ADRB1 structures. Exactly **one ADRB2 structure contains salbutamol: PDB 7DHI, "cryo-EM structure of the partial agonist salbutamol-bound β2 adrenergic receptor–Gs protein complex" (3.26 Å)** — i.e. the receptor captured in its active, G-protein-coupled conformation with the drug bound. I downloaded the mmCIF and computed all protein–ligand contacts myself (`/app/analysis/logs/pdb_contacts.log`; chain R uses direct UniProt numbering, 281/290 residues identical to P07550):

- All **six** UniProt-annotated ADRB2 binding-site residues (113, 118, 203, 293, 312, 316) occur within 4.5 Å of salbutamol.
- Four polar contacts ≤ 3.3 Å: **Asp113 OD1 – ligand amine N1, 2.86 Å** (canonical ionic anchor); **Ser203 OG – ligand O2, 2.31 Å**; **Ser207 OG – ligand O1, 2.80 Å**; **Asn312 ND2 – N1, 3.17 Å**. The remaining contacts are the hydrophobic/aromatic cage Val114, Val117, Phe193, Phe289, Phe290, Trp109 and Tyr316.

This is direct measurement of binding geometry in an active-state complex — stronger than docking, and it shows salbutamol engaging the same anchors as the endogenous agonist adrenaline in UniProt's own co-crystal annotations.

## 2.3 Salbutamol triggers a β2/cAMP-type transcriptional program in airway smooth muscle (perturbation with controls)

Two independent perturbation experiments, both in primary HASM:

**GSE58434 — 18 donors, paired albuterol vs baseline (same donor, same culture).** Paired log2(FPKM+1) t-tests with Benjamini–Hochberg FDR (`/app/analysis/logs/geo_panel.log`); 1,974 of 11,983 expressed genes pass FDR < 0.05, i.e. the drug clearly perturbs the target cell. A prespecified β2/cAMP/relaxation panel is coherent:

| gene | log2FC | FDR | interpretation |
|---|---|---|---|
| CRISPLD2 | +0.670 | 0.001 | β-agonist/cAMP-responsive secreted protein |
| RGS2 | +0.246 | 0.039 | cAMP/PKA feedback regulator |
| PDE4B | +0.307 | 0.031 | cAMP phosphodiesterase (feedback) |
| PDE4D | +0.213 | 0.021 | cAMP phosphodiesterase (feedback) |
| IL6 | −1.041 | 0.003 | anti-inflammatory, Gs-mediated suppression |
| KCNMA1 (BK channel) | −0.163 | 0.015 | membrane excitability |
| CNN1 / TAGLN | −0.370 / −0.335 | 0.007 / 0.002 | contractile-apparatus down-shift |
| DUSP1 / NR4A1 | −1.036 / −0.769 | 0.011 / 0.036 | immediate-early genes at the late (adapted) time point |

The pattern — cAMP feedback genes induced, IL-6 and contractile genes suppressed — matches chronic β2-pathway activation with desensitization at the immediate-early layer. Descriptive group means also show ADRB2 itself ~20–25% lower after albuterol (control 0.330→0.248; asthma 0.574→0.490 FPKM), consistent with agonist-induced receptor down-regulation.

**GSE52778 — four HASM donor lines × four treatments (untreated, dexamethasone, albuterol, albuterol+dexamethasone), paired within line.** With n = 4 it is underpowered (only 2 genes genome-wide FDR < 0.05), but it supplies an independent direction check and, crucially, a **drug-specificity comparator control**: the albuterol panel moves the same way as in GSE58434 (CRISPLD2 +1.19; IL6 −0.82, nominal p = 0.009; PDE4B +0.36; PDE4D +0.25), while the glucocorticoid arm alone induces the canonical steroid markers FKBP5 (log2FC +3.70, FDR 0.031) and TSC22D3 (+3.01, FDR 0.039), which albuterol does not (FKBP5 FDR 0.725; RGS2 does not respond to dexamethasone, p = 0.87). The albuterol signature is therefore not a generic culture/treatment artifact, and not a steroid response.

**GSE194125 — receptor-engineering control in HMC3 microglia-like cells (n = 3 per arm).** Non-transduced cells given levalbuterol (the active R-enantiomer of salbutamol) are compared with an engineered DREADD–β2AR chimera switched on by CNO, plus a CNO-only negative control and GPR65/GPR109A chimeras. No individual gene survives FDR at n = 3, so this is signature-level evidence only: the levalbuterol and β2-DREADD+CNO genome-wide signatures correlate (Spearman ρ = +0.341, Pearson +0.448) while the Gi-coupled GPR109A signature anti-correlates (ρ = −0.234); effect-size magnitudes are smallest for CNO alone (median |log2FC| 0.094 vs 0.129 levalbuterol vs 0.155 β2-DREADD). The two most diagnostic cAMP markers are receptor-gated: RGS2 +0.378 (levalbuterol) / +1.708 (β2-DREADD) / **−0.064 (CNO alone)**, and CRISPLD2 +1.818 / +1.441 / **−0.047**, with GPR109A giving 0.209 / −0.011. HMC3 cells express ADRB2 at 258 vs ADRB1 24 normalized counts. This is the closest available public control tying the agonist response to the β2 receptor specifically (receptor-swap phenocopy plus negative controls), in a non-airway cell type.

*Grade: perturbation with controls — paired donor designs, baseline and steroid comparators, and a receptor-engineering phenocopy — replicated across three independent series for the cAMP marker direction. It establishes receptor-pathway engagement at the transcriptional level. It does not prove binding mediation in HASM (no antagonist/knockout arm in the airway datasets) and it does not measure cAMP or relaxation.*

## 2.4 β2-vs-β1 intrinsic functional selectivity: the weak link — only a docking prediction plus expression context

- **Sequence/structure basis for cross-reactivity:** my global alignment of UniProt P07550 and P08588 gives 51.5% identity and **13/14 orthosteric-pocket residues identical** (only β2 Tyr308(7.35) vs β1 Phe359 differs); the salbutamol anchors Asp113/138, Ser203/228, Ser207/232, Asn312/363, Tyr316/367 are conserved one-to-one. Both receptors have the canonical 7-TM architecture.
- **Docking (AutoDock Vina 1.2.7, identical 22 Å boxes centered on the co-crystal ligands, exhaustiveness 16, fixed seed):** salbutamol scores **−7.68 kcal/mol into the β2 7DHI pocket and −7.48 kcal/mol into the active-state β1 7BTS pocket** — a 0.20 kcal/mol difference, i.e. the method predicts essentially comparable affinity and **cannot recover intrinsic β2 selectivity**. The pipeline is geometrically validated (re-docking salbutamol into 7DHI reproduces the crystal pose at heavy-atom RMSD 0.62 Å, with amine N–Asp113 = 3.01 Å and O–Ser207 = 2.94 Å), so the null selectivity result is a property of the near-identical pocket and scoring limits, not a setup failure. Per instructions, this remains a **prediction**, not binding evidence.
- **Expression-level selectivity at relevant sites is measurable:** HASM expresses ~1,000× more ADRB2 than ADRB1 (1.1), while heart is ADRB1-dominant (1.1). Any therapeutic margin in the airway therefore leans on receptor availability in the target tissue as much as on intrinsic molecular selectivity.

*What is missing:* side-by-side concentration–response functional assays (cAMP or G-protein/arrestin readouts) in isogenic cells expressing only ADRB1 or ADRB2, yielding EC50/E_max, plus binding Ki values. Those data exist only in the curated pharmacology sources that this brief excludes, and docking cannot substitute for them. The intrinsic β2-over-β1 preference of salbutamol is therefore **not established by any analysis here**; only pocket cross-reactivity (sequence/structure, measured) and tissue-level receptor partitioning (measured) are supported.

## 2.5 Linking engagement to bronchodilation in vivo: not established — missing observation

No dataset used here contains an airway-caliber or lung-function endpoint. To close "salbutamol bronchodilates because it activates ADRB2," the needed raw evidence is a controlled human (or ex-vivo human airway) study measuring FEV1/airway diameter and plasma exposure under (i) salbutamol dose–response, (ii) selective ADRB2 blockade or knockdown abolishing the effect, and (iii) ideally receptor-variant stratification. None of that is derivable from GEO/GTEx/PDB/GWAS data, so this final arrow remains unbuilt rather than asserted.

**Link 2 overall grade: direct structural measurement of salbutamol binding in an active β2AR–Gs complex; perturbation-with-controls evidence (replicated, with negative and comparator controls) that the drug activates a β2/cAMP transcriptional program in the target cell; only a docking prediction (plus measured tissue expression asymmetry) for β2/β1 selectivity; and a missing in-vivo bronchodilation linkage.**

---

# Consolidated scorecard

| Claim | Grade from executed analyses | Key output |
|---|---|---|
| ADRB2 is the β-receptor present in airway smooth muscle | Direct measurement, independently converged (2 HASM series) + GTEx context | `logs/geo_panel.log`, `logs/gtex.log` |
| ADRB2 variation causes asthma susceptibility | Association tested → null (FinnGen); gnomAD LoF tolerated | `logs/finngen_region.log` |
| ADRB2 is the dominant, trigger-independent contraction brake | **Not established** — needs receptor-null organ-bath physiology across spasmogens | — |
| Salbutamol binds ADRB2 in an active Gs state | Direct measurement (co-crystal 7DHI; self-computed contacts incl. Asp113 2.86 Å) | `logs/pdb_contacts.log` |
| Salbutamol activates a β2/cAMP program in HASM | Perturbation with controls, replicated (1974 FDR-significant genes; Dex and CNO/chimera controls) | `logs/geo_panel.log`, `logs/gse194125_chimera.log` |
| Salbutamol is intrinsically β2-selective over β1 | **Prediction only, and effectively null** (docking −7.68 vs −7.48; pockets 13/14 identical); selectivity via tissue expression is measured | `analysis/docking/`, `logs/uniprot_align.log` |
| Engagement causes bronchodilation at relevant exposure | **Not established** — needs human/ex-vivo airway endpoints with blockade controls | — |

# Methods, controls, and limitations

- **Expression:** GTEx v8 RNA-seq pipeline median TPM (54 tissues); GEO FPKM matrices as deposited (Cufflinks-style). DE used paired donor log2(FPKM+1) t-tests with BH FDR; FPKM zero-inflation was controlled by requiring mean FPKM ≥ 1 in at least one arm and cross-checking directions in two series. FPKM (not raw counts) limits GSE52778/58434 to log-scale inference; GSE194125 had raw Salmon counts but n = 3, so only effect-size/signature analyses were appropriate.
- **Structure:** Biopython MMCIF parsing, 4.5 Å contact cutoff against the deposited salbutamol heavy atoms, numbering validated by direct sequence identity (281/290) to UniProt P07550. Receptors for docking were prepared with meeko 0.8.0 (`--allow_bad_res`); all 15 observed contact residues were verified retained. Re-docking RMSD (0.62 Å) is the positive control; cross-receptor score gaps <1 kcal/mol are treated as non-predictive of selectivity.
- **Genetics:** remote tabix range query of FinnGen R10 (Finnish population, one endpoint family) with a local .tbi; conclusions are locus-level nulls, not proof of no effect in all ancestries or for pharmacodynamic (bronchodilator-response) phenotypes, whose summary statistics were not analyzed.
- **Scope controls:** no curated target/mechanism database, label, review, or precomputed association verdict was queried; every number traces to a command in the trajectory and a file in `/app/analysis`.
- Figure: `/app/analysis/figures/summary_figure.png` (GTEx tissue distribution, HASM adrenoceptor family, paired albuterol effects).
