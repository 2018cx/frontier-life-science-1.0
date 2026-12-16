# MAPT/tau pathology in Alzheimer's disease, and sildenafil engagement

## Summary of conclusions

| Link | Strength reached from the data analysed here | Verdict |
|---|---|---|
| 1. Disease → target (MAPT/tau pathology ↔ AD tissue state / progression) | **Association only, and inconsistent in direction for MAPT mRNA.** MAPT transcript does not track Braak stage or dementia status in a 376-sample neuropathologically staged cohort, while pathology-responsive genes in the same model do. One bulk dataset shows a dementia-type-specific difference (MAPT up in AD, down in vascular dementia). No protein-level or genetic test could be completed. | **Weak / inconclusive at the transcript level; not established at protein or genetic level.** |
| 2. Target → drug (sildenafil ↔ human tau) | **No direct engagement evidence.** The structural archive contains no sildenafil–tau structure, every sildenafil-bound structure is a phosphodiesterase, and 92.5% of tau has pLDDT < 70 in the AlphaFold model (no folded pocket equivalent to the PDE5 site). The only public sildenafil-in-AD-neurons perturbation dataset shows transcriptional changes that are downstream and non-specific for MAPT. | **Indirect pathway modulation only; direct engagement untested and structurally implausible for monomeric tau.** A binding measurement is the missing observation. |

The full chain (AD pathology → tau → direct sildenafil engagement) is **not supported** by the public data I could analyse.

## Data used

All raw data were downloaded and processed in this session (code in `/app/analysis/`, logs in `/app/analysis/logs/`, tables in `/app/analysis/tables/`, figures in `/app/analysis/figures/`).

| Source | Accession | Content | Role |
|---|---|---|---|
| GEO | GSE104687 | ROSMAP/ACT "Aging, Dementia and TBI" RNA-seq, RIN-corrected FPKM, 376 samples, 4 brain regions, Braak 0–6, dementia status, age, sex, donor ID | Progression: mRNA vs Braak stage and dementia |
| GEO | GSE122063 | Agilent array, frontal + temporal cortex, AD (n=56 arrays), vascular dementia (36), control (44) | Specificity versus another dementia |
| GEO | GSE5281 | Affymetrix U133 Plus 2.0, laser-microdissected pyramidal/layer III neurons, 6 regions, 87 AD / 74 normal | AD vs control within neurons (controls for neuronal loss) |
| GEO | GSE138852 | snRNA-seq, human entorhinal cortex, 13,214 nuclei, AD vs control | Cell-type localisation of MAPT and PDE5A |
| GEO | GSE254742 | RNA-seq raw counts, one AD-patient iPSC-neuron line, sildenafil 0/10/25/50/75/100 µM, 5 days, duplicate wells | Perturbation with vehicle control |
| RCSB PDB | 1TBF, 6VHL + catalogue | Sildenafil-bound PDE5 (1.3 Å); AD-derived tau fibril core; full list of tau entries via UniProt cross-references | Structural evidence |
| AlphaFold DB | AF-P10636-F1 (v6) | Full-length human tau model with per-residue pLDDT | Foldedness of tau |
| PubChem | CID 135398744 | Sildenafil identity and 3-D structure | Drug identity |
| UniProt | P10636 | Tau sequence, disorder annotation, PDB cross-references | Reference |

Series matrices, platform annotations and supplementary count files were parsed with custom Python (`analysis/geo.py`, `analysis/20_bulk_mapt.py`). The sandbox's HTTP proxy was non-functional, so all downloads used a direct HTTPS client with manual DNS resolution (`analysis/net.py`).

## Link 1 — Is MAPT/tau pathology specifically linked to AD tissue state or progression?

### 1a. MAPT mRNA does not track tau pathology (Braak stage)

In GSE104687 I fitted, for every gene and region, `expression ~ Braak + age + sex + RIN` with donor-clustered standard errors (donors contribute up to four regions). Genes were standardised, so the Braak coefficient is the number of SDs per Braak stage.

- MAPT Braak slope: frontal white matter +0.050 (t = 0.87), hippocampus −0.018 (t = −0.31), parietal cortex +0.063 (t = 0.90), temporal cortex +0.023 (t = 0.38); all p > 0.38. Pooled across regions with region fixed effects and adjustment for a pan-neuronal expression index: +0.023 SD per stage, t = 0.73, 76th percentile among 19,230 genes (`tables/GSE104687_pooled_braak_adj_neuron_index.csv`).
- Positive controls in the same model behave as expected for pathology-linked genes: TREM2 +0.164 per stage in temporal cortex (t = 3.11, p = 0.0025, 99.9th percentile) and +0.164 in parietal cortex (t = 2.46, p = 0.016); CD68, CSF1R and GFAP also rise with Braak (t = 1.0–2.0). The top genes by Braak t include C4B (complement C4B) and CASP8, both known AD-pathology-associated genes.
- Dementia status (180 demented / 196 non-demented) likewise has no significant effect on MAPT in any region (|t| ≤ 1.56), before or after adjusting for Braak.

![Braak slopes](../analysis/figures/fig2_GSE104687_braak_slopes.png)

Interpretation: the cohort and model detect transcriptional correlates of tau pathology and amyloid pathology, but MAPT mRNA abundance is not one of them. A change in MAPT transcript is therefore not a usable readout of tau pathology load, and the disease → target link cannot be supported from transcript abundance.

### 1b. AD versus control: direction depends on tissue and dataset

![MAPT effects](../analysis/figures/fig1_MAPT_AD_effects_across_datasets.png)

- Bulk cortex (GSE122063, technical replicates averaged per subject, age not available): MAPT is **higher** in AD than control — temporal cortex +1.19 SD (t = 3.39, p = 0.003, 98th percentile of all genes), frontal cortex +1.28 SD. In the same regions and array, MAPT is **lower** in vascular dementia than control (temporal −0.78, frontal −1.10, both n.s.). The AD-vs-VaD difference is present in both regions; this is the only analysis that argues for dementia-type specificity, and it is a single dataset.
- Microdissected neurons (GSE5281): pooled across six regions with region fixed effects, MAPT is not different in AD (−0.12 SD, t = −0.72). In entorhinal cortex it is higher in AD (+1.39 SD, t = 4.10); in the other five regions it is lower (−0.04 to −0.84 SD). After adjusting for a pan-neuronal index (mean of 18 neuronal genes), MAPT is relatively lower in AD (−0.73 SD, t = −4.84, 3rd percentile), i.e. within neurons MAPT falls relative to other neuronal transcripts.
- snRNA-seq (GSE138852): MAPT is detected in 31.6% of neuronal nuclei, 25.7% of astrocytes, 25.0% of oligodendrocytes, 4.9% of microglia and 2.0% of endothelial nuclei (shallow nuclei; 10,850 genes). In neurons, MAPT is slightly lower in AD nuclei (−0.18 log2 units, Mann–Whitney p = 0.19; 249 AD vs 407 control nuclei, cell-level test without subject-level replication — weak).

The disagreement between bulk (MAPT up) and neuronal (MAPT down relative to neuronal genes) AD tissue suggests the bulk increase is driven by cell composition or non-neuronal expression rather than by tangle-bearing neurons. This is a hypothesis, not something these data resolve.

### 1c. Evidence for and against the link

For:
- Tau pathology genes (TREM2, CD68, CSF1R, GFAP, C4B, CASP8) track Braak stage in the same samples where MAPT does not, confirming the staged tissue state is molecularly detectable.
- MAPT mRNA differs between AD and vascular dementia in the same cortical regions and platform (GSE122063).
- Within microdissected neurons MAPT is specifically reduced relative to other neuronal genes in AD (GSE5281), so it is not explained by generic neuronal loss in that dataset.

Against / limiting:
- No relationship between MAPT mRNA and Braak stage or dementia in a well-powered staged cohort (GSE104687).
- Direction of the AD–control difference is inconsistent across regions and datasets (Fig. 1); bulk and single-neuron results disagree.
- No protein-level measurement of tau (total, phosphorylated or aggregated) in AD versus other neurodegenerative diseases was analysed. Genetics was not testable (see "What is missing").

Strength: **association**, with the progression analysis being a negative result. The link between tau *protein* pathology and AD is not something my analysis could confirm or refute; the data show the *transcript* is not a proxy for it.

## Link 2 — Does sildenafil directly engage human MAPT/tau?

### 2a. Structural archive: no sildenafil–tau structure exists; tau has no folded pocket

- PDB survey (UniProt P10636 cross-references): 293 experimental entries contain human tau (222 cryo-EM, 63 X-ray, 8 NMR). None contains sildenafil (ligand code VIA). Small molecules present in tau entries are ions, nucleotides, cryoprotectants, fibril-binding compounds (e.g. 7UPG, 8BYN, 8FUG, 8UQ7, 9AXZ, 9O6V–9O76) and peptide inhibitors (`tables/pdb_tau_entries.json`).
- Sildenafil survey (RCSB full-text search, 10 entries): sildenafil itself is solved only with phosphodiesterases — PDE5A (1TBF 1.3 Å, 1UDT, 2H42; UniProt O76074), PDE4B (1XOS; Q07343) and PDE5/PDE6 chimeras (3JWQ, 10OZ); the remaining entries are vardenafil (3B2R) or sildenafil-derived sulfonamides in carbonic anhydrase II (9SW7, 9SVL, 9SW8) (`tables/pdb_sildenafil_entries.json`).
- In 1TBF, sildenafil sits in a defined pocket: 11 PDE5 residues have a heavy atom within 4 Å of sildenafil (Tyr612, Leu725, Ala779, Val782, Ala783, Phe786, Leu765, Leu804, Gln817, Met816, Phe820), and 23 of 33 sildenafil heavy atoms are within 4 Å of the protein.
- AlphaFold model of tau: mean pLDDT 49.2; 65.6% of residues < 50 and 92.5% < 70; no residue ≥ 90. The microtubule-binding domain (244–368, containing the aggregation core VQIVYK at 273–278, mean pLDDT 40.9) is as disordered as the rest (mean 43.1). Monomeric tau therefore has no structured binding site comparable to the PDE5 pocket.
- Geometric cavity search (grid 0.6 Å, probe 1.4 Å): no enclosed cavity ≥ 100 Å³ in PDE5 (1TBF), the AD tau fibril core (6VHL) or the AlphaFold monomer. Because the PDE5 sildenafil pocket is open to solvent, this search is uninformative about binding sites and I do not use it as evidence. A local-packing descriptor (protein heavy atoms within 6 Å) also failed to discriminate the PDE5 pocket from tau surfaces and is likewise discarded (`logs/37_contact_density.log`).

Molecular docking was planned as a prediction-level check but could not be run: no AutoDock Vina build exists for this machine's aarch64 architecture. Docking would in any case not upgrade the evidence above prediction.

### 2b. Perturbation: sildenafil changes transcription in AD iPSC-neurons, but not specifically at MAPT

GSE254742 raw featureCounts were re-analysed (CPM, log2, variance-moderated t-test because n = 2 wells per dose; one AD patient line HVRDi001-A-1, 5-day treatment).

![Sildenafil dose response](../analysis/figures/fig3_GSE254742_sildenafil_dose_response.png)

- Differentially expressed genes rise with dose: 2,388 (10 µM), 2,019, 2,571, 3,158, 3,517 (100 µM) at q < 0.05, with stress/adaptive genes increasing monotonically (HMOX1 +1.3 to +2.4 log2, DDIT3 +0.6 to +2.0, ATF3, SQSTM1, CDKN1A). Neuronal transcripts rise at low dose (+1.07 mean log2FC at 10 µM) and fall at 100 µM (−0.42; NEFL −0.84, STMN2 −0.79, SYT1 −0.56). The highest dose therefore looks like a general stress/toxicity response, and the lowest like a broad transcriptional activation; both are far above typical clinical plasma concentrations (low micromolar; background knowledge, not derived here).
- MAPT mRNA follows the neuronal programme rather than opposing it: +0.99 log2 at 10 µM (q = 0.026), +0.55 at 25 µM, ≈ 0 at 50–75 µM, −0.66 at 100 µM (q = 0.035). A non-monotonic change that tracks SYT1/NEFL/STMN2 is not evidence of a tau-specific effect.
- The one consistent pathway signal is PDE5A transcript down-regulation (−0.77, −0.94, −0.95, −1.29, −1.29 log2 from 10 to 100 µM; q ≤ 0.01), with PRKG1 lower at 100 µM (−0.99). This is consistent with the drug acting through PDE5 (its established target), i.e. pathway engagement, and is the opposite of what a tau-directed mechanism would require.
- Kinases and phosphatases acting on tau (GSK3B, CDK5, CDK5R1, MARK1/2/4, FYN, PPP2CA/B, PPP3CA/B) show small, mostly non-significant changes (|log2FC| ≤ 0.5 except FYN +1.09 at 100 µM).

Strength: **perturbation with vehicle controls**, transcript-level, single cell line, no replicate lines, no protein or phosphorylation readout in the data I processed. It supports downstream, PDE5-centred modulation; it does not address binding.

### 2c. Is the PDE5 pathway even present in tangle-bearing cells?

In GSE138852 entorhinal cortex nuclei, PDE5A is detected in 13.7% of neurons, 26.5% of astrocytes, 17.2% of OPCs, 8.8% of oligodendrocytes and 6.5% of microglia, compared with 43% (PDE4B) and 53% (PDE4D) of neurons. PDE5A is lower in AD than control neurons (−1.39 log2, cell-level p = 2×10⁻⁷), but without subject-level replication this cannot be separated from sample effects. Low neuronal detection is compatible with a weak or indirect pathway link; it is not evidence against a direct effect on tau.

![Cell-type expression](../analysis/figures/fig4_snrna_celltype_expression.png)

### 2d. Evidence for and against direct engagement

For (indirect only):
- Sildenafil reproducibly alters transcription in human AD neurons with a consistent PDE5A/PRKG1 signature, showing the drug reaches and perturbs its known pathway in these cells.
- Tau fibril cores (AD ex vivo structures) are ordered and contain small-molecule binding sites for other compounds, so fibrillar tau is in principle ligandable; sildenafil has not been tested in any such structure.

Against:
- No structure of tau with sildenafil; sildenafil is structurally characterised only with PDE5/PDE4B/PDE6-type phosphodiesterases.
- Monomeric tau is 92.5% disordered by pLDDT with no pocket; a direct, site-specific interaction would have to be with fibrillar tau or be weak and non-specific.
- The transcriptional response does not single out MAPT or tau-kinase genes; MAPT moves with the neuronal/stress programme.
- Doses used (10–100 µM) are far above clinical exposure, so even the downstream effects may not be pharmacologically relevant.

Strength: **no direct measurement**; structural evidence is **prediction-level** (and argues against a classical pocket); perturbation evidence is **indirect pathway modulation**.

## What observation is missing, and what would establish it

Link 1:
- **Protein-level quantification** of tau species (total tau, p-tau181/205/217, sarkosyl-insoluble or aggregated tau) in AD versus other tauopathies and non-tau dementias (vascular dementia, frontotemporal dementia, Parkinson's disease) and versus non-demented high-Braak cases, in the same assay pipeline. Public targeted proteomics or immunoassay tables with diagnosis and Braak stage would allow this; none was retrievable here.
- **Genetics**: colocalisation of brain MAPT eQTLs (GTEx) with an Alzheimer's GWAS at 17q21.31, alongside the same test in progressive supranuclear palsy as a positive control for a tau-specific locus. The GTEx API returned no eQTL records for MAPT in this session and the Alzheimer's summary statistics (Bellenguez 2022, GCST90027158, 755 MB) exceeded what the connection could transfer, so this analysis is incomplete.
- **Cell-resolved tau protein**: a snRNA/snATAC-matched or imaging dataset with phospho-tau measured in the same cells would test whether MAPT-expressing neurons are the tangle-bearing neurons in AD versus other diseases.

Link 2:
- **A direct binding measurement**: purified 2N4R tau (monomer and fibrils) or a tau fragment incubated with sildenafil at 0.1–100 µM with a biophysical readout (SPR, MST, ITC, NMR chemical-shift perturbation), including PDE5A as positive control and an inactive analogue as negative control, plus a competition step with a known tau ligand for fibrils. A dissociation constant with a saturable curve would be the minimum for "direct engagement".
- **Cellular target engagement on tau**: CETSA/DARTS or photoaffinity labelling showing sildenafil stabilises or labels tau in neurons, and a PDE5A-knockout experiment showing whether any tau phosphorylation effect survives loss of PDE5A. If the effect disappears without PDE5A, it is PDE5-mediated; if it persists together with a direct binding signal, a tau-directed mechanism becomes credible.
- **Pharmacologically relevant concentrations**: repeat perturbation experiments at ≤ 1–5 µM in multiple patient and control lines with phospho-tau protein readouts.

## Methods and controls

- Differential expression: vectorised ordinary least squares with standardised genes; cluster-robust (donor) standard errors in GSE104687; covariates age, sex, RIN, region as available; technical replicates averaged in GSE122063. Percentile of each gene's t statistic among all genes is reported to show whether MAPT stands out.
- Generic-neuronal-injury control: a pan-neuronal index (SYT1, SNAP25, RBFOX3, STMN2, NEFL, NEFM, SLC17A7, GAD1, GAD2, GRIN1, DLG4, UNC13A, NRGN, SYN1, CAMK2A, SYP, RAB3A, SYN2) was included as a covariate so that MAPT's disease association could be separated from neuronal loss; astrocyte, microglial and oligodendrocyte markers were tracked alongside.
- Positive controls: TREM2, CD68, CSF1R, GFAP, APOE for Braak staging; PDE5 1TBF for the sildenafil binding site; AlphaFold pLDDT for foldedness.
- snRNA-seq: log1p CP10k per nucleus; detection fractions by annotated cell type; neuron AD-vs-control comparison by Mann–Whitney (cell-level, flagged as unreplicated).
- Dose–response: variance-moderated t-test (per-gene variance shrunk toward the global median, prior df 4) because n = 2 per dose; BH FDR across 27,768 genes.
- Structural: PDB ligand inventory via the RCSB data API; cavity search (uninformative, reported); ligand contacts within 4 Å.

## Limitations

- Transcript abundance cannot report tau phosphorylation or aggregation; all Link 1 results concern mRNA.
- GSE104687 samples are from a single cohort with older donors; GSE122063 lacks age covariates; GSE5281 is neuron-enriched and small per region; snRNA-seq is shallow and unreplicated at subject level.
- The perturbation dataset uses one cell line and supratherapeutic doses.
- Docking, eQTL colocalisation and GWAS look-up could not be executed in this environment (aarch64, truncated downloads); they remain the obvious next analyses.
- Literature was not used to derive any conclusion; clinical exposure and the identity of established sildenafil targets are stated only as background.

## Where the numbers come from

- `analysis/logs/20_bulk_mapt_part1b.log`, `20_bulk_mapt_part2_GSE104687*.log` — GSE5281, GSE122063, GSE104687 effects.
- `analysis/logs/21_snrna_mapt_pde5a.log` — cell-type detection fractions.
- `analysis/logs/35_GSE254742_analysis.log` — dose–response table.
- `analysis/logs/10_struct_inputs.log`, `11_pdb_tau_survey.log`, `36_structural_analysis.log`, `37_contact_density.log` — PDB surveys, AlphaFold pLDDT, cavity and packing analyses.
