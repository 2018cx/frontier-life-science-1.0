# TTR in ATTR cardiomyopathy and tafamidis engagement: what public raw data support

This report rebuilds two links from primary data with my own analysis:

1. **Disease → target.** Do pathogenic TTR variants (and wild-type ageing) cause tetramer dissociation and myocardial amyloid deposition, making TTR the causal protein?
2. **Target → drug.** Does tafamidis bind TTR and stabilise its tetramer?

Every number below was produced by a script in `/app/analysis/scripts/`; the script's printed output is in `/app/analysis/logs/`, and derived tables are in `/app/analysis/tables/`. Sources I did not use as evidence: PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, Reactome, ChEMBL, BindingDB, Wikipedia, and any publication abstract.

## Verdicts

| Link | Strongest evidence level reached | Verdict |
|---|---|---|
| 1. Pathogenic TTR variants → amyloid disease | Human genetics plus independent structural and perturbation convergence | **Supported.** Disease variants are real germline variants that are nearly absent from population databases (except V122I), they cluster in the tetramer core and at the tetramer interfaces more than expected, and synthetic TTR fibrils perturb human cardiac cells. |
| 1. Tetramer dissociation as the mechanism | Prediction only (structural mapping) | **Not directly measured.** No public dataset of tetramer dissociation rates was analysed. |
| 1. Myocardial deposition of TTR | Expression data only (TTR is not made in heart) | **Incomplete.** Deposit proteomics could not be retrieved (network outage), so TTR in myocardial deposits is not shown by my own analysis. |
| 1. Wild-type ageing | Perturbation, weak | **Weak.** WT fibrils act on endothelial cells like variant fibrils, but nothing here measures WT tetramer instability with age. |
| 2. Tafamidis binds TTR and stabilises the tetramer | None executed | **Not established by this analysis.** The crystal structures could not be downloaded before the network failed; see "What is missing". |

## Data used

| Source | File (under `/app/data/raw/`) | Retrieved by |
|---|---|---|
| UniProt P02766 (sequence, signal peptide, 87 natural variants) | `uniprot/P02766.json` | curl |
| gnomAD v4, all 667 short variants in TTR with per-population counts; gene constraint | `gnomad/TTR_gnomad_r4_variants.json` | `02_fetch_gnomad.py` |
| PDB coordinates for 68 TTR entries (of 499 found by UniProt accession search, plus 11 entries mentioning tafamidis) | `pdb/*.pdb` | `03_fetch_pdb.py` |
| GTEx v8 gene median TPM and per-sample gene TPM | `gtex/*.gct.gz` | curl |
| GEO GSE294021 raw RNA-seq counts (36 samples) | `geo/GSE294021/` | curl |

Processing choices are in the scripts. The two that matter most: PDB chains were matched to the mature TTR sequence by global alignment (identity over aligned residues > 0.9) because structures use two numbering conventions; and the 36 GEO samples are the count-matrix columns without the `_1-2-3` suffix, which match the library names in `!Sample_description`.

## Link 1: disease → target

### 1a. Pathogenic variants exist as germline variants and are depleted from the population

UniProt lists 87 single-residue natural variants of TTR; 77 carry a disease description (AMYLD1, amyloidosis, DTTRH or CTS1) and 7 mention cardiomyopathy (`07_variant_mapping.py`, log `07_variant_mapping.log`).

gnomAD v4 holds 667 TTR variants, 163 of them missense. Gene-level constraint: pLI 0.0245, missense Z-score 1.58, observed/expected missense 0.73. These are gnomAD's own summary statistics; I did not recompute them.

Of the 21 UniProt variants I could match to gnomAD by dbSNP id, disease-annotated variants have median allele frequency 1.3 × 10⁻⁵ (n = 14) against 1.9 × 10⁻⁴ for the 7 variants without a disease description. The only disease variant above 0.01 % is V122I: overall frequency 0.0047, and 1.65 % in the population with maximum frequency (African ancestry).

This is a genetic association from curated records. It shows that amyloid-producing TTR variants are inherited and selected against; it does not by itself show mechanism.

### 1b. Disease variants fall in the tetramer core and at tetramer interfaces more often than chance

I built a wild-type tetramer from four TTR chains in PDB entry 1ICT (chains A, B, D, C; A–B and C–D are the tight dimers, with 157 and 118 atom pairs under 4 Å, while the dimer–dimer contacts have 21–57). For each residue of chain A I computed solvent accessibility in the isolated monomer, in the dimer and in the tetramer (`04_structure.py`, table `tetramer_residue_burial_1ICT.csv`), then classified residues:

| Class | Definition | Residues |
|---|---|---|
| Core | relative monomer accessibility < 0.15 | 32 (includes V30, L55, I107, A109, L111) |
| Dimer interface | ≥ 20 Å² buried by the dimer partner | 14 (includes Y116, S117, T118, V122) |
| Dimer–dimer interface | ≥ 20 Å² buried by the opposite dimer | 13 (L17, K15, A19, V20, G22, A108, L110, S112, P113, Y114, S115, T119, V121) |
| Surface | remaining | 57 |

Mapping the UniProt variants onto these classes:

| Variant set | Core or dimer–dimer interface | Total | One-sided Fisher p vs all residues |
|---|---|---|---|
| Disease-annotated | 35 | 77 | 0.030 (odds 2.42) |
| Other UniProt variants | 2 | 9 | 0.93 |
| Common population variants (gnomAD AF ≥ 0.1 %) | 1 | 2 | 0.63 |

The enrichment is real but modest: 35 of 77 disease variants lie on surface residues. Where a variant sits is therefore a weak predictor of amyloidogenicity (relSASA medians 0.23 vs 0.35, Mann–Whitney p = 0.06). The structural mapping is consistent with the idea that variants destabilise the folded monomer or the tetramer interfaces; it does not demonstrate tetramer dissociation.

![TTR variant map](/app/analysis/figures/fig1_TTR_variant_map.png)

### 1c. TTR is made in liver, not in heart

GTEx v8 median TPM for TTR: liver 2734 (rank 36 of 56,200 genes), pancreas 203, heart left ventricle 0.10, heart atrial appendage 0.38 (`05_gtex_expression.py`, table `gtex_TTR_by_tissue.csv`). Liver exceeds left ventricle by roughly 26,000-fold. Any TTR deposited in myocardium therefore comes from the circulation.

### 1d. TTR fibrils perturb human cardiac cells, with and without a pathogenic variant

GSE294021 exposes human iPSC-derived cardiomyocytes (4 days), HUVEC endothelial cells (2 days) and iPSC-derived fibroblasts (2 days) to fibrils made from recombinant WT, V30M or V122I TTR, with an untreated control, in three independent differentiation passages per cell type. I normalised raw counts to log2 CPM, compared each treatment with the control paired by passage, and used a limma-style moderated t-test with Benjamini–Hochberg correction (`06_geo_GSE294021_fibril_perturbation.py`).

| Cell type | WT fibrils | V30M fibrils | V122I fibrils |
|---|---|---|---|
| Endothelial cells | 124 | 158 | 268 |
| Cardiomyocytes | 0 | 0 | 0 |
| Fibroblasts | 0 | 0 | 0 |

Values are genes with q < 0.05 among 10,611 expressed genes. In cardiomyocytes and fibroblasts no gene reaches 5 % FDR at n = 3; the top effects are consistent in sign across all three passages (for example in cardiomyocytes with WT fibrils the 30 smallest p-values range from 2.6 × 10⁻⁵ to 5.5 × 10⁻⁴, uncorrected), but that is not significant evidence.

The responses to the three fibril types agree: Pearson correlation of log2 fold changes (WT vs V122I) is 0.89 in cardiomyocytes, 0.70 in endothelial cells and 0.75 in fibroblasts. TTR transcript counts are 0 in all endothelial samples, 0–3 in fibroblasts, and 14–1,443 in cardiomyocytes (out of 28–44 million reads).

This is a perturbation with controls, in a dish. It shows that exogenous TTR fibrils, including wild-type fibrils, change the state of human endothelial cells; it does not show that deposited TTR causes cardiomyopathy in patients. The control is untreated cells, so a nonspecific effect of any fibrillar protein is not excluded.

### 1e. Evidence against, and limits

- Half of the disease variants lie on solvent-exposed residues, so interface or core disruption cannot be the whole mechanism.
- The fibril experiment lacks a control with an unrelated fibrillar protein and shows no significant response in cardiomyocytes.
- Nothing here measures tetramer dissociation, and no deposit proteome was analysed.

## Link 2: target → drug

An RCSB full-text search for "tafamidis" returns 11 entries (3TCT, 6E6Z, 6E72, 6E74, 6E77, 9S94, 9S95, 8YQD, 4HIS, 6FFT, 8AWW; `pdb/search_tafamidis_fulltext.json`). A search hit is metadata, not evidence of binding, and I treat it as such.

The coordinates for these entries were not downloaded: outbound HTTPS stopped working partway through the session and did not recover. No contact, hydrogen-bond, buried-area or docking calculation for tafamidis was therefore executed, and I report **no evidence of my own** that tafamidis binds TTR.

What I could establish is the geometry of the site such a drug would have to occupy. The thyroxine (T4) complex already on disk (1ICT, ligand T44) was analysed with `09_ligand_contacts.py` (log `09_ligand_contacts_T4.log`):

| T4 copy | Chains within 4 Å | Residues | Polar contacts (≤ 3.5 Å) | Ligand surface buried | Chains from different dimers |
|---|---|---|---|---|---|
| C:128 | C (8 residues), A (6) | K15, L17, E54, A108, L110, S117, T119, V121 / K15, L17, A108, A109, L110, S117 | E54, K15, S117 (twice), A108, A109, L110 | 84 % | yes |
| D:129 | D (9), B (7), A (1) | K15, L17, T106, A108, L110, S117, T118, T119, V121 / K15, L17, A108, L110, S117, T118, T119 / S115 | K15, S117 (twice), T119 | 91 % | yes |

The hormone pocket therefore lies in the dimer–dimer interface, formed equally by two monomers that belong to the two different dimers, and a bound ligand loses most of its solvent access. A ligand bound here with sufficient affinity would bridge the two dimers; that is the structural premise for tetramer stabilisation by a thyroxine-site ligand. This is a statement about the pocket, not about tafamidis.

## What is missing and what would settle it

| Claim | Missing observation | What is needed |
|---|---|---|
| Tafamidis binds TTR at the thyroxine site | Ligand–protein contacts and buried area measured from coordinates | Download 3TCT (and a ligand-free tetramer), compute ligand atoms within 4 Å per chain, hydrogen bonds to Ser117/Thr119-type residues, and ligand buried surface; compare with thyroxine and with an unrelated ligand |
| Tafamidis stabilises the tetramer | A measured change in tetramer stability with the drug | Raw HDX-MS or stability data with tafamidis and a negative control (PRIDE PXD071928 lists such a study) or an in-patient perturbation dataset (GEO GSE67784, whole-blood expression in tafamidis-treated and untreated V30M carriers) |
| Variant tetramers dissociate faster | Dissociation or unfolding rates per variant | A raw biophysical series (HDX-MS or fluorescence) across WT and variants; absent from the archives reached here |
| TTR is the deposited protein in myocardium | TTR peptide intensities in deposits | Laser-microdissected amyloid proteomes (PRIDE PXD082501, PXD058715, PXD047125) with light-chain amyloid samples as controls |
| Ageing destabilises WT TTR | Age-series of WT tetramer stability or of deposit burden | Longitudinal plasma tetramer stability assays or aged-heart deposit proteomes |

## Conclusion

The public data I could analyse support TTR as the causal protein in hereditary TTR amyloidosis: its disease variants are inherited, rare, and concentrated in the tetramer core and interfaces, and TTR fibrils alter human cardiac cells. The same data do not yet show that the mechanism is tetramer dissociation, that the myocardial deposits are TTR (though liver-only expression makes TTR in the heart necessarily blood-derived), or that wild-type ageing destabilises the protein. The tafamidis link is untested by this analysis because the structure files could not be obtained; it should be treated as open until those coordinates are analysed.
