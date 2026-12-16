# ACLY in atherosclerotic cardiovascular disease and bempedoic acid engagement

## Summary

The two requested links are not equally strong.

1. **Disease–target (ACLY–ASCVD): moderate association with limited convergence, not causality.** Human genetic and GTEx data place ACLY cis-regulation in the ACLY locus and show nominal overlap with LDL-cholesterol associations, while ACLY is expressed in artery and other tissues. However, the locus has no genome-wide significant LDL signal in the raw summary-statistic region examined, the sparse CAD dataset examined does not support the locus, and an exploratory cis-eQTL Mendelian-randomization test is null and underpowered. The public data therefore do not establish that changing human ACLY expression causes LDL-cholesterol or ASCVD risk. The missing observations are a well-powered colocalization/MR analysis using complete, assembly-harmonized LDL and CAD summary statistics and a perturbation experiment with target-engagement controls.

2. **Target–drug (ACLY–bempedoic acid): chemical feasibility and indirect prediction only, not direct measurement.** PubChem raw chemical records establish bempedoic acid (CID 10472693) and a CoA thioester named ETC-1002-CoA (CID 71462327); graph comparison shows that ETC-1002-CoA retains 23 of the 24 heavy atoms of bempedoic acid and is the corresponding acyl-CoA structure. ACLY structures show that ACLY binds CoA, citrate, acetyl-CoA, oxaloacetate, and CoA-conjugated ligands, but none contains bempedoic acid or ETC-1002-CoA. The only retrieved bempedoic-acid–protein complex is a PPARalpha structure (PDB 9T5S), not ACLY. PubChem's raw assay summary has no ACLY rows for either CID. The missing observations are direct biochemical binding/inhibition with recombinant human ACLY (both parent drug and ETC-1002-CoA, with controls), measurement of ETC-1002-CoA formation in relevant human cells/tissues, and target-occupancy or resistance-mutant evidence in cells.

The detailed provenance and calculations follow. Code and intermediate results are under `/app/analysis/` and `/app/data/raw/`; the consolidated numeric table is `/app/analysis/tables/evidence_summary.json`.

## 1. Disease–target: ACLY and LDL-cholesterol/ASCVD

### 1.1 Data and processing

- **GTEx v8 median expression (raw API records):** I queried the GTEx portal for ACLY (GENCODE `ENSG00000131473.16`) across all 54 tissues and saved the 54 tissue-median TPM records in `gtex_acly_median.json`. I compared artery, liver, skeletal muscle, heart, blood, and cultured fibroblasts and calculated an expression-specificity index from the 54 tissue medians (`produce_final_tables.py`).
- **GTEx cis-eQTLs:** I downloaded the Artery_Coronary eQTL file from the EBI eQTL Catalogue and used the Tabix index and HTTP range requests to extract ACLY gene-body records (`final_extract_gtex_acly.py`). I also queried the GTEx single-tissue eQTL endpoint for ACLY, retaining the returned per-tissue associations in `gtex_acly_singleTissueEqtl.json`, and queried Ensembl for the reported lead variants' consequences and mappings.
- **LDL-cholesterol GWAS:** Starting from the GWAS Catalog study metadata only to locate the summary-statistics file, I downloaded the European/East Asian LDL GWAS `GCST90018961` harmonized summary statistics using remote Tabix extraction and extracted the ACLY region on GRCh38 (`17:41,850,000–41,950,000`). The extracted header and 500 variant rows are in `GCST90018961_acly_region.tsv`.
- **Coronary artery disease GWAS:** I downloaded the pre-harmonized `GCST90081466` CAD file (410,331 rows) and queried ACLY regional windows directly with Python. The file's metadata labels it GRCh38, but the file is sparse and not harmonized; I therefore treat it as a limited auxiliary check, not a definitive CAD test.
- **Human rare variation:** I queried NCBI ClinVar eSummary for `ACLY[gene]` (176 records) and downloaded gnomAD v2.1.1 gene constraint metrics for ACLY (`gnomad_v2_constraint.bgz`).
- **LD and harmonization:** I obtained 1000 Genomes CEU LD pairs around ACLY from Ensembl for the exploratory MR and allele-harmonized variants using the raw `ref`/`alt` fields in GTEx and `effect_allele`/`other_allele` fields in the LDL file.

### 1.2 Tissue expression

ACLY is broadly expressed and is not liver-selective in GTEx v8. Across 54 tissues the median tissue TPM was 38.73 (range 9.71–160.69). Selected medians were:

| Tissue | Median TPM |
|---|---:|
| Cultured fibroblasts | 160.69 |
| Artery – aorta | 58.48 |
| Artery – coronary | 53.23 |
| Artery – tibial | 53.12 |
| Whole blood | 17.36 |
| Liver | 12.95 |
| Skeletal muscle | 10.75 |
| Heart – left ventricle | 9.71 |

The median across the three artery samples was 53.23 TPM, versus 12.95 in liver and 10.75 in skeletal muscle. Using the 54 tissue medians, a simple specificity index `sum(1 - x/max) / (n - 1)` was 0.749, where 0 is ubiquitous and 1 is tissue-specific. This supports the limited claim that ACLY is expressed in human arterial tissue. It does not establish that arterial ACLY is causally relevant to atherosclerosis, nor does it support liver-selective ACLY expression.

### 1.3 Human cis-eQTL evidence

Directly from the raw Artery_Coronary eQTL file, the ACLY gene-body interval contained 151 unique ACLY association rows at 426 individuals, with median expression 53.23 TPM. The smallest returned gene-body p-value was 0.01697 and 24 returned variants had p < 0.05; none was near genome-wide significance and none was below 0.01. This is a weak localized artery signal. This file contains association records rather than a complete list of every tested variant–gene pair, so the 151-row count should not be used as the multiple-testing denominator.

The GTEx single-tissue eQTL endpoint returned 1,561 ACLY rows across 17 tissues. The strongest returned signals were in thyroid (`rs71155177`, p = 1.76e-17), artery tibial (`rs138963206`, p = 1.64e-7, NES = -0.1467), cultured fibroblasts (`rs62074954`, p = 1.47e-7, NES = 0.1305), coronary artery (`rs117596331`, p = 8.75e-6, NES = 0.6768), and left ventricle (`rs11079027`, p = 1.09e-5, NES = 0.1167). No rows were returned for liver or whole blood. The coronary-artery lead is a very rare distal variant (chromosome 17, position 42,403,179; 1000 Genomes/gnomAD frequency information was not common), so it should not be interpreted as a common-variant arterial effect. The tibial lead and the top fibroblast lead are common intronic variants (Ensembl consequence `intron_variant`); several other top variants map to intronic sites as well.

The presence of significant cis-eQTLs in thyroid, tibial artery, and fibroblasts, but only a modest gene-body tail in coronary artery, is consistent with tissue-dependent regulation and with the artery dataset being underpowered. It does not by itself establish a direction of effect on LDL or disease.

### 1.4 LDL-cholesterol genetic overlap

In the extracted GRCh38 LDL region, the 500 variant rows had a minimum p-value of 2.30e-4 at `rs62074954` (beta 0.0079, SE 0.0021). None reached genome-wide significance (p < 5e-8). There were 154 rsIDs shared between the LDL region and the GTEx ACLY eQTL records. The strongest shared variants were:

| Variant | Position (GRCh38) | LDL beta | LDL p | Best ACLY eQTL tissue | eQTL p | eQTL NES |
|---|---:|---:|---:|---|---:|---:|
| `rs62074954` | 41,884,877 | 0.0079 | 2.30e-4 | Cultured fibroblasts | 1.47e-7 | 0.1305 |
| `rs62076885` | 41,932,916 | 0.0072 | 3.45e-3 | Cultured fibroblasts | 2.36e-6 | 0.1224 |
| `rs62074958` | 41,894,106 | 0.0061 | 4.97e-3 | Cultured fibroblasts | 7.56e-6 | 0.1168 |
| `rs12952729` | 41,917,024 | -0.0090 | 6.90e-3 | Thyroid | 2.61e-8 | -0.2304 |
| `rs34031055` | 41,863,887 | -0.0076 | 8.07e-3 | Thyroid | 2.41e-10 | -0.2111 |

This is **nominal overlap/association evidence**, not colocalization evidence. A colocalization test cannot be claimed from nominal p-value overlap, and the LDL signal is not genome-wide significant in this extract. The variants that are strongest for expression are not necessarily those with the strongest LDL effects, and the direction is not consistent across the examples (`rs62074954` LDL beta positive and fibroblast NES positive; `rs12952729` LDL beta negative and thyroid NES negative).

### 1.5 CAD evidence and its limitation

The downloaded CAD file `GCST90081466` is a sparse pre-harmonized file (410,331 rows; metadata says `is_harmonised: false`). Only two variants in the entire file reached p < 5e-8, at chromosome 6 (p = 5.60e-20) and chromosome 19 (p = 3.08e-21), so the file is not a genome-wide dense CAD summary-statistic resource in the form downloaded. In windows around ACLY:

- GRCh38 position window 41.85–41.95 Mb: 76 rows, minimum p = 0.02431, zero with p < 5e-8, two with p < 0.05.
- Position window 40.02–40.09 Mb: 55 rows, minimum p = 0.07549, zero with p < 0.05.

The metadata's assembly label and the sparse regional coordinates are not sufficient for a definitive regional CAD claim. The positive conclusion is only that this downloaded CAD resource provides no supporting ACLY signal at conventional significance. It cannot be used to claim no CAD effect exists.

### 1.6 Exploratory Mendelian randomization

I used ACLY Artery_Tibial eQTL associations and the LDL region, harmonized alleles, selected four variants that were not in strong LD (r2 < 0.1) with one another, and ran an inverse-variance weighted calculation. The resulting estimate was:

- LDL beta per one-NES change in ACLY expression: **0.00159**
- SE: **0.0462**
- z: **0.034**
- p: **0.97**
- Instrument F statistics (approximate, because the GTEx API supplies p-values and NES rather than source regression SEs): **26.0, 17.7, 17.7, 17.7**

This is an exploratory null result, not a valid causal estimate. Three of the four instruments have identical reported NES and p-values and may reflect a collapsed or duplicated association pattern; the eQTL SEs were approximated from reported p-values; and no horizontal-pleiotropy or colocalization control was performed. A separate sensitivity check using all 130 allele-harmonized overlapping variants (87 concordant and 43 discordant effect signs) gave a naive all-variant IVW beta of 0.0448 (SE 0.0397, p = 0.258), but this is heavily affected by LD and duplicated signal.

### 1.7 Rare variation and gene constraint

ClinVar `ACLY` had 176 records: 129 uncertain-significance variants, 34 unclassified records, 6 pathogenic records, 5 benign, and 2 likely benign. The six pathogenic records are large copy-number/structural variants involving multiple genes, rather than ACLY point mutations with an ASCVD phenotype; most records had unspecified or unrelated traits. This is not evidence for an ACLY Mendelian ASCVD syndrome.

gnomAD v2.1.1 ACLY constraint metrics were mixed: pLI = 0.0836, pRec = 0.9164, LOEUF = 0.377, observed/expected pLoF = 15/61.29 (lof_z = 5.48), and no observed homozygous pLoF in that release. The metrics show some LoF depletion, but do not establish heterozygous ACLY loss of function as a common cause of ASCVD; heterozygous nature and sample-size limits must be considered.

### 1.8 Disease–target verdict

**Strength: association / partial independent convergence; not causal.** The evidence for the link is human tissue expression in arteries, common-variant cis-eQTLs in ACLY, and nominal overlap with an LDL association signal in the same region. The evidence against a strong claim is that the LDL signal is not genome-wide significant in the extracted data, the CAD resource is sparse and non-supportive, the exploratory MR is null/underpowered, rare-variant records do not define an ASCVD phenotype, and there is no performed perturbation with controls.

What would move this link to causal evidence:

1. Run a well-powered cis-eQTL MR and colocalization analysis of ACLY expression with LDL-cholesterol and CAD/MI using complete, harmonized summary statistics and LD-aware instruments.
2. Test whether allele-specific ACLY expression colocalizes with the LDL or CAD signal in human liver, artery, and broad tissues, using appropriate heterogeneity and pleiotropy controls.
3. Perturb ACLY in a relevant human cell system (e.g. CRISPR knockout/knockdown or controlled overexpression) and quantify LDL uptake/secretion and an ASCVD-relevant cellular phenotype with matched controls.

## 2. Target–drug: bempedoic acid and ACLY engagement

### 2.1 Chemical identity and the CoA conjugate

I downloaded the PubChem canonical/2D/3D records for bempedoic acid (CID 10472693) and its raw assay summary. RDKit analysis of the PubChem structure gave:

- Formula **C19H36O5**, molecular weight **344.492**, 24 heavy atoms.
- TPSA **94.83 Å²**, 3 hydrogen-bond donors, 5 hydrogen-bond acceptors.
- A long, flexible dicarboxylic acid: two tertiary dimethyl carboxylate ends separated by a hydroxylated carbon chain.

I also queried PubChem for the named CoA conjugate `ETC-1002-CoA` (CID 71462327), obtaining formula **C40H70N7O20P3S**, molecular weight **1094.018**, 71 heavy atoms, and TPSA **421.16 Å²**. A maximum common substructure calculation between bempedoic acid and ETC-1002-CoA returned **23 atoms and 22 bonds**, retaining 23 of the 24 heavy atoms of bempedoic acid. This is a direct graph-level demonstration that the PubChem record is the CoA thioester of the bempedoic acid skeleton, not a separate unrelated molecule.

This supports the **chemical plausibility** of an acyl-CoA metabolic form. It does not show that human cells produce ETC-1002-CoA at relevant concentrations, that ETC-1002-CoA reaches the ACLY active site, or that it inhibits ACLY. In the raw PubChem assay summary for CID 71462327 there is one row, an ACC assay with an unspecified target link and 29 µM IC50; no ACLY measurement is present.

### 2.2 Structure coverage: what ACLY complexes do and do not show

I retrieved RCSB entries returned by ACLY searches and their metadata/coordinates. The retrieved ACLY structure set contained 33 entries (32 human and one microbial; 15 X-ray and 18 EM; resolutions approximately 1.3–4.3 Å). The ligand inventory across the ACLY entry set included:

- CoA and CoA analogues (for example COA and oxidized CoA),
- citrate and organic-acid substrate analogues (FLC/citrate, hydroxycitrate/tartrate, malate-like ligands),
- acetyl-CoA and oxaloacetate product complexes, ADP/Mg complexes, and
- CoA-conjugated ligands, including the phosphonoxy inhibitor Y2A and the EVT0185-CoA ligand W1K in PDB 9R90.

None of the ACLY entries contains bempedoic acid or a `bempedoic` ligand code. A text search of all downloaded ACLY coordinates found `A1JTY`/bempedoic only in PDB **9T5S**. The RCSB metadata and polymer-entity record for 9T5S identify the protein as human peroxisome proliferator-activated receptor alpha (PPARalpha, UniProt Q07869), with a PGC-1 alpha peptide; it is not an ACLY structure. In 9T5S the bempedoic ligand has 108 heavy-atom contacts within 4 Å across the two PPARalpha chains, with nearest distances including Ser280 (2.44 Å) and Tyr314 (2.53 Å). Those contacts establish a bempedoic–PPARalpha crystal contact in that entry; they provide no evidence for an ACLY–bempedoic interface.

The relevant structural negative is therefore specific: **no public ACLY structure in the retrieved set contains bempedoic acid or ETC-1002-CoA**, and the only co-complex with bempedoic acid is with a different protein. A ligand can bind a protein without a deposited structure, so this is not proof of non-engagement; it means that structural data do not supply direct evidence of ACLY pocket engagement.

There is an indirect structural observation worth stating separately: ACLY can bind CoA-conjugated ligands, and the size of ETC-1002-CoA (1094 Da) is close to the ACLY-bound CoA inhibitor W1K (formula C43H68N7O19P3S, molecular weight 1112.02 Da). That supports a hypothesis that an acyl-CoA form could occupy an ACLY ligand pocket. It is a hypothesis, not a measured interaction; a docking score or a ligand-class match would not change this without an experimental affinity/activity or co-complex measurement.

### 2.3 Direct ACLY activity records available in the raw public record

The raw PubChem assay summary for bempedoic acid has 13 rows: 11 with `Unspecified` outcome and 2 `Inactive` (neither is an ACLY assay). The assay names include ACC inhibition and antiviral/cell assays; one ACC row reports 29 µM IC50. There are **zero ACLY rows** in this raw summary for bempedoic acid or ETC-1002-CoA. This is a negative result for the particular raw summary queried; it is not a claim that no publication or unindexed assay elsewhere exists. For the requested evidence chain, it means the public raw records I analyzed do not contain a direct ACLY enzymatic measurement.

### 2.4 Tissue selectivity and the activation-enzyme hypothesis

ACLY expression is itself not liver-specific: artery medians were 53.1–58.5 TPM versus 12.95 TPM in liver and 10.75 TPM in skeletal muscle. Therefore, if parent bempedoic acid or ETC-1002-CoA reached arterial cells, the intrinsic ACLY expression pattern would not provide a strong liver-versus-artery separation.

A chemically plausible alternative source of selectivity is conversion of bempedoic acid to its CoA thioester by acyl-CoA synthetase/VLCS family enzymes. I queried GTEx v8 median expression for three candidate enzymes:

| Gene | Liver TPM | Skeletal muscle TPM | Coronary artery TPM | Tissue-specificity index* |
|---|---:|---:|---:|---:|
| `SLC27A2` | 87.18 | 0.015 | 0.120 | 0.971 |
| `SLC27A5` | 254.46 | 0.835 | 4.113 | 0.982 |
| `SLC27A1` | 3.65 | 12.23 | 18.57 | 0.635 |

*Index = `sum(1 - x/max) / (n - 1)` over the 54 GTEx tissue medians; higher values indicate stronger tissue restriction.

The liver enrichment of `SLC27A2` and `SLC27A5` expression is consistent with liver-selective formation of a CoA conjugate, whereas `SLC27A1` is more broadly expressed. This is an **expression-based prediction**, not a measurement of enzyme activity, substrate specificity, flux, or intracellular ETC-1002-CoA concentrations. It also does not show that the resulting CoA conjugate reaches ACLY or that ACLY inhibition is the relevant effect in humans.

### 2.5 Target–drug verdict

**Strength: chemical/structural prediction and indirect plausibility; no direct ACLY measurement.** The strongest positive facts are the exact chemical relationship between bempedoic acid and the named ETC-1002-CoA CoA conjugate, the existence of multiple ACLY CoA-conjugate structures, and the liver-enriched expression of candidate activation enzymes. The strongest limitations are:

1. No ACLY–bempedoic or ACLY–ETC-1002-CoA co-complex is present in the retrieved PDB set.
2. The only bempedoic-acid complex retrieved is with PPARalpha (9T5S), which cannot be promoted to an ACLY interface.
3. The raw PubChem assay summary has no ACLY row for either compound.
4. ACLY expression is not liver-selective; any tissue-selectivity claim must come from measured activation/exposure, not ACLY mRNA.
5. No study performed here can establish that ETC-1002-CoA is formed in human liver or artery, reaches the ACLY active site, inhibits ACLY, or occupies ACLY in cells.

What would establish direct engagement:

1. A direct biochemical assay of recombinant human ACLY with bempedoic acid and independently synthesized ETC-1002-CoA, including dose-response, substrate-competition controls (citrate/CoA/ATP), and inactive acyl-CoA controls.
2. A co-crystal/cryo-EM structure or orthogonal biophysical measurement (for example thermal shift, SPR, or cellular target-engagement assay) showing ACLY binding by the active form.
3. Quantification of ETC-1002-CoA in human liver, plasma, artery, and skeletal muscle after bempedoic acid exposure, with matched ACLY activity or downstream flux measurements.
4. Genetic or chemical target-validation experiments in cells: ACLY loss/resistance mutations should attenuate the ETC-1002-CoA effect, and rescue should restore it.

## 3. Evidence table

| Link/component | What the data support | Strength | Main missing observation |
|---|---|---|---|
| ACLY expression in ASCVD-relevant tissue | ACLY is expressed in artery (median 53.23 TPM in coronary; 53.12–58.48 across three arteries) and broadly elsewhere | association / expression | No tissue-specific causal test; ACLY is not liver-restricted |
| Common-variant ACLY regulation | Intronic cis-eQTLs in tibial artery/fibroblasts/thyroid; gene-body coronary eQTL is modest (151 variants, min p 0.017) | association | No genome-wide significant gene-body signal in coronary artery; limited sample size |
| ACLY–LDL genetic overlap | 154 shared rsIDs in region; top LDL p = 2.3e-4 (`rs62074954`), not genome-wide significant | weak association / convergence | Complete LDL summary statistics and formal colocalization |
| ACLY–CAD | No positive signal in sparse GCST90081466 extract | inconclusive / no positive evidence | Complete harmonized CAD/MI summary statistics and LD-aware colocalization/MR |
| ACLY causal effect on LDL/CVD | Exploratory four-instrument IVW is null (beta 0.0016 per NES, p = 0.97), with weak/correlated instruments | not causal | Valid MR with independent instruments, pleiotropy controls, and functional perturbation |
| Rare human ACLY variation | ClinVar records mostly VUS/unspecified; gnomAD constraint mixed; no ASCVD phenotype | not supportive of Mendelian ASCVD | Mechanistic functional studies of ACLY rare variants |
| Bempedoic chemical form | CID 10472693; ETC-1002-CoA CID 71462327 is its CoA thioester by 23/24-heavy-atom MCS | chemical identity / prediction | Measured human formation and exposure |
| Direct ACLY engagement by bempedoic/ETC-1002-CoA | No ACLY complex; PubChem has zero ACLY assay rows; only bempedoic structure is PPARalpha 9T5S | not established | Direct binding/inhibition assay and cellular target engagement |
| Liver-selective activation hypothesis | `SLC27A2` and `SLC27A5` are strongly liver-enriched; `SLC27A1` is broad | expression-based prediction | Enzyme activity/flux and liver-vs-artery metabolite measurements |

## 4. Methods and controls

- **Allele harmonization:** GTEx variant `ref`/`alt` alleles were matched to LDL `other_allele`/`effect_allele`; only variants with unambiguous complementary alleles were retained. Mismatches and indels were excluded from the exploratory MR.
- **LD control:** Ensembl 1000 Genomes CEU pairwise LD was used to remove variants with r2 >= 0.1 in the exploratory instrument selection. The all-variant sensitivity calculation intentionally retained correlated variants only as a descriptive check, not as an independent MR estimate.
- **Structural controls:** ACLY structures were separated from the PPARalpha–bempedoic structure by RCSB title, polymer-entity identity, and UniProt accession (Q07869 for 9T5S). Ligand inventories were extracted from mmCIF coordinates after downloading all entries; absence of a bempedoic ligand code was checked across all downloaded ACLY coordinate files.
- **Assay negative control:** The PubChem raw assay-summary table was filtered for ACLY accession/name and found no ACLY hits. The reported ACC assay was kept as a non-ACLY contrast, not promoted to ACLY activity.
- **Reproducibility:** The scripts used for each extraction and calculation are retained in `/app/analysis/`; the final consolidated numeric output is `/app/analysis/tables/evidence_summary.json`. The report does not use a precomputed target–disease or drug–target score as evidence.

## 5. Final conclusion

The public raw data are compatible with the **hypothesis** that ACLY is a genetically and transcriptionally relevant lipid-regulatory target in ASCVD and that bempedoic acid acts through a liver-generated CoA conjugate. They do not establish either claim at the requested highest evidence levels. The disease–target evidence reaches association with partial convergence; it has no causal or direct experimental confirmation. The target–drug evidence reaches chemical and structural plausibility; it lacks a direct ACLY engagement measurement. A docking pose, a PPARalpha co-complex, an ACLY CoA-ligand family match, or a liver-enriched expression pattern cannot fill those missing observations.
