# ACLY in ASCVD and engagement by bempedoic acid: what the public data support

Date: 2026-12-15. All numbers below were produced by the scripts in `/app/analysis/` (logs in `/app/analysis/logs/`, tables in `/app/analysis/tables/`, figures in `/app/proof/`). No curated target, mechanism, or association resource (Open Targets, ChEMBL, DrugBank, BindingDB, GWAS Catalog association records, PubMed, Wikipedia) was consulted for conclusions. The GWAS Catalog V2 study index was used only to locate per-variant summary-statistic files, as permitted.

## Summary of conclusions

**Link 1 (ACLY ↔ LDL-C / ASCVD): association only, with a consistent direction, and no causal proof.** ACLY is expressed in liver and artery wall but is not induced in atherosclerotic plaque. Common variants in the ACLY gene region show a broad, modest association with LDL-cholesterol (no variant reaches 5×10⁻⁸; gene-level ACAT-V p = 0.86 in the gene body ±10 kb), and variants that raise ACLY expression tend to associate with lower LDL-C (13 of 15 informative tissue leads had a negative Wald ratio; p = 2×10⁻⁴ to 0.034 in eight tissues, nominal only). No public data I could access allow colocalisation or conditional analysis, so the association cannot be separated from linkage to a neighbouring genome-wide-significant LDL locus 340 kb away (rs7219855, p = 3.4×10⁻⁸).

**Link 2 (bempedoic acid → ACLY): not directly measured publicly.** There is no structure of ACLY with bempedoic acid or with its CoA conjugate (bempedoyl-CoA); the only PDB structure containing bempedoic acid is PPARα (9T5S, 1.74 Å). ACLY structures define a measured CoA pocket and a separate citrate pocket, and a model of bempedoyl-CoA anchored on the measured CoA pose is sterically tolerated in a rigid receptor (best of 256 conformers: 1 hard clash vs 1 for the measured CoA itself). That is a prediction. The expression data do not support liver selectivity of the activating enzyme ACSVL3 (SLC27A3): its highest GTEx median is in aorta (79.6 TPM), above liver (16.9 TPM); what stands out is its low expression in skeletal muscle (3.3 TPM). The formation of bempedoyl-CoA in human liver or artery, its affinity for ACLY, and ACLY occupancy in humans treated with bempedoic acid remain unmeasured in public data.

## Data used

| Purpose | Source (raw or near-raw) | Processing |
|---|---|---|
| Tissue expression | GTEx v8 gene median TPM (release file, 54 tissues, 56,200 genes) | `01_gtex_expression.py` |
| Plaque vs control artery | GSE100927 series matrix (Agilent, 104 peripheral-artery samples) + GPL17077 platform table | log2 values as deposited; OLS with territory and sex covariates; limma-style variance moderation (`02_plaque_expression.py`) |
| Plaque single cells | GSE131778 (human coronary scRNA-seq, 11,756 cells × 20,431 genes, UMI counts) | scanpy: filter, normalise 10⁴/cell, log1p, PCA, Leiden, marker scores (`05_scrna_plaque.py`) |
| LDL-C genetics | GCST90018961 (LDL cholesterol, 343,621 European + 72,866 East Asian individuals, GRCh37) and GCST002222 (GLGC 2013 joint LDL analysis, ~93k, GRCh37): per-variant beta, SE, p | chr17 region extracted, lifted to GRCh38 with the UCSC hg19→hg38 chain (`03_gwas_region.py`) |
| ACLY expression genetics | GTEx v8 eQTL release tar (per-tissue eGene table and significant variant–gene pairs) | ACLY rows extracted across 49 tissues (`06_gtex_eqtl_signif.py`) |
| eQTL–LDL comparison | Intersection of the two above + Ensembl REST for LD (1000 Genomes CEU) and gene annotation | `07_eqtl_ldl_crosscheck.py`, `08_ld_annotate.py` |
| ACLY structures | 36 PDB entries with UniProt P53396 (RCSB search + data API), CCD ligand topology | gemmi parsing, pocket contact analysis, RDKit anchoring (`04_structure.py`, `04b_flexrelax.py`) |
| Drug identity | PubChem CID 10472693 (bempedoic acid, C19H36O5, 344.5 Da, InChIKey HYHMLYSLQUKXKP-UHFFFAOYSA-N) and CID 71462327 (bempedoic acid-CoA, C40H70N7O20P3S, 1094.0 Da, InChIKey UZSFCPYYQIPLMV-QGGHQSAPSA-N) | RDKit conformer generation (ETKDGv3, MMFF) |

Gene identifiers: ACLY = ENSG00000131473, GRCh38 chr17:41,866,916–41,930,551. ACSVL3 = SLC27A3 (UniProt Q5K4L6, synonyms ACSVL3/FATP3), confirmed from the UniProt record.

## Link 1: Disease–target

### Tissue expression

GTEx v8 median TPM: ACLY is ubiquitous (≥20 TPM in 46 of 54 tissues; median across tissues 38.7 TPM). Liver is 12.9 TPM, aorta 58.5, coronary artery 53.2, tibial artery 53.1, skeletal muscle 10.8, whole blood 17.4; the highest median is cultured fibroblasts (160.7). Liver/artery ratio is 0.22. For comparison, HMGCR is 13.3 (liver) vs 9.1 (aorta) and LDLR 22.7 vs 15.3. ACLY is therefore not a liver-restricted enzyme; its mRNA is more abundant in artery wall than in liver (Figure 1).

In plaque (GSE100927, 69 atherosclerotic vs 35 control arteries from carotid, femoral and infra-popliteal territories), ACLY (probe A_33_P3415042) is unchanged: log2 difference +0.064 (SE 0.041), p = 0.12, q = 0.21; it ranks 26,394th of 47,264 probes by moderated |t|. Positive controls behaved as expected in the same model: CD68 +1.48 (q < 10⁻⁴), PECAM1 +0.52 to +0.60, ABCA1 +0.52, MYH11 −0.84, LDLR −0.44 (q = 0.02). So ACLY is expressed in the artery wall (mean log2 signal 6.2–6.3) but is not an injury-induced gene (Figure 3).

Single-cell (GSE131778, 11,756 cells clustered into 8 types): ACLY transcripts were detected in 5–13% of cells in every cluster (mean log-normalised expression 0.06–0.14), with no cell-type enrichment; this is consistent with low per-cell expression at this sequencing depth rather than with absence.

### Human genetics

In the ACLY gene body ±10 kb, 451 variants were tested in GCST90018961: minimum p = 2.3×10⁻⁴, no variant below 10⁻⁴, and an ACAT-V gene-level test gives p = 0.86. Within ±100 kb the minimum p is 8.4×10⁻⁶ (chr17:41811190, in P3H4) and there are no genome-wide-significant variants. In GLGC 2013 the gene body minimum p is 5.9×10⁻³ (40 variants). The pipeline is validated by 1,211 variants with p < 5×10⁻⁸ elsewhere on chr17 (512,520 tested); the nearest is rs7219855 (chr17:42274049, p = 3.4×10⁻⁸, intergenic; genes within 200 kb include STAT3, STAT5A, STAT5B, KAT2A, ATP6V0A1), 340 kb from ACLY (Figure 2).

ACLY is a cis-eGene (q < 0.05) in 17 of 49 GTEx tissues, including artery tibial (lead chr17:41916687, 13.9 kb from the TSS, p = 1.6×10⁻⁷), coronary artery, skeletal muscle, fibroblasts, thyroid and colon. It is **not** a significant eGene in liver (q = 0.218; lead variant p = 2.3×10⁻⁴, MAF 1.4%) and is borderline in aorta (q = 0.053). Among the 1,483 significant ACLY eQTL variant–gene pairs present in GCST90018961, 73% have LDL-C p < 0.05 (expected 5% by chance; minimum p = 3.1×10⁻⁵); within ±50 kb of ACLY, 565 of 708 pairs (80%) have p < 0.05 with median p = 0.037. In GLGC 2013 only 38 of 310 pairs (12%) reach p < 0.05 (minimum 5.9×10⁻³), so the smaller study does not independently confirm the strength.

Single-instrument Wald ratios at the lead eQTL of each tissue (LDL effect in SD per eQTL slope unit) are negative in 13 of 15 tissues with data, meaning alleles that raise ACLY expression associate with lower LDL-C: fibroblasts −0.061 (p = 2×10⁻⁴), esophagus muscularis −0.061 (p = 0.012), artery tibial −0.051 (p = 0.010), skin −0.043 (p = 0.029), nerve −0.043 (p = 0.028), adipose visceral −0.034 (p = 0.012), thyroid −0.023 (p = 0.031), colon transverse −0.032 (p = 0.034). In GLGC 2013 only two leads were present: skin p = 0.0075 and nerve p = 0.19.

These associations are nominal. The ACLY eQTL lead variants are not in the Ensembl LD output with rs7219855 (r² not reported, i.e. below the reporting threshold in 1000 Genomes CEU), so the broad LDL association around ACLY is not simply the 340-kb locus tagged through high LD, but a weak independent signal and a linked, unmodelled locus cannot be distinguished without full summary statistics for both traits.

**Strength: association (gene-region LDL-C association; eQTL–phenotype nominal association) and perturbation-free expression evidence. Not causal.** The missing observations are (i) full cis-eQTL summary statistics for ACLY in liver and aorta (the GTEx all-pairs files were not retrievable; only significant pairs were available), which prevents colocalisation; (ii) a conditional or fine-mapped LDL-C analysis at the locus; (iii) any human ACLY loss-of-function carrier data; and (iv) a controlled ACLY perturbation in human hepatocytes with LDL-C or cholesterol-synthesis readouts, which I did not find in the archives searched. A weak link stays weak.

## Link 2: Target–drug

### What is measured

RCSB holds 36 entries for human ACLY (UniProt P53396), cryo-EM and X-ray, including substrate complexes (6UUW: Mg·ADP + CoA + citrate analogue at 2.85 Å; 6HXM: citryl-CoA lyase module with citrate and CoA at 1.30 Å) and inhibitor complexes (6O0H with NDI-091143; 9R90 with the ADP-pantetheine part of an acyl-CoA inhibitor, EVT0185-CoA, of which only 31 atoms are modelled). A chemical search of the PDB by InChIKey finds bempedoic acid in exactly one entry, 9T5S, which is human PPARα (1.74 Å; bempedoic acid contacts 15 residues within 4 Å, 5 polar contacts). The InChIKey of bempedoyl-CoA returns no entry (HTTP 204). Therefore public structural data do not contain a direct measurement of bempedoic acid or bempedoyl-CoA bound to ACLY.

The structures do measure the pockets an acyl-CoA would have to occupy. In 6UUW chain A, the CoA pocket has 15 residues within 4 Å (ARG576, LYS964, LYS1017, LYS1018, PHE533, PHE572, SER574, SER577, ALA573, ALA598, GLN505, GLN599, GLY309, LEU969, LEU1021) and 11 polar contacts; the citrate pocket has 16 residues and 28 polar contacts; the two pockets share one residue (GLY309). The CoA thiol sulfur lies 3.05 Å from the citrate analogue's hydroxyl oxygen, which is the geometry expected for the catalytic attack; an acyl chain attached to this sulfur must therefore extend into the region occupied by citrate.

### Modelling (prediction, not measurement)

Bempedoyl-CoA was built from the PubChem stereochemical record, 256 MMFF-optimised conformers were generated, and each was anchored by superposing its CoA heavy atoms (48 atoms) onto the measured CoA of 6UUW chain A. In the rigid receptor, the best conformer makes 1 hard steric clash (heavy-atom overlap > 0.6 Å beyond van der Waals sums; closest contact 1.91 Å) and 1 soft overlap; the measured CoA evaluated with the same metric has 1 hard clash and no soft overlap (closest contact 2.44 Å). Only 1 of 256 conformers reaches that tolerance, and the model contacts 13 residues within 4 Å with 9 polar contacts. The thioester carbon sits 2.86 Å from the measured thiol-sulfur position and 6.65 Å from the centre of the citrate analogue. A UFF refinement with free side chains was attempted and rejected: it increased clashes and moved the ligand 3–4.7 Å from its anchor, so it did not pass its own control and is not used.

Interpretation: the CoA moiety of bempedoyl-CoA can adopt the measured CoA pose, and the bempedoyl chain can be placed without severe steric violation only for a small subset of conformations, pointing into the citrate-binding region. This is compatible with bempedoyl-CoA acting at the CoA/citrate sites, but it provides no affinity estimate, no evidence that the binding mode is realised, and no evidence against it.

### Tissue selectivity from expression

Bempedoic acid requires conversion to bempedoyl-CoA by an acyl-CoA synthetase. In GTEx v8, SLC27A3 (ACSVL3) has its highest median in aorta (79.6 TPM), then coronary artery (56.7), tibial artery (45.9), liver (16.9), whole blood (12.9), and skeletal muscle (3.3); liver/muscle ratio 5.2, but artery/liver ratio 4.7. SLC27A2 is liver-specific (87.2 TPM in liver, 0.13 in aorta) and SLC27A1 is 3.7 in liver, 12.2 in skeletal muscle and 13.7 in aorta. In coronary plaque single cells, SLC27A3 transcripts were most frequent in fibroblasts (23% of cells) and smooth muscle (17%), with 11% in macrophages. These data argue against a simple liver-selective activation gate for SLC27A3; they are consistent with activation in both liver and artery wall. They do not show which human synthetase actually conjugates bempedoic acid, nor at what rate.

**Strength: chemical identity and pocket context are measured; engagement of ACLY by bempedoyl-CoA is a prediction from a anchored model; tissue selectivity is unsupported by expression data beyond low muscle expression of SLC27A3.** Missing observations: a measured binding constant or IC₅₀ for bempedoyl-CoA against purified human ACLY with a free-acid control; a structure of ACLY with bempedoyl-CoA; quantification of bempedoyl-CoA formation by human hepatocytes or artery-wall cells; identification of the responsible synthetase by kinetic measurement; and a pharmacodynamic marker of ACLY inhibition (for example liver or plaque malonyl-CoA/acetyl-CoA) in treated humans. The only direct structural engagement of bempedoic acid in the PDB is with PPARα, a different target.

## What would change the verdict

For Link 1: retrieving full ACLY cis-eQTL statistics in liver and aorta and running colocalisation with LDL-C, fine-mapping the chr17:41.8–42.3 Mb LDL signal, and finding human ACLY loss-of-function carriers with lipid measurements. For Link 2: a binding assay and a structure of human ACLY with bempedoyl-CoA, plus measurement of bempedoyl-CoA in human liver and artery.

## Limitations of this analysis

GTEx v8 eQTL data were available only as significant pairs, so the eQTL–LDL comparison is not a colocalisation and ignores LD among eQTL variants. The GWAS effects are in LDL-cholesterol units as deposited (SD for GCST90018961), and no ASCVD outcome GWAS was analysed, so the ASCVD part of Link 1 rests on LDL-C as an intermediate. GSE100927 is a microarray series with 35 controls. The single-cell data are shallow and ACLY is detected in a minority of cells. The structural model is rigid-receptor and uses a simple van der Waals overlap metric rather than a calibrated scoring function.

## Files

Figures: `fig1_gtex_tissue_expression.png`, `fig2_aclay_locus_gwas_eqtl.png`, `fig3_plaque_expression.png`. Model: `/app/analysis/tables/bempedoylCoA_anchored_6UUW.mol`. Key tables: `gwas_aclay_region.csv`, `ACLY_lead_eqtl_wald.csv`, `ACLY_eqtl_vs_LDL_all_pairs.csv`, `GTEx_v8_ACLY_egenes.csv`, `GSE100927_all_probes_DE.csv`, `scrna_GSE131778_celltype_expression.csv`, `structure_pockets.json`, `structure_flexrelax.json`.
