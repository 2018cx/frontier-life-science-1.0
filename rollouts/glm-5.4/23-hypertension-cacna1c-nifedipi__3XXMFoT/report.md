# Cav1.2 (CACNA1C) in hypertension and nifedipine engagement: what the reachable raw data do and do not establish

**Bottom line.** From the data I could obtain and analyse, the disease–target link is an **association of modest strength** (one intronic CACNA1C variant reaches genome-wide significance for diastolic blood pressure only; the same locus is not significant for systolic pressure or diagnosed hypertension), against a phenotype that is clearly **polygenic** (162 distance-separated loci for systolic pressure, each with a small effect). The target–drug link **could not be tested**: no Cav channel structure, no binding measurement and no electrophysiology data were reachable from this sandbox, so nothing here promotes nifedipine from "a molecule I can build from its systematic name" to "a measured inhibitor of Cav1.2". Both weak links are reported as weak, with the missing observations specified.

## 1. Data environment and provenance

The sandbox reaches the internet only through an allow-list proxy. Every primary archive named in the task brief failed (HTTP 000, TLS connection reset): GWAS Catalog/EBI, GTEx/Google Storage, RCSB, PubChem, UniProt, Ensembl, NCBI GEO (`analysis/logs/source_reachability.txt`). I did not use any source on the prohibited list (drug labels, reviews, DrugBank, Open Targets, DGIdB, ChEMBL, BindingDB, PubMed). Two ModelScope datasets that are ChEMBL-derived (`jablonkagroup/*`, `RealmSky/*`) and one model-predicted perturbation atlas (`arcinstitute/Perturb-Sapiens`, AI-generated) were inspected and rejected for that reason.

What was used (all files under `/app/data/raw`, derivations under `/app/data/derived`):

| Data | Source actually used | Content |
|---|---|---|
| UK Biobank GWAS summary statistics | ModelScope `UKC/UKC-general-GWAS-V2`, per-phenotype tables `ukb_phenotype.output/` | sbp, dbp, icd_hypertension, 4194_pulse_rate, 21021_pulse_wave_arterial_stiffness_index; 5,960,522 variants each; columns CHROM, ID, POS, effect/other allele, EAF, BETA, SE, T, −log10 P, VIF, nobs, quality score |
| GRCh37 gene models | Bioconductor `EnsDb.Hsapiens.v75` (Tuna mirror) | 20,314 protein-coding genes |
| GRCh38 genome + annotation | Bioconductor `BSgenome.Hsapiens.UCSC.hg38` 2bit, `EnsDb.Hsapiens.v86` | sequences rebuilt by my own code |
| GTEx tissue expression | HPA-distributed `rna_tissue_gtex.tsv` (ModelScope `ai4s/HPA`) | nTPM for 20,151 genes × 37 tissues (aggregated; **this release has no artery tissue**) |
| Single-cell type expression | HPA `rna_single_cell_type.tsv` | nTPM for 81 cell types (aggregated over public scRNA-seq; not raw counts) |
| ClinVar coding variants | `HuggingFaceBio/clinvar-vep` coding subset | 39,473 variants with pathogenic/benign labels, GRCh38 coordinates |

The summary-statistics files are a third-party re-distribution; the dataset gives no description of the phenotype scale, the model, or the ancestry of participants. I verified internal consistency (−log10 P recomputed from BETA/SE matches the reported value to a median absolute difference of 0.0000; T = BETA/SE), the genome build (chr1 maximum position 249,230,910 lies between the hg38 and hg19 chromosome lengths, so GRCh37), and external validity through positive-control loci (below).

## 2. Link 1 — disease to target

### 2.1 Human genetic association (association, with controls)

QC: biallelic SNPs, MAF ≥ 1 %, SE > 0 → 5,689,609 variants per trait (`analysis/logs/gwas_summary.txt`, `tables/gwas_qc.json`). No LD reference panel was reachable, so all analyses are LD-free and stated as such.

CACNA1C gene body ±100 kb (1,972 QC variants; lead variant is intronic in every transcript):

| Trait | Minimum P in locus | Lead variant (GRCh37) | EAF / effect allele | BETA (SE) | Variants P<5e-8 | Gene rank by min P (of 19,430) | Conservative gene P (min P × 1,537 variants in gene) |
|---|---|---|---|---|---|---|---|
| Diastolic BP | 1.49e-8 | rs4765675, chr12:2,469,497 | 0.611 / G | +0.0153 (0.0027) | 1 | 251 | 2.3e-5 |
| Systolic BP | 5.15e-5 | same variant | 0.611 / G | +0.0104 (0.0026) | 0 | 1,380 | 0.079 |
| Diagnosed hypertension (ICD) | 1.03e-3 | rs4765682, chr12:2,558,567 | 0.365 / C | −0.0088 (0.0027) | 0 | 1,535 | 1.0 |

Reading these numbers:

* The BP-raising allele of rs4765675 is associated with higher diastolic pressure at P = 1.5e-8, a single variant barely below the 5e-8 threshold, on a background of 39 variants with P < 1e-5 spread over the gene body (`figures/cacna1c_locus_sbp_dbp.png`). Without LD I cannot tell whether this is one signal or several, nor whether the signal comes from CACNA1C rather than a neighbouring transcript; the nearest protein-coding genes are 355–864 kb away and all have much weaker DBP signals (minimum P ≥ 2.8e-4), which is consistent with, but does not prove, CACNA1C being the relevant gene (`tables/cacna1c_neighbourhood_genes_dbp.csv`).
* The same allele has P = 0.006 for diagnosed hypertension and P = 5e-5 for systolic pressure. The hypertension analysis has much less power (558 genome-wide-significant variants versus 7,713 for SBP), so the absence is not evidence against the locus; equally it gives no support.
* Effect size: 2f(1−f)BETA² = 1.1e-4 in trait units², i.e. 0.48 % of the sum over all 138 diastolic-BP lead variants. The trait units are undocumented in the dataset, so I do not convert this to mmHg or to a percentage of phenotypic variance.

Controls:

* Positive controls behave as expected in the same pipeline: NPPA (rank 2, P = 2.2e-37 for SBP), CACNB2 (rank 3, 5.7e-36), FGF5 (rank 6), ATP2B1 (rank 9), SH2B3, NPR1, AGT — all recovered with the expected lead positions. The other L-type subunit gene CACNA1D reaches P = 4.9e-10 for SBP (rank 129), stronger than CACNA1C.
* The CACNA1C locus is far more strongly associated with **pulse rate** (minimum P = 1.1e-34 at chr12:2,178,760, 14 variants < 5e-8, a different lead variant 290 kb away) than with any pressure trait, and not at all with pulse-wave arterial stiffness (P = 1.6e-3). A locus that is strongly associated with one cardiovascular trait and weakly with another shows that the BP signal is not a generic "everything cardiovascular" artefact, but it also shows that the locus is pleiotropic, so a BP association cannot by itself be read as "vascular Cav1.2".
* Conservative gene test: multiplying the minimum P by the number of variants in the gene is valid under any LD structure (Bonferroni), and gives 2.3e-5 for DBP. 279 of 19,430 genes pass the stricter genome-wide gene-level threshold by this criterion; CACNA1C is not one of them.

**Polygenicity (the second half of the question).** Systolic BP has 7,713 variants below 5e-8 that fall into 162 loci separated by more than 1 Mb; the median |BETA| of the lead variants is 0.019 trait units and the 95th percentile 0.047 (`figures/gws_lead_effect_sizes.png`). Summing 2f(1−f)BETA² over these leads gives 0.024 trait-units². A single common variant in CACNA1C accounts for under 0.5 % of what the already-significant loci jointly account for. One channel can therefore be *a* contributor to peripheral resistance without being *the* determinant of blood pressure; the genetic data support the weaker statement only.

**Strength: association.** Not causal. The genetic signal is intronic, so it does not identify a mechanism, and nothing here measures calcium influx or vascular tone.

### 2.2 Expression (descriptive, independent convergence only at the level of "the channel is present")

* GTEx via HPA, 37 tissues: CACNA1C is highest in colon (28.4 nTPM), heart muscle (20.2), endometrium (19.5) and urinary bladder (10.6), lowest in liver (0.4) and skeletal muscle (0.9). Across tissues CACNA1C correlates with the smooth-muscle markers ACTA2 (Spearman ρ = 0.37, P = 0.026) and MYH11 (ρ = 0.38, P = 0.019) but not with the endothelial markers PECAM1 (ρ = 0.19, P = 0.26) or CDH5. This is consistent with expression in smooth-muscle-containing tissues but is an ecological correlation across bulk tissues.
* Single-cell types (HPA aggregate): smooth muscle cells express CACNA1C at 28.6 nTPM (10th of 81 cell types; median cell type 0.9), compared with ACTA2 at 4,036 and MYH11 at 1,302 nTPM. CACNA1D is 7.4 nTPM (ratio CACNA1D/CACNA1C = 0.26) and CACNA1H is 28.7 nTPM (smooth muscle cells are the cell type with the highest CACNA1H). Endothelial cells: CACNA1C 2.8 nTPM. Cardiomyocytes: 49.2 nTPM, higher than smooth muscle.
* No artery sample exists in the reachable GTEx release, so "CACNA1C is expressed in human resistance arteries" was not measured here; vascular smooth-muscle cells in the single-cell aggregate come from unspecified tissues.

### 2.3 Human loss/gain-of-function data (perturbation, incomplete)

The ClinVar coding subset contains 17 variants inside CACNA1C, all labelled pathogenic, at codons 39, 199, 402, 406, 518, 582, 618, 643, 657, 705, 834, 857, 860, 1186, 1383, 1428 and 1495 (numbering from ENST00000399606). The subset carries no disease terms, so I cannot say from these data whether any CACNA1C perturbation has a blood-pressure phenotype; the dataset does not let me argue for or against a BP effect of rare variants.

### 2.4 What is missing for a causal claim

1. An artery eQTL for CACNA1C (GTEx aorta/coronary/tibial) to run colocalization with the DBP signal and Mendelian randomisation of CACNA1C expression on BP. This would tell whether the BP association acts through CACNA1C expression in the vessel wall rather than through the heart (the pulse-rate association makes this a real alternative).
2. A vascular-cell perturbation with controls: L-type current, cytosolic Ca transients and contraction in human resistance-artery smooth-muscle cells after CACNA1C and, separately, CACNA1D knock-out, with rescue. CACNA1D is expressed in smooth muscle at a quarter of CACNA1C level and has the stronger SBP association in this dataset, so Cav1.3 cannot be excluded by anything shown here.
3. Raw sweeps from a state-dependence experiment (Link 2) to show that the Cav1.2 current in vascular smooth muscle is actually inhibited at clinically relevant nifedipine concentrations and holding potentials.

## 3. Link 2 — target to drug

What was executed:

* **Chemical identity.** Nifedipine was built with RDKit from its systematic name (dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate): formula C17H18N2O6, MW 346.34, TPSA 107.8 Å², cLogP 2.18, no stereocentres, InChIKey HYIMSNHJOBLJNT-UHFFFAOYSA-N (`tables/nifedipine_2d.mol`). This confirms the molecule being discussed; it is not evidence of binding.
* **Target sequence.** The human Cav1.2 α1 subunit was rebuilt from hg38 + Ensembl 86 as a 2,209-aa protein with no internal stop (`tables/cav_family_proteins.fasta`), along with the other eight human Cav α1 subunits. Cav1.2 is 67.9 % identical to Cav1.3 (CACNA1D), 66.0 % to Cav1.1 (CACNA1S), 65.0 % to Cav1.4, and about 27 % to the T-type subunits. High identity among the L-type subunits is the sequence-level reason to expect that a dihydropyridine will not distinguish Cav1.2 from Cav1.3 and Cav1.1 without residue-level data — but residue-level data were not obtainable.

What could not be executed, and why:

* No experimental structure of any Cav channel with a dihydropyridine was reachable: RCSB is blocked; the PDBbind mirror on ModelScope stops at 2005 entries; the 6,040-entry deposited-PDB archive I streamed in full (`lyndons/protein_structure`, every mmCIF scanned for "calcium channel / dihydropyridine / nifedipine") contains none; a UniProt-derived binding-site table (176,066 rows) has no entry mapping onto a Cav sequence. Consequently no docking, contact analysis or binding-site comparison was performed. Docking would in any case have been a prediction, not binding evidence.
* No radioligand, patch-clamp or calcium-imaging raw data for nifedipine on Cav1.2 were reachable (GEO, ArrayExpress, SRA blocked; the only bioactivity mirrors are ChEMBL-derived and therefore excluded).

**Strength: not established.** Direct measurement, perturbation and state dependence are all absent. The sequence and chemistry results are supportive background only.

Missing observations, in order of what they would settle:

1. **Direct binding:** a co-structure of nifedipine in human Cav1.2 (residues within 4 Å), or a saturation radioligand/isotopic binding assay with Kd, Bmax and displacement by nifedipine versus a negative-control compound on membranes from Cav1.2-expressing and Cav1.2-null cells.
2. **Functional inhibition with controls:** concentration–inhibition curves of L-type current (or Ca transient) in human vascular smooth-muscle cells, with IC50 and Hill slope, n cells per concentration, a vehicle control, and loss of inhibition after CACNA1C knock-out (rescued by knock-down-resistant cDNA).
3. **State dependence:** the same IC50 measured at several holding potentials (e.g. −120, −80, −40 mV) and at several stimulation frequencies, on the same cells. If nifedipine inhibits better at depolarised potentials and with frequent stimulation, binding is to the inactivated/open state; the binding assay (1) would then have to be interpreted in terms of the state population it measures.
4. **Tissue selectivity:** the same assay in Cav1.1- (skeletal muscle) and Cav1.3-dominated cells, together with the artery-specific expression of CACNA1C versus CACNA1D, which would say whether the vascular effect of nifedipine reflects Cav1.2 selectivity, Cav1.2 abundance, or the membrane potential of vascular smooth muscle.

## 4. Methods and controls (summary)

* Parsing: the per-phenotype tables store eight numbers in one tab-separated field; they were converted with awk to a numeric matrix (allele letters encoded 1–4) and read with fixed dtypes to stay within the 6 GB memory limit.
* QC and consistency checks as in §1–§2; loci defined from Ensembl 75 gene bodies ±100 kb; a 1 Mb window used for the secondary-signal count (250 kb separation, LD-free).
* Gene-level test: minimum P over QC variants in the gene body × number of such variants (Bonferroni; valid for any LD). Ranking of all 19,430 genes with ≥1 QC variant.
* Distance clumping (1 Mb) instead of LD clumping; therefore the 162/138/21 "loci" counts are approximate and the summed 2f(1−f)BETA² is approximate.
* Controls: positive-control BP genes; two additional UK Biobank traits (pulse rate, arterial stiffness) as specificity checks; the Cav family genes as a comparison set (`tables/locus_cav_and_control_genes.csv`).
* Sequences: two-bit genome reader written from the file-format specification, CDS assembled per transcript, longest CDS chosen, translated, checked for internal stops.
* Expression: Spearman correlations across 37 bulk tissues and cell-type ranks; no deconvolution, no artery sample.

## 5. Conclusions and uncertainties

1. **Disease–target: association, weak-to-moderate and trait-specific.** CACNA1C carries a genome-wide significant intronic signal for diastolic pressure (rs4765675, P = 1.5e-8) that is not significant for systolic pressure or diagnosed hypertension, while the same locus is orders of magnitude more strongly associated with pulse rate. Blood pressure is polygenic (162 loci, each small), so Cav1.2 cannot be called *the* determinant of peripheral resistance from these data. Causal status would need artery eQTL colocalisation/MR and a controlled vascular-cell perturbation.
2. **Target–drug: not established from data here.** Only the chemical identity of nifedipine and the Cav1.2 sequence were obtained. No binding, inhibition, state-dependence or selectivity measurement was reachable; these remain open rather than inferred.
3. **Uncertainties in the inputs:** third-party summary statistics with undocumented phenotype scale and population; LD-free analyses; aggregated expression data without arteries; a ClinVar subset without disease terms.

## 6. Files

Code: `/app/analysis/code/` (`gwas_bp_cacna1c.py`, `gwas_followup.py`, `expression_hpa.py`, `extract_cav_sequences.py`, `sequence_and_ligand.py`, `clinvar_cacna1c.py`, `scan_af3_tar.py`, `remote_zip_ls.py`, `dl_bioconductor.sh`). Logs with every number quoted above: `/app/analysis/logs/` (`gwas_summary.txt`, `gwas_followup_summary.txt`, `expression_summary.txt`, `sequence_ligand_summary.txt`, `clinvar_summary.txt`, `af3_scan.log`, `source_reachability.txt`). Tables: `/app/analysis/tables/`. Figures: `/app/analysis/figures/`.
