# SGLT2 (SLC5A2), HFrEF, and dapagliflozin: rebuilding the two links

## Summary of the two links

I evaluate the requested edges separately: **disease-target** (SLC5A2/SGLT2 → HFrEF) and **target-drug** (dapagliflozin → human SGLT2).

* **Disease-target: weak observational association, with no demonstrated causal role in HFrEF.** SLC5A2 is strongly expressed in kidney cortex, nearly absent in left ventricle, and has no convincing HFrEF genetic signal in the accessible public data. Rare pathogenic variants are associated with renal glucosuria, not HFrEF. Consequently the data support a **prediction/mechanistic hypothesis** that on-target SGLT2 inhibition could alter systemic physiology relevant to HFrEF (notably renal sodium/glucose handling and volume state), but they do **not** establish direct SLC5A2 involvement in the failing human left ventricle. Published clinical benefit of dapagliflozin in HFrEF cannot be transferred to this tissue-target link.
* **Target-drug: direct measurement, strong.** The RCSB entry **8HEZ** is a 2.80 Å cryo-EM structure of human SGLT2–MAP17 with dapagliflozin (ligand **LE6**) modeled in the substrate/binding cavity. Dapagliflozin is completely in the protein cavity by our SASA calculation and makes a compact residue-level interface. The structural and sequence comparison with human SGLT1 shows why SGLT2 selectivity is plausible, but the available public raw data did not include a matched potency/IC50 dataset, so the selectivity magnitude is **not independently quantified here**.

The complete disease → target → drug chain is therefore **not established by the data analyzed here**: the direct drug–target edge is strong, whereas the link from target modulation to HFrEF is an inference from systemic pharmacology and clinical literature rather than a direct disease-target finding.

## Data acquired and analysis performed

All outputs and scripts below were generated locally; paths are relative to `/app`.

### 1. Target identity and tissue expression

* Human UniProt records for SLC5A2 (**P31639**, 672 aa) and SLC5A1 (**P13866**, 664 aa) were retrieved from REST/UniProt and saved as `data/raw/uniprot_P31639.json`, `data/raw/uniprot_P13866.json`, and FASTA files. P31639 annotates SLC5A2 as a plasma-membrane Na+/glucose symporter requiring MAP17 (PDZK1IP1) for full activity, with transport and binding-site features.
* I downloaded GTEx v10 per-tissue TPM matrices from the public adult-gtex bucket for eight tissues relevant to cardiometabolic pharmacology (heart left ventricle, heart atrial appendage, kidney cortex/medulla, liver, terminal ileum, skeletal muscle, aorta), plus the v10 cross-tissue median TPM table (`data/raw/gtex_v10_tpm/*.gct.gz`, `data/raw/gtex_v10_median_tpm.gct.gz`).

**Result (GTEx v10, TPM; number of samples in parentheses; scripts `analysis/summarize_gtex.py` and `analysis/tables/gtex_v10_expression_summary.json`):**

| Tissue | SLC5A2 median TPM (n) | SLC5A2 mean | SLC5A2 samples >0.1 TPM | SLC5A1 median TPM |
|---|---:|---:|---:|---:|
| Kidney cortex | **33.16** (104) | 48.46 | 104/104 | 0.218 |
| Kidney medulla | 1.06 (11) | 18.06 | 11/11 | 0.413 |
| Small intestine terminal ileum | 0.646 (207) | 0.792 | 200/207 | **106.99** |
| Liver | 0.094 (262) | 0.116 | 126/262 | 1.11 |
| Heart left ventricle | **0.0189** (452) | 0.031 | **26/452** | **46.71** |
| Heart atrial appendage | 0.0382 (461) | 0.052 | 61/461 | 23.82 |
| Skeletal muscle | 0.0238 (818) | 0.041 | 82/818 | 0.0395 |
| Aorta | 0.283 (472) | 0.326 | 416/472 | 0.0346 |

The v10 all-tissue median table ranks kidney cortex first for SLC5A2 (33.16 TPM), followed by testis (15.04); the median for left ventricle is 0.0189 TPM, among the lowest of the 68 listed tissues. SLC5A2 is therefore **kidney-enriched, not cardiomyocyte-abundant** by bulk expression. The comparison with SLC5A1 is a negative-control-like check: SLC5A1 is highest in small intestine (106.99 TPM) and is abundant in left ventricle (46.71 TPM), whereas SLC5A2 is barely detectable there. These two genes are not simply exchanged across the two organs. GTEx sample-level Spearman correlations of SLC5A2 with SLC5A1 across these tissues were weak and inconsistent (heart left ventricle rho=0.046, p=0.334; kidney cortex rho=-0.074, p=0.458; terminal ileum rho=0.533, p=1.3e-16), so bulk ventricular SLC5A1 does not provide a surrogate for SLC5A2 expression.

### 2. Human HFrEF expression: perturbation-like comparison with controls

To test whether SLC5A2 changes in human failing myocardium, I used GEO series **GSE141910** (MAGNet left-ventricle RNA-seq), rather than inferring from bulk GTEx alone. GSE141910 labels this subset as dilated cardiomyopathy (DCM), an HFrEF-associated phenotype, rather than using a recorded LVEF cutoff; it is a proxy for human failing left ventricle, not an EF-defined HFrEF cohort. I downloaded the series matrix and 60 individual sample expression files (30 non-failing donor and 30 dilated-cardiomyopathy [DCM] left ventricles) from GEO (`data/raw/GSE141910_series_matrix.txt.gz`, `data/raw/magnet_GSE141910/`), parsed the raw per-sample Ensembl TPM-like values, and compared DCM versus donor with two-sided Mann–Whitney U and Welch t tests (`analysis/analyze_magnet_selected.py`, `analysis/tables/magnet_selected_expr.json`).

**Result (n=30 donor, n=30 DCM, non-failing donor controls):**

* **SLC5A2 was absent from all 60 filtered per-sample expression rows** at `ENSG00000140675`; it is therefore below the panel detection/filtering threshold (the filtered output cannot distinguish a true zero from a low but non-zero value), and no DCM-versus-donor contrast is estimable. This supports low myocardial SLC5A2 transcript in these failing hearts and augments the bulk GTEx result.
* **SLC5A1** was detected in all 60 samples: donor mean 15.525 versus DCM mean 15.237, Mann–Whitney p=0.162, Cohen's d=-0.265. Thus the positive-control-related glucose transporter SLC5A1 is expressed, but it does not significantly differ in this DCM subset.
* **NPPA**, a heart-stress marker used as a positive control, increased from donor mean 14.962 to DCM mean 16.843 (Mann–Whitney p=3.18e-4, Cohen's d=0.99), confirming that the DCM transcriptomes contain the expected disease-associated signal. NPPB mean was 13.393 versus 14.589 (Mann–Whitney p=0.181).

This analysis is an observational disease-versus-control comparison, not a perturbation experiment: it shows that the failing human left ventricle does not supply a substantial SLC5A2 transcript signal, but it cannot exclude low-level, cell-type-restricted, post-transcriptional, or protein-level SGLT2 activity. No validated human myocardial SGLT2 protein abundance dataset was available in the accessible raw resources.

### 3. Human genetic support

I used three complementary public sources:

1. **GTEx v8 eQTL:** I downloaded `GTEx_Analysis_v8_eQTL_independent.tar` from the GTEx public bucket and extracted independent cis-eQTL records for SLC5A2 (`ENSG00000140675`) and SLC5A1 (`ENSG00000100170`) (`data/raw/gtex_v8_independent_eqtls_SLC5A2_SLC5A1.json`). SLC5A2 had an independent eQTL in 16 tissues (for example lung `chr16_31484552_G_A_b38`, beta 0.522, p_beta 5.18e-22; artery tibial `chr16_31484350_G_C_b38`, beta -0.368, p_beta 4.79e-10), but **no independent SLC5A2 eQTL in Heart_Left_Ventricle**; SLC5A1 had an independent heart-left-ventricle eQTL (`chr22_32182925_C_T_b38`, beta -0.144, p_beta 0.0507). This supports genetic regulation of SLC5A2 in some tissues, not a ventricular eQTL that could easily be used for a heart-tissue MR.
2. **GWAS Catalog metadata and summary statistics:** I queried the GWAS Catalog v2 REST API for studies with `efo_trait=heart failure` and inspected the raw archive metadata. The relevant HFrEF study **GCST90654628** is “Heart failure with reduced ejection fraction” (19,495 European-ancestry cases and 258,943 European-ancestry controls, plus 4,254 East Asian-ancestry cases and 197,577 controls; 4,800,324 SNPs), with harmonized summary statistics deposited at EBI FTP. I also identified GCST90654629 (HFpEF, 19,589 European cases/258,943 controls plus 7,154 East Asian cases/197,577 controls) as a specificity comparator and GCST90654630 (non-ischemic HF, 11,742 European cases/691,259 controls plus 11,122 East Asian cases/171,995 controls).
   * The GWAS Catalog v2 association index returned **29 genome-wide-significant associations for HFrEF (GCST90654628)**, none at the SLC5A2 locus (16p11.2; SLC5A2 coordinates GRCh38 chr16:31,483,002–31,490,860, from gnomAD). The chr16 HFrEF association in the index was instead FTO at 16:53,800,695. In the non-ischemic HF study (`GCST90654630`), the only chr16 significant association was ZFHX3 at 16:73,019,123; none was SLC5A2 supplied.
   * In a separate gene-mapped query, SLC5A2 had 82 catalog associations overall, none with a heart/cardiovascular/ventricular EFO trait. The gene-mapped studies list contained 70 SLC5A2-associated studies; no heart-failure trait was among them. This is a **catalog-level association check**, not a formal locus-level MR.
   * I also decoded the two BGZF blocks spanning the SLC5A2 locus from the harmonized GCST90654628 HFrEF summary statistics (byte ranges 92,278,740–92,313,549 of the remote file; `analysis/tables/gwas_hfref_slc5a2_region.json`). Within the 31.48–31.50 Mb window there were **7 variants**, all non-significant: smallest p=0.1919 (rs11865835, beta=-0.0151, se=0.0116); the two GTEx SLC5A2 eQTL variants in the window were rs9934336 (A/G, beta=-0.0126, p=0.2922) and rs11150626 (C/T, beta=-0.0113, p=0.3414). I did not compute a formal eQTL–GWAS Mendelian randomization estimate because this targeted extraction does not span a complete instrument set and the archive full-file retrieval was slow/unstable. This is a missing observation, not a negative result for MR.
3. **Rare variation:** ClinVar E-utilities returned **448 SLC5A2 variants overall** (query “SLC5A2”), with **279** matching “Familial renal glucosuria” (including pathogenic/likely pathogenic classifications), while **“SLC5A2 AND heart failure” returned 0** and **“SLC5A2 AND dilated cardiomyopathy” returned 0**. gnomAD v4 region data for SLC5A2 (chr16:31,483,002–31,490,860) contained 7,372 variant records, including 202 predicted loss-of-function [pLoF] records (89 frameshift, 63 stop-gained, 28 splice-donor, 22 splice-acceptor; category counts overlap for multimapping/consequence categories as returned by the API). gnomAD constraint for SLC5A2 was exp_lof=69.01, obs_lof=67, oe_lof=0.971, oe_lof_upper=1.190, pLI=1.41e-22; for SLC5A1: exp_lof=73.47, obs_lof=42, oe_lof=0.572, oe_lof_upper=0.739. The SLC5A2 constraint values are compatible with a human phenotype that is primarily renal glucosuria rather than severe heart failure, but constraint is not a disease-association test.

Together, the human-genetics data provide **no positive HFrEF-specific SLC5A2 signal** and a clear positive signal for a renal tubular phenotype. The genetic evidence for a causal, ventricular SLC5A2 mechanism in HFrEF is therefore weak/absent in these raw data.

### 4. Mechanistic plausibility across organs

The available data support a mechanistic route that is **systemic and renal**, rather than a direct left-ventricular target route:

* Kidney cortex expresses SLC5A2 at high levels (33.16 TPM median), 104/104 samples >0.1 TPM, whereas heart left ventricle is near the floor (0.0189 TPM; only 26/452 above 0.1 TPM). The encoded protein is annotated in UniProt as an apical plasma-membrane Na+/glucose cotransporter in proximal tubules, with 1:1 Na+:glucose coupling. A drug that inhibits renal SLC5A2 can thereby alter tubular glucose/sodium reabsorption, natriuresis, volume status, and downstream cardiometabolic physiology. That is a plausible *indirect* HFrEF-relevant mechanism.
* A direct cardiac mechanism would require SGLT2 protein or activity in human left ventricular cardiomyocytes, endothelium, or fibroblasts. The GTEx and GSE141910 transcript measurements argue against abundant bulk ventricular expression; they cannot exclude a low-abundance subpopulation. No raw human cardiac protein abundance, SGLT2 activity assay, or tissue-specific SLC5A2 perturbation was available here.
* The mechanistic hypothesis is therefore compatible with a systemic effect on HFrEF while remaining **inconclusive for direct disease-target mediation in the heart**. The observed cardiac benefit of dapagliflozin in published HFrEF trials is a drug-level clinical result; it does not prove that cardiac SLC5A2 is the mediator, and the data here do not establish that.

### 5. Drug identity and direct structural engagement

* **Drug identity:** PubChem returned CID **9887712**, formula **C21H25ClO6**, molecular weight 408.9, InChIKey `JVHXJTBJCFBINQ-ADAARDCZSA-N`; the downloaded SDF and RDKit canonical isomeric SMILES (`CCOc1ccc(Cc2cc([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)ccc2Cl)cc1`) were consistent with the name query. RCSB chemical component **LE6** has the same formula C21H25ClO6, molecular weight 408.873, and the systematic name of dapagliflozin. This links the PubChem compound identity to the ligand modeled in the protein structure.
* **Experimental structure:** RCSB entry **8HEZ** is “Structure of human SGLT2-MAP17 complex with Dapagliflozin,” determined by cryo-EM at **2.80 Å** resolution. Chain A is human SGLT2 with LE6 (dapagliflozin) and a sodium ion; chain B is the MAP17 accessory subunit. MAP17’s nearest CA to dapagliflozin was 18.3 Å (Phe40), so the direct dapagliflozin interface is with SGLT2, not MAP17. This is a measured experimental protein–ligand structure, not a docking prediction.
* **Conformational context:** I downloaded related SGLT2 structures (7VSI, 8HDH, 7YNK, 7YNJ, 9KKW, 9KKQ, 9KMN) and compared their transmembrane domains after aligning SGLT2 chain A. 8HEZ is structurally much closer to the other inhibitor-bound SGLT2 structures 7VSI and 8HDH (C-terminal-domain core CA RMSD 0.594 Å and 0.395 Å, respectively) than to the apo/substrate-state and inward-facing structures (C-axis RMSD 2.82 Å for 7YNK, 1.74 Å for 7YNJ, 2.92 Å for 9KKW, 1.65 Å for 9KKQ, 2.95 Å for 9KMN). In a common C-terminal-domain alignment, the N-domain Cα RMSD was 2.31–3.10 Å and the N-domain centroid shifted 0.66–1.29 Å across those comparisons (script `analysis/conformation_compare.py`; values differ from the earlier global, sequence-aligned comparison, which used all 571 aligned Cα atoms and is reported separately). This supports an inhibitor-bound inward/occluded-like structural class in which dapagliflozin occupies the central sugar-binding cavity. The exact transport state and transition path cannot be assigned from these static homologue structures alone.

### 6. Residue-level dapagliflozin–SGLT2 interface

Using Biopython on the 8HEZ CIF (`analysis/struct_contacts.py`), I measured all protein heavy-atom distances from dapagliflozin (LE6, 28 heavy atoms) to chain-A SGLT2. The ligand has a buried SASA of **611.9 Å²** (isolated 616.7 Å², complex 4.8 Å² using Shrake–Rupley on the deposited coordinates), placing it almost completely inside the SGLT2 cavity. Its lipophilic aglycone tail and glucosyl head contact 23 SGLT2 residues within 4.5 Å; the 20 contacts within 4.0 Å are:

| SGLT2 residue | Ligand atom | Protein atom | Minimum distance (Å) |
|---|---|---:|---:|
| GLN457 | O6 | OE1 | 2.64 |
| SER287 | O4 | OG | 2.68 |
| ASN75 | O5 | ND2 | 2.80 |
| HIS80 | O5 | NE2 | 2.87 |
| GLU99 | O5 | OE2 | 3.05 |
| LYS321 | O5 | NZ | 3.14 |
| TRP291 | O4 | NE1 | 3.24 |
| GLY79 | CL1 | O | 3.29 |
| PHE98 | O3 | O | 3.31 |
| VAL286 | O6 | CG1 | 3.43 |
| ASP454 | C14 | OD1 | 3.43 |
| THR87 | O1 | OG1 | 3.45 |
| VAL157 | CL1 | CG2 | 3.50 |
| ALA102 | O3 | CB | 3.51 |
| PHE453 | C12 | CB | 3.52 |
| GLY83 | C13 | C | 3.59 |
| TYR526 | C15 | OH | 3.66 |
| LEU84 | C9 | CG | 3.67 |
| TYR290 | C17 | CD2 | 3.82 |
| VAL95 | C15 | CG1 | 3.91 |

Beyond 4.0 Å but within 4.5 Å, the pocket contains LEU283 (4.02 Å), LEU274 (4.18 Å), and SER460 (4.21 Å), for a total of **23 SGLT2 residues** within 4.5 Å. The ligand-occupancy tail is modest: only 23/582 (3.95%) SGLT2 residues lie within 4.5 Å, and 32/582 (5.50%) within 6 Å, as a geometric specificity check against indiscriminate cavity contact (`analysis/logs/structural_contacts.log`). The glucosyl hydroxyls form a dense polar network with ASN75, HIS80, GLU99, LYS321, SER287, GLN457, and TYR526; aromatic/hydrophobic residues (TRP291, PHE98, PHE453, TYR290, VAL157, VAL286, LEU84, LEU274, LEU283) surround the aglycone. This is the expected architecture of a competitive SGLT2-inhibitor binding site, and it gives residue-level support for direct engagement.

### 7. Selectivity comparison with human SGLT1

Human SGLT1 (SLC5A1, UniProt P13866) was compared structurally using the inhibitor-bound SGLT1–MAP17 cryo-EM structure **7SLA** (3.15 Å), after pairwise alignment of the SGLT2/8HEZ and SGLT1/7SLA chain-A sequences and a provisional CA superposition. Direct sequence comparison of P31639 and P13866 yielded 412 exact matches over 689 alignment columns (59.8% identity); the structural pocket comparison found an aligned pocket-CA RMSD of 2.08 Å across 23 corresponding SGLT2/SGLT1 pocket residues, with a global CA RMSD of 5.02 Å over 571 aligned residues (reflecting conformational differences between the two structures; `analysis/tables/structural_analysis.json`).

The key selectivity differences are visible at the ligand-contact level. In the dapagliflozin pocket, identity-changing alignments include **SER287→ALA287, ASN75→ASN78, VAL286→LEU286, and VAL157→VAL160** (plus a one-residue shift in the residue-numbering of some conserved positions), while the glucosyl-binding positions GLN457, LYS321, HIS80/83, GLU99/102, ASP454, PHE453 and TYR526 are conserved or align to the same residues. The divergence of the SGLT2 pocket (for example Ser287 and Val286 versus Ala287/Leu286 in SGLT1) is a structural basis for preferential dapagliflozin occupancy of SGLT2 over SGLT1. This is **comparative structural prediction**, not a measured selectivity ratio: I did not retrieve a matched set of human SGLT2 and SGLT1 functional inhibition curves, and the 8HEZ/7SLA comparison is between separately determined cryo-EM structures rather than a dapagliflozin-bound SGLT1 structure.

## What is supported, what is not, and the missing observations

**Target-drug evidence level: direct measurement (strong).** A 2.80 Å experimental human SGLT2–dapagliflozin structure shows the drug identity-matched ligand LE6 almost fully buried in the SGLT2 transport cavity, with 23 residues within 4.5 Å and the sugar-binding network occupied. The comparison to SGLT1 supplies a plausible selectivity mechanism from sequence and structure, though not a measured affinity ratio.

**Disease-target evidence level: association/prediction only (weak for a direct HFrEF mechanism).** The bulk human expression data show kidney-specific SLC5A2 expression and negligible ventricular expression; a 30-versus-30 human DCM-versus-donor left-ventricular RNA-seq comparison has SLC5A2 undetected while positive-control NPPA rises; GTEx eQTLs do not include a left-ventricular SLC5A2 eQTL; ClinVar links SLC5A2 predominantly to renal glucosuria, with zero HFrEF/DCM variants; and the public GWAS Catalog association index for HFrEF has no significant SLC5A2 locus. The results are consistent with a renal/systemic mechanism relevant to HFrEF but do not provide a causal target-disease link in the heart.

The missing observations needed to elevate the disease-target edge are: (i) a formal cis-eQTL/pQTL Mendelian-randomization or colocalization analysis using the full HFrEF summary statistics and appropriate instruments (the raw full-file download did not complete reliably here; only the targeted 7-variant SLC5A2-window slice and publicly indexed associations were obtained); (ii) direct human HFrEF left-ventricular SLC5A2 protein abundance and activity measurements, ideally cell-type-resolved; and (iii) a controlled perturbation of SLC5A2 specifically in kidney versus heart/cardiomyocytes with an HFrEF outcome. For the selectivity claim, a matched human SGLT1 vs SGLT2 functional inhibition/transport assay or a dapagliflozin-bound human SGLT1 structure is missing.

## Reproducibility files

Key scripts are `analysis/struct_contacts.py`, `analysis/conformation_compare.py`, `analysis/summarize_gtex.py`, `analysis/analyze_magnet_selected.py`, `analysis/parse_tbi.py`, and `analysis/gwas_tabix_slice.py`; raw downloads are under `data/raw/`. Relevant outputs are `analysis/tables/structural_analysis.json`, `analysis/tables/conformation_compare.json`, `analysis/tables/gtex_v10_expression_summary.json`, `analysis/tables/gtex_v10_median_by_tissue.json`, `analysis/tables/gtex_crossgene_correlation.json`, `analysis/tables/magnet_selected_expr.json`, and logs in `analysis/logs/`.
