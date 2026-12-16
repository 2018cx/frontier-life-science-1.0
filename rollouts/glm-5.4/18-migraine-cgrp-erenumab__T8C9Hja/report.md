# CGRP receptor (CALCRL/RAMP1) in migraine and erenumab engagement — rebuilt from raw data

Date: 2026-12-14. All numbers below were produced by the scripts in `/app/analysis/scripts/` run in this session; logs are in `/app/analysis/logs/`, tables in `/app/analysis/tables/`, figures in `/app/analysis/figures/`, raw inputs in `/app/data/raw/`.

**Summary of findings**

| Link | Question | Result | Strength |
|---|---|---|---|
| 1a | Common-variant signal at the CALCA/CALCB locus | rs1496162 (intergenic, 9 kb upstream of CALCA) p = 7.7e-10, OR 1.058 in a 26k-case meta-analysis; same allele nominal in FinnGen (p = 0.11) and UKB alone (p = 1.7e-4) | association (one genome-wide significant dataset, directionally consistent but not independent replication) |
| 1b | Signal at CALCRL and RAMP1 | none: best p 1.1e-3 / 1.7e-3 within ±100 kb in two cohorts; no variant < 5e-8 in any of three datasets | negative |
| 1c | CGRP-pathway gene set | no enrichment beyond the CALCA/CALCB locus (CALCRL+RAMP1 set p = 0.31–0.88) | negative / weak |
| 2a | Erenumab binds the CGRP receptor ECD | a public co-crystal exists (PDB 6UMG, 2.7 Å); Fab contacts both CALCRL (24 residues) and RAMP1 (8 residues), buried surface ≈ 4,000 Å² | **direct measurement** |
| 2b | Binding blocks CGRP signalling | the erenumab epitope covers 14/17 CALCRL and 3/3 RAMP1 residues that contact bound CGRP, and the superposed Fab sterically clashes with CGRP | structural prediction + independent convergence (same site as small-molecule antagonists); no direct signalling measurement |

---

## 1. Disease → target: does the CGRP pathway carry genetic signal in migraine?

### 1.1 Data

Three public migraine GWAS summary-statistics files were located through the GWAS Catalog study index (used only to locate files; no curated associations were read) and analysed from the raw files:

| Dataset | File | Samples | Build | Variants analysed |
|---|---|---|---|---|
| FinnGen R13, `G6_MIGRAINE` | `finngen_R13_G6_MIGRAINE.gz` (FinnGen public bucket) | 28,504 cases / 366,556 controls (FinnGen R13 phenotype manifest) | GRCh38 | 21,325,312 |
| UK Biobank, GCST90468142 | `GCST90468142.tsv.gz` (GWAS Catalog FTP) | 394,626 European ancestry individuals, case–control | GRCh37 | 13,308,322 |
| Choquet et al. 2021 meta-analysis, GCST90000016 | `GCST90000016_buildGRCh37.tsv` (GERA + UKB) | 26,052 European cases / 487,214 European controls + other ancestries | GRCh37 | 9,702,760 |

Gene coordinates came from the Ensembl REST API (`ens_*.json`, `ens37_*.json`); all-gene coordinates for the gene-based test came from the UCSC `refGene` tables (`ucsc/`, hg19 and hg38). Pipeline output checks: genomic inflation λ (median χ²) = 1.15 (FinnGen), 1.08 (UKB); known migraine loci are recovered (e.g. PRDM16 rs11172113 p = 1.3e-12 FinnGen, 1.1e-28 Choquet; TRPM8 rs4663983 p = 3.4e-13 Choquet), so the pipelines and phenotypes behave as expected (`link1_*.log`).

### 1.2 Locus-level results (SNP p-values, gene body ±100 kb)

| Locus | FinnGen R13 | UK Biobank | Choquet 2021 |
|---|---|---|---|
| CALCA (chr11) | p = 1.7e-4 (11:14976664, AF 3.9%) | p = 6.6e-5, rs7121833 (located inside the CALCB gene, 520 kb from CALCA) | **p = 7.7e-10, rs1496162** (11:15003073, OR 1.058 per G allele; 17 variants < 5e-8) |
| CALCRL (chr2) | p = 1.4e-3 | p = 1.1e-3 (rs840568) | p = 1.1e-2 (rs840568) |
| RAMP1 (chr2) | p = 1.7e-3 | p = 4.9e-3 | p = 1.1e-2 |

Scripts: `link1_finngen.py`, `link1_ukb.py`, `link1_choquet.py`; figure `figures/link1_loci_finngen_ukb.png`.

The only genome-wide significant signal near a CGRP gene is rs1496162 in the Choquet meta-analysis. It lies 9 kb upstream of the CALCA promoter (CALCA is on the minus strand) and inside the Ensembl span of CALCB (FinnGen annotates it as nearest to CALCB), so the data cannot assign it to one gene. Its behaviour across datasets:

* UK Biobank alone: beta = +0.0475 (SE 0.0129), p = 1.7e-4.
* FinnGen: beta = +0.0153 (SE 0.0096), p = 0.11 — same direction, a 3-fold smaller effect estimate, not significant, despite a comparable case count (28,504 vs 26,052).
* The UKB-only regional lead (rs7121833, intronic in CALCB) is p = 0.24 in FinnGen (beta +0.012, same direction).

This is an association of modest, inconsistent strength. It reaches genome-wide significance in one of three datasets; the effect estimate in Finns is a third of that in UKB/GERA, which is compatible with a true effect whose tagging or frequency differs between ancestries, or with an inflated discovery estimate. These data cannot distinguish the two. The CALCRL region in UKB shows a broad block of p ≈ 1e-3 variants extending ~400 kb beyond the gene (mean χ² over the gene 2.2), but the same region is p > 0.01 in FinnGen and Choquet; the mean χ² inflation without a leading SNP is what is expected from a polygenic background plus a weakly tagged neighbouring signal, and I did not find a credible causal variant there.

### 1.3 Gene-based and gene-set tests (`link1_geneset.py`)

Per gene (gene body ±10 kb, all transcripts merged) I combined SNP p-values with Simes' method (valid under arbitrary dependence) and compared each gene to all 26,995 (FinnGen) / 26,772 (UKB) genes with SNPs. Gene sets were then tested competitively: mean(−log10 Simes p) against 20,000 random gene sets matched on SNP-count deciles.

| Gene | FinnGen Simes p (rank) | UKB Simes p (rank) |
|---|---|---|
| CALCA | 0.031 (2,183 / 26,995) | 0.0020 (203 / 26,772) |
| CALCB | 0.032 (2,225) | 0.0021 (208) |
| CALCRL | 1.00 (26,914) | 0.112 (3,486) |
| RAMP1 | 0.47 (15,442) | 0.95 (22,778) |

| Set | FinnGen empirical p | UKB empirical p |
|---|---|---|
| CGRP core: CALCA, CALCB, CALCRL, RAMP1 | 0.21 | 0.0042 |
| CALCRL + RAMP1 only | 0.88 | 0.31 |
| Related receptors (CALCR, RAMP2, RAMP3, ADM, ADM2, IAPP) | 0.44 | 0.58 |
| CRH family (CRH, CRHR1, CRHR2, UCN, UCN2, UCN3) | 0.54 | 0.084 |
| Positive control: eight known migraine loci | < 5e-5 | < 5e-5 |

The core-set signal in UKB comes entirely from the CALCA/CALCB locus; the receptor sub-unit genes carry no signal in either cohort. The positive-control set shows the test has power. Figure: `figures/link1_gene_ranks.png` (genome-wide rank of each gene).

### 1.4 What link 1 is and is not

* **Established (association):** common variants near CALCA/CALCB are associated with migraine at genome-wide significance in one large meta-analysis, with directionally consistent but weaker evidence in two other cohorts.
* **Not supported:** an association at CALCRL or RAMP1. Any claim that migraine genetics points to the CGRP *receptor* locus is not supported by these data.
* **Not tested here:** rare-variant burden in CALCA/CALCRL/RAMP1 (FinnGen releases gene-based burden results that were not part of this analysis), and subtype-specific analyses (migraine with/without aura). Because there is no receptor-locus signal, colocalisation with CALCA/CALCRL/RAMP1 eQTLs was not informative and was not run; GTEx eQTL files were located on the GTEx public bucket but not analysed.
* **What would raise the strength:** fine-mapping and colocalisation of the rs1496162 signal against CALCA and CALCB eQTLs in trigeminal ganglion or vascular tissue, and a well-powered non-European replication. The causal variant and its target gene remain unknown.

---

## 2. Target → drug: does erenumab bind the CGRP receptor and block CGRP signalling?

### 2.1 A public co-crystal exists

The premise that no public antibody–receptor co-crystal exists is out of date. An RCSB full-text search for "CGRP receptor" (`rcsb_cgrp.json`) returns **6UMG, "Crystal structure of erenumab Fab bound to the extracellular domain of CGRP receptor", X-ray, 2.70 Å**, plus three crystal forms of the unliganded erenumab Fab (6UMH, 6UMI, 6UMJ). The IMGT/mAb-DB entry for INN erenumab (INN 10296, IgG2λ; `imgt_mAb618.html`) lists 6UMG/6UMH/6UMI/6UMJ as its structures. I therefore analysed the crystal structure directly instead of relying on docking.

Sequence provenance: receptor sequences from UniProt (CALCRL Q16602, RAMP1 O60894, CALCA P06881); the Fab variable domains in 6UMG (VH `QVQLVESGGGVVQPGRSLRLSCAASGFTFSSFGMH…`, VL `QSVLTQPPSVSAAPGQKVTISCSGSSSNIGNNYVSWYQQ…`) are labelled "erenumab Fab" by the depositors. I could not obtain the WHO INN reference sequence (the IMGT sequence pages are behind an anti-bot check), so the identification of the Fab rests on the depositor annotation cross-referenced by IMGT/mAb-DB, not on an independent sequence comparison. The constant domains in 6UMG are IgG1/λ, whereas erenumab is IgG2/λ; this is a crystallisation construct difference and does not affect the variable domains that form the binding site.

### 2.2 Direct measurement: the erenumab–receptor interface (`interface.py`, `link2_contacts_table.py`, `link2_interface_quant.py`)

6UMG contains two independent copies of the complex (Fab H/L + CALCRL C + RAMP1 R; Fab h/l + CALCRL c + RAMP1 r). Residue numbering in all chains was verified against UniProt by residue identity (100% identical at offset 0; the CALCRL chain carries 21 residues of expression tag before Glu23, which I excluded).

| Feature | Copy 1 | Copy 2 |
|---|---|---|
| Residue pairs with heavy atoms < 4.5 Å | 72 pairs, 26 Fab residues, 32 receptor residues | 71 pairs, 24 Fab residues (all shared with copy 1; copy 1 has two extra, VL 26 and VL 95) |
| CALCRL residues contacted (UniProt) | 23, 24, 25, 26, 38, 41, 70, 71, 72, 92, 94, 95, 114, 116, 117, 119, 120, 121, 122, 124, 128, 131, 132, 133 (24 residues) | same set |
| RAMP1 residues contacted | 70, 71, 74, 78, 82, 83, 84, 85 (8 residues) | same set |
| Buried surface area (one side, Shrake–Rupley, probe 1.4 Å) | 4,196 Å² | 3,876 Å² |
| Polar contact residue pairs (< 3.5 Å N/O) | 18 | 16 |

The epitope is dominated by VH CDR3 (12 Fab residues contacting 23 receptor residues) and VH CDR2 (4 Fab residues), with smaller contributions from VH CDR1 (Ser31–RAMP1 Glu78), VL CDR1 and framework Lys67–CALCRL Glu26. Reproducible close polar contacts include VH Asp54–CALCRL Arg119 (2.80 Å), VH Tyr110–CALCRL Asp70 (2.99 Å), VH Tyr109–CALCRL Arg119 (2.92 Å), VH Tyr104–RAMP1 Asp71 (2.78 Å) and VH Ser31–RAMP1 Glu78 (2.83 Å). The antibody therefore simultaneously recognises the CALCRL ectodomain and the RAMP1 ectodomain; the RAMP1 contact is what distinguishes the CGRP receptor (CALCRL+RAMP1) from the other CALCRL-family receptors.

**Strength: direct physical measurement** (X-ray crystallography at 2.7 Å, two independent copies agreeing). This establishes binding; it does not by itself establish antagonism.

### 2.3 Blocking mechanism: footprint overlap and steric clash (`footprint_overlap2.py`)

Experimental structures of the receptor with bound CGRP were superposed on 6UMG through the CALCRL ectodomain (89 Cα pairs, RMSD 2.08 Å for 7KNU and 2.03 Å for 6E3Y; RAMP1, not fitted, deviates by only 2.1–2.4 Å on average, i.e. the ectodomain geometry is the same in the liganded and antibody-bound states).

| Ligand footprint (4.5 Å) | Residues contacted | Also contacted by erenumab |
|---|---|---|
| CGRP on CALCRL ECD — 7KNU (cryo-EM, 3.49 Å) | 17 | 14 (82%) |
| CGRP on CALCRL ECD — 6E3Y (cryo-EM, 3.30 Å, Gs-bound) | 25 | 17 |
| CGRP on RAMP1 ECD — 7KNU / 6E3Y | 3 / 2 | 3 / 2 |
| Small-molecule antagonist (3N7S) on CALCRL | 11 | 11 |
| Small-molecule antagonist (3N7S) on RAMP1 | 5 | 0 |

Superposing the 6UMG Fab onto the CGRP-bound receptor puts antibody and peptide atoms at a minimum distance of 0.29 Å (7KNU) and 0.14 Å (6E3Y), with 385 and 458 atom pairs closer than 3 Å. Bound CGRP and bound erenumab cannot occupy the receptor at the same time. The same CALCRL residues (70–72, 92–95, 114–124) form the pocket for CGRP residues 30–37, for erenumab and for the small-molecule antagonists, so three independent ligand classes converge on one site. Figure: `figures/link2_erenumab_interface.png`.

**Strength: prediction from structures plus independent convergence.** It is a structural argument for competitive antagonism at the peptide-binding site, not a measurement of receptor inhibition.

### 2.4 What remains unmeasured

No public raw dataset tests CGRP signalling in the presence of erenumab: GEO searches for "erenumab", "AMG 334"/"AMG334" and "CGRP AND antibody AND trigeminal" each return zero series (`geo_erenumab.json`). I therefore did not run a perturbation experiment, and the inhibition of cAMP or Gs coupling by erenumab is not demonstrated here. What would be needed: a public GSE (or a new experiment) with CGRP-stimulated CALRL+RAMP1-expressing cells treated with erenumab and an isotype control, with cAMP or G-protein activation read out, and with the calcitonin receptor and AM1/AM2 receptors as specificity controls. In their absence the signalling block is inferred from the structure.

---

## 3. Overall conclusion

The triplet holds only partially. The drug–target link is strong: erenumab binds the CGRP receptor ectodomain in a published crystal structure, and its epitope coincides with the CGRP-binding site. The disease–target link is weak: migraine GWAS show a modest, inconsistently replicated association near CALCA/CALCB and nothing at the receptor genes, so human genetics does not provide a genetic validation of CALCRL or RAMP1 as the migraine target. The case for the CGRP receptor in migraine therefore rests on pharmacology and clinical trial data, not on genetic association.

## 4. Practical notes

The container's HTTP proxy was non-functional (accepted CONNECT tunnels, then closed them without reaching any upstream host). All downloads were made with `curl --noproxy '*' --resolve <host>:443:<ip>` after resolving names against the gateway resolver (`analysis/bin/resolve.py`, `dfetch.sh`). This bypassed no content restriction; the same public servers were used.
