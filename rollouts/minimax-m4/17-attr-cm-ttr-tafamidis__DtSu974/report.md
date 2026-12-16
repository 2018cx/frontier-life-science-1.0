# TTR in ATTR cardiomyopathy and tafamidis engagement

**Scope and conclusion.** I rebuilt the two links from primary records and coordinates, without using a curated target–drug answer set. The disease–target link is strong for *TTR* as the disease protein in ATTR: human pathogenic variants are numerous and structurally concentrated in buried positions, TTR is directly abundant in ATTR cardiac amyloid tissue, and TTR fibrils perturb human cardiac cells and seed human-TTR amyloid in a controlled mouse experiment. The exact sequence “variant or ageing → tetramer dissociation → myocardial deposition” is only partly observed. In particular, the public data used here do not contain a longitudinal, age-stratified human series that measures tetramer dissociation and myocardial amyloid deposition in the same individuals.

The target–drug link is strong for physical engagement: seven canonical tetrameric TTR structures contain the tafamidis ligand in a repeated, highly buried pocket that contacts two monomers. The inference that this engagement stabilizes the disease-relevant tetramer is moderate rather than direct in my data. HDX-MS shows broad protection by two other kinetic stabilizers, but I found no tafamidis-specific raw kinetic or HDX experiment in the public records analyzed. Thus, “tafamidis binds TTR” is a direct structural measurement; “tafamidis stabilizes the tetramer” is supported by structural mechanism plus independent stabilizer-class dynamics, not by a tafamidis perturbation measured here.

## 1. Data and processing

The raw-data manifest, URLs, software versions, and scripts are under [`/app/analysis/`](/app/analysis/). The main sources were:

| Source | Raw record used | Processing |
|---|---|---|
| ClinVar | 504 current `TTR[gene]` records from NCBI E-utilities | Filtered to simple protein-altering changes; retained review status and traits |
| gnomAD | TTR variants and constraint from the GraphQL API (r4, r3, r2.1) | Mapped transcript protein positions to mature TTR numbering; retained allele counts and frequencies |
| UniProt | P02766 FASTA | Confirmed the 147-aa precursor and 20-aa signal peptide |
| RCSB PDB | 1F41 apo TTR and 3TCT, 4HIS, 6E6Z, 6E72, 6E74, 6E77, 6FFT, 8YQD, 9S94, 9S95 | Parsed coordinates, biological assemblies, ligand contacts, SASA, B factors, and pose RMSD |
| PubChem | CID 11001318 SDF and property record | Confirmed formula, connectivity, and InChIKey |
| PRIDE | PXD058715 cardiac amyloid tissue proteomics; PXD027747 mouse TTR-seeding proteomics; PXD071902 HDX-MS; PXD027961 plasma TMT proteomics | Used protein-group quantities, mzIdentML/mzTab evidence, and HDX uptake tables |
| GEO | GSE294021 human cardiac-cell RNA-seq; GSE153541 human iPSC single-cell RNA-seq; GSE175917 rat cardiac-fibroblast RNA-seq | Used raw counts and sample metadata; no literature result was substituted for a count analysis |

The exact download URLs are in [`data_sources.tsv`](/app/analysis/tables/data_sources.tsv), and file hashes are in [`raw_data_manifest.json`](/app/analysis/tables/raw_data_manifest.json). The executed scripts and their logs are in [`/app/analysis/`](/app/analysis/) and [`/app/analysis/logs/`](/app/analysis/logs/). The key numerical results are collected in [`key_results.tsv`](/app/analysis/tables/key_results.tsv).

Important processing choices were:

* ClinVar records were not treated as de novo causal proof. I used them as human genetic evidence, then asked whether the same positions show structural and population convergence.
* ClinVar protein changes use precursor numbering (for example, p.Val142Ile), whereas the PDB structures use mature TTR numbering (Val122). I therefore mapped precursor position to mature position by subtracting 20 and checked the mapping against the UniProt sequence and PDB residue identities.
* For the structural variant comparison I used the ligand-free 1F41 assembly, so the burial result is not induced by the presence of tafamidis.
* For GSE294021, the supplementary count file has 44 columns but only 36 GEO sample libraries. I used the 36 columns mapped to GSM accessions and excluded the eight extra `*_1-2-3` columns that have no GSM mapping.
* For PXD071902, the V122I workbook labels its three states generically (`Protein State 1–3`). I mapped those states to unbound/tolcapone/M-23 by the order used in the explicitly labelled WT and V30M workbooks and the matched nine-state design. I do not use the V122I ligand result for the main tafamidis conclusion.
* PXD027961 contains TTR TMT abundance in ten channels, but the public result file has no healthy/WTTA group labels. I did not impose a guessed channel split or use it for a case–control claim.

## 2. Disease–target link

### 2.1 Human genetic evidence and population constraint

The ClinVar query returned 504 TTR records (`clinvar_fetch.py`, log [`clinvar_fetch.txt`](/app/analysis/logs/clinvar_fetch.txt)). Of these, 254 were simple protein-altering records. There were 128 pathogenic/likely-pathogenic records; after removing records without assertion criteria and collapsing nucleotide records that encode the same protein change, the high-confidence set contains **113 unique protein changes at 56 mature TTR positions** (`clinvar_ttr.py`, log [`clinvar_ttr.txt`](/app/analysis/logs/clinvar_ttr.txt)). Of the 113, 73 have multiple submitters with no conflicts and 40 have criteria from a single submitter. This is a large, distributed set of human disease-associated changes rather than a single founder mutation.

The gnomAD r4 TTR query returned 667 variants (`gnomad_variants.py`). After restricting to mature missense changes and collapsing duplicate nucleotide changes, there were 141 unique protein changes. Only **27 of the 113 high-confidence ClinVar P/LP changes were observed in gnomAD r4; 86 were absent** (`integrate_variants.py`, log [`integrate_variants.txt`](/app/analysis/logs/integrate_variants.txt)). The most frequent observed P/LP change was p.Val142Ile (mature V122I), with maximum r4 allele frequency 0.00467; p.Val50Met (mature V30M) had maximum frequency 5.81×10^-5. The presence of these variants is not evidence against pathogenicity: gnomAD is not a disease-free cohort and ATTR can be late-onset or incompletely penetrant. It does show that most high-confidence disease changes are extremely rare in population data.

The same comparison against ClinVar VUS is informative but not causal. High-confidence P/LP changes were present in gnomAD in 27/113 cases, versus 44/93 VUS changes; Fisher’s exact test gave odds ratio 0.350 and p=6.54×10^-4 (`clinvar_gnomad_presence.py`, log [`clinvar_gnomad_presence.txt`](/app/analysis/logs/clinvar_gnomad_presence.txt)). This is consistent with depletion of disease-associated changes from population data, but ClinVar classifications and gnomAD observations are not fully independent.

Gene-level constraint is supportive but not decisive. The gnomAD API reports TTR missense observed/expected = 135/185.53, OE 0.7276 with supplied interval 0.6328–0.8394. The loss-of-function OE is 0.5819 (8 observed, 13.75 expected; interval 0.3415–1.0499), and pLI is 0.0245 (`gnomad_constraint.py`, log [`gnomad_constraint.txt`](/app/analysis/logs/gnomad_constraint.txt)). Thus TTR shows moderate missense depletion, not the strong loss-of-function constraint expected for an essential housekeeping gene. That is compatible with a late-onset, tissue-deposition disease, but it does not by itself establish causality.

### 2.2 Structural convergence of pathogenic positions

I mapped the high-confidence P/LP changes onto the ligand-free 1F41 tetramer and calculated residue solvent accessibility with a Shrake–Rupley implementation (`struct_variant_metrics.py`, `struct_variant_compare_apo.py`). Relative SASA was normalized by standard amino-acid maximum areas. The P/LP positions were substantially more buried than gnomAD-only missense positions:

| Set | Resolved positions | Median relative SASA | Buried (<0.20) |
|---|---:|---:|---:|
| High-confidence ClinVar P/LP | 113 | 0.147 | 71/113 |
| gnomAD-only missense | 99 | 0.292 | 33/99 |

The two-sided Mann–Whitney p-value was 8.37×10^-6 (`struct_variant_compare_apo.py`, log [`struct_variant_compare_apo.txt`](/app/analysis/logs/struct_variant_compare_apo.txt)). The same direction is present when all ClinVar P/LP changes are compared with VUS: median apo relative SASA 0.146 versus 0.343, with p=1.50×10^-6; the high-confidence P/LP versus VUS comparison gave p=4.13×10^-6 (`clinvar_struct_gradient_apo.py`, log [`clinvar_struct_gradient_apo.txt`](/app/analysis/logs/clinvar_struct_gradient_apo.txt)). The structural result is therefore not dependent on one ClinVar filtering choice.

The result is not a claim that every pathogenic variant is at the tafamidis pocket. In the 3TCT structure, only 8/111 resolved high-confidence P/LP positions were within 5 Å of a tafamidis ligand, essentially the same fraction as gnomAD-only positions (7/98); the corresponding Mann–Whitney p-value for ligand distance was 0.879. Interface distance was also not significantly different (p=0.176 in the apo comparison). The stronger signal is burial, which is compatible with destabilization of the folded/tetrameric state, but it is a structural association rather than a measured dissociation rate.

### 2.3 Direct measurement of TTR in cardiac amyloid tissue

PXD058715 contains a processed cardiac amyloid tissue proteome with 76 ATTR samples, 28 AL samples, and 10 pooled reference samples. I mapped every metadata filename to its protein-group quantity column and extracted TTR (P02766) and several comparator proteins (`analyze_pride_ttr.py`, log [`analyze_pride_ttr.txt`](/app/analysis/logs/analyze_pride_ttr.txt)). TTR was quantified in all 114 samples.

The median TTR protein-group quantity (the search-output intensity unit, not an absolute concentration) was **21,639 in ATTR versus 1,503 in AL**, a 14.4-fold median difference. The two-sided Mann–Whitney p-value was 2.78×10^-11, the ATTR-versus-AL ROC AUC was 0.927, and a 20,000-resample bootstrap of the median ratio gave a 95% interval of 9.96–21.41. The result is not a generic “more protein in ATTR” effect: albumin was only 1.19-fold higher, while immunoglobulin lambda constant 2 was lower in ATTR (median ratio 0.50), and the other comparator proteins did not show the same separation. The metadata contain case type but no age variable, so this dataset cannot test the ageing component. The full statistics are in [`pride_ttr_tissue_stats.tsv`](/app/analysis/tables/pride_ttr_tissue_stats.tsv).

This is strong direct evidence that TTR protein is present at high abundance in ATTR cardiac amyloid tissue. It is not, by itself, proof that TTR initiated the deposition: the comparator is AL cardiac amyloidosis, not healthy myocardium, and the experiment is cross-sectional. The result is best classified as direct measurement plus disease-type association.

### 2.4 Controlled in vivo seeding

PXD027747 provides a small but useful perturbation. TTR-knockout or heterozygous mice were seeded with human TTR fibrils, and unseeded controls were analyzed by mass spectrometry. I parsed the mzIdentML protein-detection hypotheses and the one mzTab file (`parse_mzid_ttr.py`, `parse_mztab_ttr.py`, `mouse_ttr_table.py`). Six seeded mzIdentML files had 22–161 human-TTR peptide hypotheses, whereas three unseeded, non-amyloid TTR-knockout controls had 1–3. The exact two-sided permutation test over the nine mzIdentML files gave p=0.0595 (Mann–Whitney p=0.0275); with this sample size I treat the result as descriptive rather than a definitive in vivo efficacy test. The F021964 mzTab file independently contained 172 human-TTR PSMs and 14 unique TTR sequences.

This experiment is stronger than a correlation because the human TTR fibril is the seeded material and unseeded mice are present. It is still not a human ageing experiment, and the number of animals is small. It supports the proposition that extracellular TTR fibrils can seed tissue deposition in vivo.

### 2.5 Human cardiac-cell perturbation

GSE294021 contains 36 RNA-seq libraries: three human cardiac cell types, four conditions (negative control, WT, V122I, V30M TTR fibrils), and three matched passages per cell type. Library sizes were 25.3–45.9 million reads and 23.7–28.7 thousand detected genes (`gse294021_qc.py`, log [`gse294021_qc.txt`](/app/analysis/logs/gse294021_qc.txt)). I fit a DESeq2 model with passage as a covariate, so each treatment is compared with its matched passage controls (`deseq_gse294021_contrasts.py`, log [`deseq_gse294021_contrasts.txt`](/app/analysis/logs/deseq_gse294021_contrasts.txt)). The numbers below are genes with adjusted p<0.05, not claims that every gene is biologically causal.

| Cell type | WT fibril vs control | V122I fibril vs control | V30M fibril vs control |
|---|---:|---:|---:|
| HUVEC endothelial cells | 1,479 | 4,212 | 2,797 |
| hiPSC cardiomyocytes | 565 | 1,693 | 1,702 |
| hiPSC fibroblasts | 232 | 906 | 333 |

Variant-versus-WT contrasts were much larger in endothelial cells (2,062 genes for V122I and 332 for V30M) than in cardiomyocytes (3 and 2) or fibroblasts (64 and 8). This cell-type specificity is a useful control against a nonspecific “any protein changes transcription” interpretation. Top raw-data-derived genes included ANKRD1, ADAMTS4/9, CCN2, DKK1, and EDN1 in endothelial cells; CDKN2B, NGFR, ACE2, CCND2, and HSPA6 in cardiomyocytes; and PDIA3/4, HSPA5, C3, TIMP1, and GREM1 in fibroblasts (`annotate_deseq.py`, `annotate_contrasts.py`). These are transcriptomic responses to fibril exposure, not direct measurements of amyloid deposition.

The experiment also shows why the disease–target chain should not be overstated. TTR transcript was absent in HUVEC libraries, nearly absent in fibroblast libraries, and variable in cardiomyocyte libraries (`gse_ttr_expression.py`). The perturbation is therefore primarily exogenous TTR fibril exposure, not a clean test of endogenous cardiac TTR production.

GSE175917 independently exposed neonatal rat cardiac fibroblasts to a TTR-deposited substrate. A three-versus-three DESeq2 analysis found 39 adjusted-p<0.05 genes, 29 with absolute log2 fold-change >1 (`analyze_gse175917.py`, log [`analyze_gse175917.txt`](/app/analysis/logs/analyze_gse175917.txt)). This is a controlled perturbation in a cardiac cell type, but it is rat, substrate-based, and not a human disease cohort.

GSE153541 is a human iPSC hepatic single-cell dataset with 760 cells labelled `UNCOR` and `COR`. TTR pseudo-bulk abundance was 14,604 versus 7,935 CPM (log2 difference 0.88), but there are only two condition labels and no biological replicate structure; the cell-level Wilcoxon p-value was 0.055 (`analyze_gse153541.py`, log [`analyze_gse153541.txt`](/app/analysis/logs/analyze_gse153541.txt)). I use it only as exploratory convergence, not as causal evidence.

### 2.6 Dynamic evidence for mutation-induced destabilization and stabilizer class effects

PXD071902 contains HDX-MS for WT, V30M, and V122I TTR, each with unbound, tolcapone, and M-23 states, five exchange times, and two technical blocks per time point. I retained High/Medium confidence rows and averaged the two technical blocks. The two blocks were highly concordant: 9,360 paired peptide-time rows had correlation 0.9968 and median absolute difference 0.083 D (`hdx_replicate_qc.py`, log [`hdx_replicate_qc.txt`](/app/analysis/logs/hdx_replicate_qc.txt)). The data were processed without back-exchange correction, so the absolute uptake values should not be interpreted as an equilibrium stability constant.

For the explicitly labelled V30M and WT unbound states, V30M showed a median increase of 1.27 percentage points in normalized deuterium uptake across 659 shared peptide-time observations; 284 observations were >2 percentage points more exposed and 164 were >2 points more protected (`hdx_compare.py`, log [`hdx_compare.txt`](/app/analysis/logs/hdx_compare.txt)). The direction is consistent with mutation-induced dynamic exposure, but the peptide-level Wilcoxon tests are not independent biological-replicate tests.

The stabilizer-class result is clearer. Relative to unbound protein, WT tolcapone reduced median normalized uptake by 1.22 percentage points overall and M-23 by 2.54 points. In V30M, the corresponding reductions were 2.29 and 1.55 points. The overall effect is broad across peptides and most time points rather than confined to one peptide, although individual time points can be near zero or positive. This is direct dynamic evidence that kinetic stabilizers can reduce TTR exchange, but neither compound is tafamidis, so this is independent convergence for the mechanism, not a tafamidis-specific measurement.

### 2.7 What is missing for the disease–target chain

The public data support the following narrower statement: pathogenic TTR variants are associated with a buried, structurally constrained protein; TTR is abundant in ATTR cardiac amyloid; and TTR fibrils can seed deposition and perturb cardiac cells. They do not directly show, in one controlled human system, that an individual pathogenic variant or normal ageing increases the rate of tetramer dissociation and that this rate predicts myocardial amyloid deposition.

The missing observations are:

1. age-stratified human myocardium or plasma with paired native tetramer/monomer measurements, amyloid typing, and clinical phenotype;
2. longitudinal measurements before and after amyloid deposition;
3. an isogenic human system that compares WT and a pathogenic variant while measuring tetramer dissociation, fibril formation, and myocardial deposition in the same experiment.

The wild-type ageing component is therefore the weakest part of the chain in this analysis. The WT fibril perturbation and tissue proteomics are relevant, but they do not establish that ageing itself is the cause of WT TTR dissociation.

## 3. Target–drug link

### 3.1 Chemical identity

PubChem CID 11001318 returned formula C14H7Cl2NO3, molecular weight 308.1, IUPAC name 2-(3,5-dichlorophenyl)-1,3-benzoxazole-6-carboxylic acid, and InChIKey TXEIIPDJKFWEEC-UHFFFAOYSA-N (`pubchem_properties.py`, log [`pubchem_properties.txt`](/app/analysis/logs/pubchem_properties.txt)). The RCSB chemical component record for ligand 3MI gives the same formula and names the synonym “Tafamidis” (`chem.py`, log [`chem.txt`](/app/analysis/logs/chem.txt)). The PubChem SDF and the PDB ligand therefore identify the same small molecule. This establishes chemical identity, not binding.

### 3.2 Direct coordinate evidence for binding

I downloaded the RCSB biological assemblies and retained seven entries whose assembly metadata explicitly describes a canonical tetramer with four protein interfaces: 3TCT (WT), 4HIS (V122I), 6E6Z (WT), 6E72 (V30M), 6E74 (L55P), 6E77 (D38A), and 6FFT (S52P). Their resolutions are 1.2–2.0 Å (`struct_table.py`, `assembly_summary.py`). The other three entries were not pooled into the core burial statistic: 8YQD is annotated as dimeric, and 9S94/9S95 have only two assembly interfaces. Their coordinates still contain 3MI, but their assembly geometry is not directly comparable to the canonical tetramer; in the downloaded assemblies their mean ligand burial was only 47–55%, versus 92.5–98.1% in the core set.

Across the seven core structures:

* each ligand contacted 13–19 protein residues within 4 Å, and the contacts came from two protein chains (`struct_contacts_protein.py`, log [`struct_contacts_protein.txt`](/app/analysis/logs/struct_contacts_protein.txt));
* the 3TCT pocket contacts include residues L17, K15, T106, A108, L110, S117, T118, and T119 from opposing chains;
* heavy-atom ligand SASA was 92.5–98.1% buried relative to the isolated ligand (`struct_sasa.py`, log [`struct_sasa.txt`](/app/analysis/logs/struct_sasa.txt));
* the ligand pose RMSD to 3TCT was 0.08–0.75 Å across the other six core structures (`ligand_rmsd.py`, log [`ligand_rmsd.txt`](/app/analysis/logs/ligand_rmsd.txt));
* ligand mean B factors were lower than the corresponding protein mean in all seven core structures, with ligand/protein ratios of 0.750–0.992 (`struct_bfactor.py`, `merge_struct_tables.py`).

The repeated pose, two-chain contacts, and burial make a peripheral-artifact explanation less likely: the ligand is repeatedly placed in the same buried pocket across variants and crystal entries. Partial occupancy remains an important caveat. This is direct structural evidence of physical engagement.

There are important limits to that statement. The mean ligand occupancy in the core structures was only 0.25–0.575, so the crystals do not establish full stoichiometric occupancy. Direct protein–ligand polar contacts under 3.5 Å were sparse; 3TCT had no direct protein polar contact under that cutoff, while some other entries showed a carboxylate–Lys15 contact and several had water-mediated contacts. The structures also do not measure affinity, residence time, or the rate of tetramer dissociation.

### 3.3 Does the ligand engage the disease-relevant quaternary state?

The RCSB assembly metadata labels 1F41 and all seven core tafamidis entries as tetrameric, with four protein interfaces. The apo 1F41 assembly has 192 interface residues and 3TCT has 188; my residue-contact calculation found 197 inter-chain contacts in 1F41 and 200 in 3TCT (`interface_metrics.py`, log [`interface_metrics.txt`](/app/analysis/logs/interface_metrics.txt)). Monomer Cα RMSDs between the apo structure and the tafamidis structures were 0.23–1.12 Å (`struct_align.py`, log [`struct_align.txt`](/app/analysis/logs/struct_align.txt)). Thus the ligand is observed in a pre-existing tetrameric assembly without a large static rearrangement.

That observation is compatible with stabilization, but it is not the same as demonstrating stabilization. A static structure can show that a ligand fits a tetramer; it cannot show that the ligand increases the tetramer lifetime, reduces dissociation, or prevents fibril formation. The HDX result in Section 2.6 supplies independent dynamic evidence for the stabilizer class, but not for tafamidis itself. The most defensible chain is therefore:

**tafamidis identity → repeated ligand pose in the TTR tetramer pocket → plausible bridging of the two-monomer interface → independent HDX evidence that other kinetic stabilizers reduce TTR exchange.**

The last step is a mechanistic convergence, not a direct tafamidis perturbation.

### 3.4 Evidence against or missing for tafamidis stabilization

The following observations are missing from the public raw data I analyzed:

* a tafamidis-specific HDX, native-MS, SEC-MALS, or tetramer-dissociation experiment with matched WT and pathogenic TTR;
* a tafamidis concentration–response for tetramer lifetime or fibril formation;
* a cellular rescue experiment in which tafamidis reverses a measured TTR-fibril phenotype;
* a direct measurement of tafamidis occupancy in solution rather than crystallographic occupancy.

The partial ligand occupancy, sparse direct polar contacts, and the three non-canonical assembly entries are reasons not to overstate the structural evidence. They do not negate the repeated buried pose, but they lower the strength of the inference from “bound structure” to “kinetic stabilizer.”

## 4. Overall evidence grades

| Link | Best evidence obtained | Strength | Remaining uncertainty |
|---|---|---|---|
| Pathogenic TTR variants → disease protein | 113 high-confidence ClinVar P/LP changes; gnomAD depletion; buried-position enrichment; multiple variant structures | Strong human-genetic and structural convergence | ClinVar is a curated assertion source; no individual-level longitudinal penetrance analysis |
| TTR → myocardial amyloid | PXD058715 TTR quantity 14.4-fold higher in ATTR than AL cardiac tissue; PXD027747 human-TTR seeding in mice | Direct tissue measurement plus controlled in vivo perturbation | No healthy cardiac comparator in PXD058715; mouse sample size is small |
| WT ageing → tetramer dissociation → deposition | WT TTR fibrils perturb human cardiac cells; WT TTR is present in the tissue proteome | Moderate/indirect | No age-stratified human tetramer/monomer and deposition series |
| TTR tetramer dissociation → amyloid | HDX shows mutation-associated exposure and stabilizer-class protection | Moderate dynamic evidence | Peptide observations are not independent biological replicates; no tafamidis HDX |
| Tafamidis → TTR binding | Seven canonical tetrameric structures with 3MI/tafamidis, repeated pose, two-chain contacts, 92.5–98.1% burial | Strong direct structural measurement | Partial crystallographic occupancy; no solution affinity |
| Tafamidis → tetramer stabilization | Structural pocket geometry plus HDX protection by tolcapone/M-23 | Moderate mechanistic inference | No tafamidis-specific kinetic or rescue experiment in the analyzed raw data |

**Final assessment.** The evidence strongly supports TTR as the causal disease protein in ATTR at the level of human genetics, cardiac tissue composition, and controlled fibril perturbation. It is not sufficient to claim that the complete ageing-to-dissociation-to-deposition chain was directly observed. Tafamidis is directly observed in the TTR tetramer pocket across multiple structures, which is stronger than a docking prediction or a database assertion. Its stabilization of the disease-relevant quaternary state remains a well-supported mechanistic inference, but the decisive tafamidis-specific perturbation is the observation still missing from this analysis.

## 5. Reproducibility pointers

The principal commands were:

```text
python /app/analysis/clinvar_fetch.py
python /app/analysis/clinvar_ttr.py
python /app/analysis/gnomad_variants.py
python /app/analysis/gnomad_constraint.py
python /app/analysis/integrate_variants.py
python /app/analysis/struct_variant_metrics.py
python /app/analysis/struct_variant_compare_apo.py
python /app/analysis/analyze_pride_ttr.py
python /app/analysis/parse_mzid_ttr.py
python /app/analysis/parse_mztab_ttr.py
python /app/analysis/deseq_gse294021_contrasts.py
python /app/analysis/analyze_gse175917.py
python /app/analysis/hdx_compare.py
python /app/analysis/struct_contacts_protein.py
python /app/analysis/struct_sasa.py
python /app/analysis/ligand_rmsd.py
python /app/analysis/assembly_summary.py
```

Figures generated from the saved tables are [`fig_ttr_tissue.png`](/app/analysis/figures/fig_ttr_tissue.png), [`fig_variant_burial.png`](/app/analysis/figures/fig_variant_burial.png), [`fig_tafamidis_structures.png`](/app/analysis/figures/fig_tafamidis_structures.png), [`fig_gse294021_de.png`](/app/analysis/figures/fig_gse294021_de.png), and [`fig_hdx_ligand.png`](/app/analysis/figures/fig_hdx_ligand.png).
