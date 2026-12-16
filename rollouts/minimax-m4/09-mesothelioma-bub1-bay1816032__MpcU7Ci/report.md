# BUB1 in malignant pleural mesothelioma and BAY-1816032 engagement

## Executive conclusion

The public evidence supports two narrower claims, but not the complete therapeutic chain as a single established fact.

1. **BUB1 is a dependency in MPM cancer-cell models.** DepMap 21Q4 CRISPR Chronos scores are strongly negative in the 16 MPM models with scores (15/16 below -0.5; BUB1 ranks in the 5.1–10.5th percentile of 17,386 genes). A three-line, two-replicate-per-condition BUB1-knockout RNA-seq experiment also shows the expected loss of BUB1 transcript and coordinated reductions in a pre-specified spindle-assembly-checkpoint (SAC) gene set. These are perturbation/dependency data, not merely expression correlations.

2. **The same data do not establish selective dependency over normal mesothelial cells.** The 16 MPM DepMap models are not more dependent than the other 1,038 cancer models (mean Chronos -0.841 versus -0.815; difference -0.026; Welch p=0.597). DepMap contains no normal mesothelial model. Normal mesothelial reference RNA is clearly detectable in the raw Agilent data, and two independent normal/reactive-mesothelial datasets do not show a consistent BUB1 increase in MPM. The public GEO series contains no normal-mesothelial BUB1 perturbation, no raw guide-count screen for the MPM-versus-normal comparison, and no normal-cell rescue or SAC localization experiment. Therefore “selective MPM dependency” remains unproven from the raw public data.

3. **BUB1 is linked to SAC biology and copy-number instability, but the link is not causal in the available MPM data.** BUB1 knockout lowers the pre-specified SAC and chromosome-segregation signatures in all three MPM lines, with the largest effect in H2052 and a small effect in H28. In 87 TCGA-MESO tumors, BUB1 expression correlates with several copy-number-instability metrics, but the association is not stable across the two segment files for most cases; the principal weighted metric is no longer significant after adjustment for a proliferation score. This is convergent association and transcriptomic evidence, not a direct demonstration that BUB1 causes aneuploidy in MPM.

4. **BAY-1816032 binds the human BUB1 kinase domain directly.** PDB 6F7B is a 2.0 Å X-ray structure of human BUB1 (UniProt O43683) bound to ligand CVQ. The CVQ chemical component has the same formula, canonical SMILES, and InChIKey as PubChem CID 118958833 (BAY-1816032). The ligand is noncovalently placed in the nucleotide-binding pocket; alignment to three ADP-bound human BUB1 structures puts CVQ in the same pocket. This is direct structural evidence, not docking.

5. **The public compound data support interpretable BUB1 inhibition, but not MPM-specific target engagement.** An SGC chemical-probe report contains embedded DiscoverX competition-binding curves and tables (BUB1 Kd 3.3 nM in the Kd matrix; 3.9 and 2.7 nM in two curve panels), concentration-response curves for BUB1 kinase and ePCA assays, an ATP/preincubation dependence, a HeLa phospho-H2A readout, and a negative-control compound. These are near-raw measurements, not instrument-level raw files, and the cellular target-engagement experiment is in HeLa rather than MPM. I found no MPM BAY-1816032 dose-response, phospho-H2A, CETSA, kinobead, or rescue dataset in the GEO/BioStudies searches; the search log is [search_log.txt](/app/analysis/search_log.txt).

**Overall:** BUB1 is a plausible, experimentally supported MPM dependency; BAY-1816032 is a directly bound and biochemically interpretable human BUB1 inhibitor. The full claim of a selective MPM-versus-normal dependency mechanistically driven by SAC/aneuploidy and engaged by BAY-1816032 in MPM is **not closed by the public raw data**.

BAY-1816032 is a **preclinical research compound**. This report makes no clinical-use, human-exposure, or therapeutic-efficacy claim.

## Evidence rules and provenance

I used raw or near-raw public measurements and structural/chemical records. I did not use the backing publication’s abstract, DOI, or text claims to infer a result. The GEO series was used for its count files and sample metadata, not for a literature conclusion. I did not use PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/activity endpoints, BindingDB, Wikipedia, or a chat assistant.

PubChem assay-summary records were inspected for provenance, but their AID metadata identifies ChEMBL as the source. I excluded those records from inferential evidence rather than treating PubChem as a proxy for a prohibited ChEMBL activity query. PubChem was used only for compound identity and the raw SDF. The SGC report was treated as a data container: I extracted its numerical tables and embedded curves, but did not use its narrative conclusions.

The source URLs, local files, and provenance notes are in [source_manifest.tsv](/app/analysis/source_manifest.tsv). The local file hashes are in [file_manifest.tsv](/app/analysis/file_manifest.tsv).

## Data and processing

| Source | What was analyzed | Processing and controls |
|---|---|---|
| GSE292620 | Three MPM lines (H2052, H2452, H28), two BUB1-KO and two Renilla-control RNA-seq libraries per line | Raw featureCounts gene counts; GENCODE v39 gene-name mapping; log2(CPM+1); cell-line-blocked linear models; Renilla controls; BUB1, SAC, chromosome-segregation, proliferation, and CDKN1A readouts |
| GSE34499 | 20 MPM cell lines co-hybridized with a normal mesothelial reference on two-color Agilent arrays | Raw feature-extraction files parsed from the `FEATURES` rows; Cy5 MPM and Cy3 normal channels; log2(MPM/normal) calculated from processed signals; agreement with the Agilent log10 ratio checked |
| GSE29370 | 19 MPM cultures and 3 normal/reactive mesothelial cultures | Affymetrix series matrix; BUB1 probes mapped from the GEO platform annotation; normal group kept separate from MPM |
| GSE195568 | MPM and Met5A RNA-seq count matrix | Control columns only for the expression comparison; two Met5A control libraries and 13 MPM control libraries; count totals were approximately 20 million per library |
| GSE2549, GSE12345, GSE42977 | MPM tumor and normal pleura tissue expression | Probe-level BUB1 values, with probe heterogeneity retained rather than silently collapsing probes |
| DepMap Public 21Q4 via the CanDI Dataverse mirror | CRISPR Chronos gene effects and model metadata | MPM defined by `Subtype=Mesothelioma`; 16 scored MPM models; rank of BUB1 among 17,386 genes; comparison with 1,038 non-MPM cancer models |
| GDC TCGA-MESO | 87 STAR RNA-seq cases and 173 masked copy-number segment files | BUB1 log2(TPM+1); autosomal segment-length-weighted absolute segment mean, altered-genome fraction, and altered-segment count; two segment files per case treated as technical files and tested separately |
| PDB 6F7B and RCSB chemical component CVQ | Human BUB1 kinase domain/BAY-1816032 co-crystal | Coordinate parsing, ligand identity, contacts, occupancy/B factors, validation metadata, and alignment to ADP-bound BUB1 structures |
| SGC BAY-1816032 workshop PDF | Embedded DiscoverX tables/curves, kinase/ePCA curves, HeLa phospho-H2A values, and negative-control data | Text extraction plus manual transcription of embedded figure labels into [sgc_bay_measurements.csv](/app/analysis/sgc_bay_measurements.csv); ratios below are my calculations |
| UniProt O43683 | Human BUB1 sequence | Used to verify the PDB construct and residue mapping |

The main scripts are listed in [analysis/README.md](/app/analysis/README.md). No docking, molecular dynamics, or machine-learning prediction was used for the binding claim.

## Link 1: disease to BUB1

### 1.1 Expression association is real in some tissue datasets, but not consistent across models

The strongest positive tissue result is GSE42977. The BUB1 Illumina probe ILMN_10590 is higher in 39 MPM tumors than in 7 normal pleura samples: mean 4.264 versus 1.219 processed signal units, difference 3.045, Welch p=6.1e-10, Mann–Whitney p=7.5e-8. GSE12345 also shows a large difference for the principal Affymetrix probe 209642_at (9 tumors versus 4 normal pleura: 6.514 versus 2.888, difference 3.625, Welch p=3.0e-4). These are association results, and normal pleura is a tissue mixture rather than purified mesothelial cells.

The direction is not universal. In GSE2549, the principal probe is higher in 40 tumors than in 5 normal pleura samples (5.977 versus 4.525 log2 intensity, difference 1.451, Welch p=0.030), but the other BUB1 probes are lower and the five-probe mean is lower in tumors (difference -0.652, Welch p=0.011). In GSE29370, the principal probe is not higher in 19 MPM cultures than in 3 normal/reactive mesothelial cultures (7.850 versus 8.483, difference -0.633, Welch p=0.461); the five-probe mean is also not elevated. In GSE195568, two Met5A control libraries have a higher mean BUB1 count than 13 MPM controls (2,596 versus 1,549; log2 ratio -0.744), although the normal sample size is too small for a strong inference.

The raw GSE34499 two-color data provide a useful paired view. For the BUB1 probe A_23_P124417, the mean MPM-versus-reference ratio is 0.762 log2 units (approximately 1.70-fold), with 17/20 ratios positive; a one-sample t test against zero gives p=1.25e-4 and a Wilcoxon test gives p=3.22e-4. Fifteen of the 20 arrays have a positive ratio with the array-level Agilent p value below 0.05. However, every array uses the same normal mesothelial reference, so this is not a set of independent normal-cell measurements. The normal reference BUB1 signal is readily detectable (mean processed signal 1,941; range 1,145–3,180), which argues against a simple “BUB1 absent from normal cells” explanation.

The consolidated calculations are in [disease_expression_summary.csv](/app/analysis/disease_expression_summary.csv), with the raw probe-level result in [gse34499_bub1_probe.csv](/app/analysis/gse34499_bub1_probe.csv). The expression evidence therefore supports **context-dependent disease association**, not a universal MPM-specific expression marker.

### 1.2 Dependency is strong in MPM cancer models, but not selective across cancer lineages

The DepMap 21Q4 Chronos analysis is the cleanest independent dependency result I could obtain from public data. The 16 MPM models with gene-effect scores have mean BUB1 Chronos -0.841 (median -0.910); 15/16 are below -0.5. Within each model, BUB1 ranks between 885 and 1,826 of 17,386 genes, corresponding to the 5.1–10.5th percentile (median 6.25th percentile). The per-model ranks are in [depmap_bub1_rank.csv](/app/analysis/depmap_bub1_rank.csv), and the merged scores are in [candi_depmap_bub1_merged.csv](/app/analysis/candi_depmap_bub1_merged.csv).

The comparison with other cancer models is the key negative result. The 1,038 non-MPM models have mean BUB1 Chronos -0.815 (median -0.807), and the MPM-minus-non-MPM difference is only -0.026 (Welch p=0.597; Mann–Whitney p=0.453). The median BUB1 percentile is 6.25 in MPM versus 6.78 in non-MPM models. Thus BUB1 is a strong dependency in MPM, but the public cancer-cell-line data do not show that it is unusually selective for MPM among cancer lineages.

There are no normal mesothelial models in this DepMap release. The release contains two “Non-Cancerous” models and one fibroblast model, but those are not mesothelial and are too few to serve as a normal comparator. A normal-cell selectivity claim cannot be made from this dataset.

### 1.3 BUB1 perturbation in MPM produces a SAC/mitotic transcriptional response

GSE292620 contains 12 RNA-seq libraries: H2052, H2452, and H28, each with two BUB1-KO and two Renilla-control libraries. The sample sheet is [gse292620_sample_sheet.csv](/app/analysis/gse292620_sample_sheet.csv). I used the count files directly and did not use any article text.

The perturbation itself is visible in the counts. The BUB1 log2 fold change (KO minus Renilla, mean log2 CPM) is -2.357 in H2052, -0.789 in H2452, and -0.907 in H28. A cell-line-blocked OLS model across all 12 libraries estimates a BUB1 effect of -1.351 log2 CPM (SE 0.256, p=7.44e-4, Benjamini–Hochberg q=0.0112 across the pre-specified key genes). The complete key-gene table is [gse292620_ols_gene_effects.csv](/app/analysis/gse292620_ols_gene_effects.csv). These p values are exploratory: the design has two libraries per condition per line, and I did not fit a genome-wide differential-expression model.

To avoid making the result depend on the target gene itself, I excluded BUB1 from the SAC and chromosome-segregation scores. The pre-specified core SAC set (23 genes) changes by -0.535 log2 CPM in the blocked model (p=0.0181); the chromosome-segregation set (30 genes) changes by -0.528 (p=0.0130); and a proliferation set (9 genes) changes by -0.703 (p=0.0086). The per-line values are -1.245, -0.260, and -0.099 for the core SAC set in H2052, H2452, and H28, respectively. CDKN1A, a p21 cell-cycle/senescence readout, increases by 1.339 log2 CPM (p=0.0050, q=0.0171). The set-score output is [gse292620_ols_set_effects.csv](/app/analysis/gse292620_ols_set_effects.csv), and the visual summary is [bub1_ko_sets.png](/app/analysis/figures/bub1_ko_sets.png).

This is a controlled perturbation result with a clear direction, but it is still transcriptomic. It does not measure MAD1/MAD2/SGO1 localization, kinetochore occupancy, H2A phosphorylation, chromosome missegregation, micronuclei, or DNA-content aneuploidy in MPM. The GEO data also do not include a normal-mesothelial BUB1 knockout, a drug-resistant or guide-resistant rescue, or raw guide counts for the original comparative screen. The strongest defensible statement is that the labeled BUB1 perturbation is associated with a mitotic/SAC transcriptional response under the experiment's controls; without rescue or a direct phenotype, it is not a definitive causal mechanism.

### 1.4 TCGA copy-number instability is convergent but confounded

For 87 TCGA-MESO cases, I calculated BUB1 log2(TPM+1) from GDC STAR files and autosomal copy-number metrics from the masked segment files. Using the case-averaged metrics, BUB1 correlates with the length-weighted absolute segment mean (Pearson r=0.346, p=0.0010; Spearman rho=0.314, p=0.0031), the fraction of the genome with absolute segment mean at least 0.2 (r=0.276, p=0.0098), and the number of altered segments (rho=0.493, p=1.24e-6). The case-level table is [tcga_meso_bub1_aneuploidy.csv](/app/analysis/tcga_meso_bub1_aneuploidy.csv).

The result is not robust to the segment-file replicate. For the weighted absolute segment mean, one file set gives r=0.283 (p=0.0078) and the other gives r=0.017 (p=0.876). The same pattern occurs for the altered-genome fraction (r=0.296 versus 0.011) and the altered-segment count (r=0.382 versus 0.165). The replicate sensitivity is recorded in [tcga_cin_summary.csv](/app/analysis/tcga_cin_summary.csv).

More importantly, BUB1 is a proliferation-associated transcript in these tumors. Its correlation with a seven-gene proliferation score is r=0.952 (p=2.1e-45). After residualizing both BUB1 and the copy-number metric on that proliferation score, the BUB1–weighted-absolute-segment association is r=0.135 (p=0.211); the adjusted regression p value is 0.214. The partial-correlation output is produced by [tcga_partial.py](/app/analysis/tcga_partial.py). Thus the TCGA result is a useful convergence signal, but it does not establish that BUB1 causes aneuploidy independently of proliferation.

### 1.5 Disease-target verdict

| Sub-claim | Best public evidence | Strength | What is missing |
|---|---|---|---|
| BUB1 is elevated in MPM tissue | GSE42977 and GSE12345 tissue comparisons | Association; reproducible in two tissue datasets | Purified normal mesothelial cells, matched tumor/normal pairs, and protein-level confirmation |
| BUB1 is required for MPM cancer-cell fitness | DepMap 21Q4 Chronos in 16 MPM models | Perturbation/dependency, strong for cancer cells | Raw guide counts, matched normal mesothelial screen, and rescue |
| BUB1 is selective for MPM over normal mesothelium | No direct public raw comparison | Not established | Same-library CRISPR screen in MPM and normal mesothelial cells with non-targeting/core-essential controls |
| BUB1 loss affects SAC/aneuploidy in MPM | GSE292620 transcriptomic response and TCGA CIN association | Controlled transcriptomic perturbation plus association | Direct SAC localization, H2A phosphorylation, chromosome missegregation, micronucleus, and DNA-content measurements in MPM and normal cells |

The disease-target link is therefore **partially supported**: MPM dependency is strong, but selectivity over normal mesothelial cells and a causal SAC/aneuploidy mechanism are not established by the public raw data.

## Link 2: BUB1 to BAY-1816032

### 2.1 Chemical identity is independently matched

PubChem CID 118958833 identifies BAY-1816032 as C27H24F2N6O4, molecular weight 534.5, with InChIKey QVOGVAVHOLLLAZ-UHFFFAOYSA-N. The RCSB chemical component CVQ in PDB 6F7B has the same formula, the same canonical SMILES after RDKit standardization, and the same InChIKey. The comparison is in [ligand_identity_comparison.json](/app/analysis/ligand_identity_comparison.json); the PubChem SDF is [pubchem_118958833.sdf](/app/analysis/pubchem_118958833.sdf), and the RCSB ideal ligand SDF is [CVQ_ideal.sdf](/app/analysis/CVQ_ideal.sdf).

This is an identity cross-check between a public chemical record and the ligand actually modeled in the structure. It prevents a PDB ligand-code mismatch from being mistaken for target engagement.

### 2.2 Direct structural binding to human BUB1

PDB 6F7B is an X-ray structure at 2.0 Å. The RCSB polymer entity maps chain A to human BUB1 (UniProt O43683), with a 361-residue construct covering the kinase domain. The refinement metadata report Rwork=0.1983, Rfree=0.2537, 99.92% completeness, and a clashscore of 1.57. The CVQ ligand has 39 heavy atoms, occupancy 1.0, and mean ligand B factor 27.2 (range 20.9–42.2). The structure-factor file was downloaded as [6F7B-sf.cif](/app/analysis/6F7B-sf.cif), but I did not independently re-refine the model.

The ligand is noncovalent. The `_struct_conn` records contain peptide bonds and Mg coordination, but no CVQ–protein covalent bond. My coordinate analysis finds 52 protein–ligand atom contacts within 4 Å involving 20 residues. The shortest contacts are:

- CVQ O27 to MET850 backbone O: 2.545 Å.
- CVQ N33 to TYR869 backbone N: 2.939 Å.
- CVQ N1 to LYS821 NZ: 3.099 Å.
- CVQ F28 to ASP946 backbone N: 3.219 Å.

These are short contacts compatible with polar interactions, but the deposited model has no ligand hydrogens, so I do not promote them to definitive hydrogen-bond assignments. The RCSB software annotation lists 14 residues in the CVQ binding site. The complete contact table is [pdb6f7b_contacts_4A.csv](/app/analysis/pdb6f7b_contacts_4A.csv), and the ligand B-factor summary is [pdb6f7b_ligand_bfactors.json](/app/analysis/pdb6f7b_ligand_bfactors.json).

As a structural control, I aligned 6F7B to three ADP-bound human BUB1 structures (4QPM, 4R8Q, and 5DMZ). The common kinase-domain Cα RMSDs are 1.243, 1.156, and 1.197 Å, respectively. After alignment, the CVQ centroid is 5.317, 5.468, and 5.742 Å from the corresponding ADP centroid; the minimum CVQ–ADP atom distances are 0.403, 0.380, and 0.487 Å, and 15, 15, and 16 CVQ atoms lie within 2 Å of an ADP atom. The alignment results are in [bub1_control_alignment.csv](/app/analysis/bub1_control_alignment.csv). This is independent structural convergence that CVQ occupies the nucleotide-binding pocket. It is not a docking prediction.

### 2.3 Orthogonal binding and inhibition measurements

The SGC report contains near-raw assay tables and embedded curves. I transcribed the numeric labels into [sgc_bay_measurements.csv](/app/analysis/sgc_bay_measurements.csv). The most relevant measurements are:

| Assay/readout | Condition | Reported value | Interpretation and limitation |
|---|---|---:|---|
| DiscoverX competition binding | BUB1, Kd matrix | 3.3 nM | Report-level competition-binding measurement; the PDF uses an internal compound code |
| DiscoverX competition binding | BUB1, two curve panels | 3.9 and 2.7 nM | Two report curve fits; x-marked points were explicitly not used for Kd determination |
| DiscoverX competition binding | LOK, two curve panels / Kd matrix | 56, 58, and 57 nM | Closest kinase off-target in the report |
| DiscoverX screening table | BUB1, 100 nM and 1,000 nM | 0.45% and 0.05% control | Strong displacement of the probe; the same table shows approximately 89–94% control for two comparator columns |
| BUB1 kinase curve | 10 µM ATP | IC50 5.7 nM | Embedded concentration-response curve label |
| BUB1 kinase curve | 2 mM ATP | IC50 4.3 nM | Embedded curve label; the report marks the no-preincubation condition separately |
| BUB1 kinase curve | 2 mM ATP, no preincubation | IC50 1.1 µM | The asterisk in the figure denotes no preincubation |
| BUB1 biochemical summary | Low ATP / 2 mM ATP, no preincubation | 6.5 nM / 1,900 nM | My calculated ATP-condition ratio is 292-fold |
| ePCA | Equilibrium binding competition | 1.0 nM summary; 0.5 nM curve label | Orthogonal binding format |
| kPCA | Kinetic binding | Kon 4.1e5 M^-1 s^-1; Koff 2.2e-4 s^-1; Kd 1.3 nM kinetic and 0.53 nM equilibrium | Supports slow-binding behavior; values are report labels, not a refit |
| HeLa phospho-H2A | Formation / abrogation | 43 / 29 nM | Direct substrate-phosphorylation readout, but not MPM |
| BAY-283 negative control | Low ATP / 2 mM ATP | 1,710 nM / >20,000 nM | My low-ATP ratio to BAY-1816032 is 263-fold; same report, not an independent laboratory |

The embedded DiscoverX pages use internal MC codes (the active BUB1 column is MC1464074); the PDF does not expose a machine-readable code-to-name mapping. I therefore treat those values as report-level measurements for the BAY-1816032 probe report, not as independently resolved compound identifiers. The SGC report’s page 19 and page 23 curve images are [page19_1_Image151.png](/app/analysis/sgc_pdf_images/page19_1_Image151.png) and [page23_1_Image176.png](/app/analysis/sgc_pdf_images/page23_1_Image176.png). The transcribed page-22 BUB1 row, including the two comparator columns, is [sgc_page22_bub1_row.csv](/app/analysis/sgc_page22_bub1_row.csv). The page 22 screening table is [page22_1_Image172.png](/app/analysis/sgc_pdf_images/page22_1_Image172.png), and the page 23 Kd matrix is [page23_3_Image178.png](/app/analysis/sgc_pdf_images/page23_3_Image178.png). I did not claim to have refit the rasterized curves; I report their embedded numerical labels and use the table values as near-raw measurements.

The ATP/preincubation pattern is interpretable. Without preincubation, the high-ATP condition is approximately 193-fold weaker than the 10 µM ATP curve (1.1 µM versus 5.7 nM), while the report’s preincubated 2 mM ATP curve is 4.3 nM. This is consistent with time-dependent/slow binding, but it is not by itself a proof of a particular kinetic mechanism. The report also gives a 76-minute kPCA residence time and an 87-minute summary residence time; I retain both as reported rather than reconciling them.

The report also contains a 43-tumor-cell-line proliferation panel (median IC50 1.4 µM, range 0.47–5.8 µM), but its listed lines are breast, bladder, cervix, colon, lymphoma, melanoma, gastric, brain, NSCLC, ovary, pancreas, prostate, skin, and mouse melanoma; no MPM line is listed. The selectivity panel is broad but not absolute. The report’s Kd matrix gives BUB1 3.3 nM, LOK 57 nM, DMPK2 850 nM, and DDR1 2,300 nM. My ratios are 17.3-fold, 257.6-fold, and 697-fold for LOK, DMPK2, and DDR1 relative to BUB1. The report also describes a 403-kinase screen and a separate 89-target safety screen, but those are summary panels rather than raw per-kinase measurements in the PDF.

### 2.4 Target-drug verdict

| Sub-claim | Best public evidence | Strength | What is missing |
|---|---|---|---|
| BAY-1816032 binds human BUB1 kinase directly | PDB 6F7B coordinates and exact CVQ/PubChem identity match | Direct structural measurement | An independent repeat structure or competition structure in the same construct |
| The binding is in the ATP pocket | Alignment to ADP-bound BUB1 structures | Structural convergence | A matched apo/ADP competition experiment in the same crystal form |
| The compound inhibits BUB1 catalytic activity | SGC kinase/ePCA curves, ATP dependence, HeLa phospho-H2A, BAY-283 control | Perturbation with controls; near-raw curves/tables | Raw instrument files, independent replicate-level data, and MPM cells |
| BAY-1816032 engages BUB1 in MPM | No MPM-specific public target-engagement dataset found | Not established | MPM and normal-mesothelial dose-response, phospho-H2A/CETSA/kinobead, rescue, and aneuploidy measurements |

The target-drug link is **strong for direct human BUB1 binding and moderate-to-strong for interpretable inhibition in non-MPM systems**. It is not evidence of MPM-specific engagement.

## Integrated claim ledger

| Link | What the data support | Evidence level | Main limitation |
|---|---|---|---|
| MPM → BUB1 expression | BUB1 is elevated in several tumor-tissue datasets | Association | Not consistent in all cell-line/normal datasets; normal pleura is not purified mesothelium |
| MPM → BUB1 dependency | BUB1 is strongly negative in DepMap MPM models and depleted after BUB1 KO | Perturbation/dependency with controls | No normal mesothelial comparator; no raw comparative guide counts |
| BUB1 → SAC/aneuploidy | KO changes SAC/mitotic transcripts; TCGA BUB1 correlates with CIN metrics | Controlled transcriptomic perturbation and association | No direct MPM SAC localization or aneuploidy phenotype; TCGA association is proliferation-confounded and replicate-sensitive |
| BUB1 → BAY-1816032 binding | PDB co-crystal, exact ligand identity, ADP-pocket alignment, DiscoverX Kd curves | Direct measurement plus independent convergence | One structure and near-raw report curves rather than raw instrument files |
| BAY-1816032 → BUB1 inhibition | Kinase/ePCA curves, ATP/preincubation dependence, HeLa phospho-H2A, negative control | Perturbation with controls | No MPM target engagement; cellular data are HeLa and the report is a single source |

## What would close the remaining gaps

For the disease-target link, the decisive missing experiment is a matched, same-library CRISPR screen in multiple MPM and normal mesothelial cultures, with raw guide counts, non-targeting controls, core-essential controls, and a pre-specified selective-depletion analysis. It should be followed by guide-level validation, a guide-resistant BUB1 rescue, and direct SAC measurements in both backgrounds: MAD1/MAD2/SGO1 kinetochore localization, H2A-T120 phosphorylation, chromosome missegregation, micronuclei, and DNA-content/aneuploidy. A kinase-dead versus scaffold-preserving rescue would be needed to separate catalytic and scaffolding functions.

For the target-drug link in MPM, the missing observations are BAY-1816032 dose-response curves in MPM and normal mesothelial cells, direct target engagement (phospho-H2A, CETSA, kinobead, or an equivalent assay), a BUB1 rescue or drug-resistant mutant control, and aneuploidy/SAC phenotypes. The same experiment should include a non-MPM reference line and a matched negative-control compound. Those data would connect the strong human BUB1 binding evidence to the MPM disease context.

## Reproducibility map

The key calculations can be rerun with:

- `python /app/analysis/parse_gse34499.py` → [gse34499_bub1_probe.csv](/app/analysis/gse34499_bub1_probe.csv)
- `python /app/analysis/parse_gse29370.py` → [gse29370_bub1.csv](/app/analysis/gse29370_bub1.csv)
- `python /app/analysis/parse_gse195568_v2.py` → [gse195568_bub1_summary.csv](/app/analysis/gse195568_bub1_summary.csv)
- `python /app/analysis/parse_gse2549.py`, `parse_gse12345.py`, `parse_gse42977.py` → tissue expression outputs
- `python /app/analysis/parse_gse292620.py`, `analyze_bub1_ko.py`, `model_bub1_ko.py` → KO counts, gene effects, and blocked models
- `python /app/analysis/analyze_candi_depmap.py`, `depmap_bub1_rank.py` → DepMap dependency and rank outputs
- `python /app/analysis/download_gdc_meso.py`, `analyze_tcga_meso.py`, `tcga_partial.py`, `make_cin_summary.py` → TCGA expression/CIN outputs
- `python /app/analysis/analyze_pdb6f7b.py`, `pdb_contacts.py`, `align_bub1_controls.py`, `compare_ligands.py` → structural and chemical identity outputs
- `python /app/analysis/extract_sgc_pdf.py` → SGC text/images; the transcribed values are in [sgc_bay_measurements.csv](/app/analysis/sgc_bay_measurements.csv)

The most useful visual summaries are [depmap_bub1.png](/app/analysis/figures/depmap_bub1.png), [bub1_ko_sets.png](/app/analysis/figures/bub1_ko_sets.png), and [tcga_bub1_cin.png](/app/analysis/figures/tcga_bub1_cin.png).
