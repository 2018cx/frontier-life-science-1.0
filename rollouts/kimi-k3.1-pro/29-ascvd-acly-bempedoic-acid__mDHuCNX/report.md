# ACLY, atherosclerotic cardiovascular disease, and bempedoic acid

**Analysis date:** 17 December 2026  
**Scope:** independent analyses of public raw or near-raw data, deliberately separated into two links.

## Bottom line and evidence grades

| Link | Result from the data examined | Grade reached |
|---|---|---|
| **ACLY -> LDL metabolism / ASCVD** | ACLY RNA is clearly present in liver and artery. One paired plaque study shows a small, statistically robust increase relative to adjacent intact artery, but an independent unpaired artery study does not replicate it. My common-variant tests do not connect LDL or CAD to ACLY; rare-variant calls are sparse, nominal, and do not establish a drug-mimicking direction. | **Expression association only. Human genetic causality and a causal LDL -> ASCVD chain are not supported here.** |
| **Bempedoic acid -> ACLY engagement** | The parent compound and a defined bempedoic-acid-CoA species have unambiguous public chemical identities. Human ACLY experimentally binds CoA/substrates in the relevant enzyme region. These independent observations make CoA-conjugate engagement chemically and structurally plausible, but are not a measurement of bempedoic acid or its CoA conjugate engaging ACLY. | **Independent chemical/architecture convergence: a prediction, not direct binding.** No raw record or executed test measured parent-versus-metabolite affinity, occupancy or a bound structure. Tissue-selective activation is compatible with RNA and subcellular data, not demonstrated by it. |

These are evidence boundaries, not a claim that ACLY is biologically irrelevant or that bempedoic acid cannot engage ACLY. The decisive observations are missing.

## Data, definitions and reproducibility

I used EBI summary-statistic files (GWAS Catalog only to locate downloads), GTEx v10 expression and v8/v10/v11 significant-eQTL summaries, two GEO normalized expression matrices plus GPL annotation, the public AZ PheWAS 500k-WGS v2 gene-collapse API, PubChem compound CIDs/SDF, UniProt full records, Ensembl GRCh37 coordinates and raw RCSB mmCIF/nonpolymer records. The excluded answer sources were not used for target or mechanism conclusions; no target/activity query was made.

The gene is **ACLY ENSG00000131473**, chr17:41,866,917-41,930,542 on GRCh38 (1-based, GTEx v39); v26 annotation begins at 41,866,908. GRCh38 LDL windows below use exactly +/-1 Mb. I independently checked Ensembl's GRCh37 coordinates rather than mixing builds. Raw input files, JSON responses and scripts are in `/app/analysis/data/` and `/app/analysis/scripts/`; standard outputs and tables are in `/app/analysis/logs/` and `/app/analysis/tables/`. `/app/analysis/README.md` gives the run commands and source map.

### Source URLs

All are file/metadata endpoints, not literature or target-activity resources (retrieved 17 December 2026):

- LDL: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90498001-GCST90499000/GCST90498358/harmonised/GCST90498358.h.tsv.gz`; CAD and its readme: `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005195/CAD_UKBIOBANK.gz` and `.../CAD_META.readme.txt` (same directory). The raw `build37.f.tsv.gz` counterpart is in `.../harmonised/`.
- GTEx v10 expression: `https://gtexportal.org/api/v2/expression/geneExpression?gencodeId=ENSG00000131473.17`. eQTL queries: `https://gtexportal.org/api/v2/association/singleTissueEqtls?gencodeId=ENSG00000131473.17&datasetId=gtex_v10` (and v8, with v11 plus Liver filter). Raw response files preserve returned version metadata. Gene build reference: `https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/ACLY`.
- GEO matrices: `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE100nnn/GSE100927/matrix/GSE100927_series_matrix.txt.gz` and `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43292/matrix/GSE43292_series_matrix.txt.gz`.
- AZ public endpoints: `https://azphewas.com/api/glr/v1/redacted-id/gene/ENSG00000131473/associations/{continuous,binary}.json`.
- Chemical records: `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/10472693/record/JSON`, `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/71462327/record/JSON`, and `/compound/cid/71462327/sdf` (3D request: `record_type=3d`, zero records).
- Protein annotation (only field-derived location/transit data used): `https://rest.uniprot.org/uniprotkb/P53396.json`, `Q9NR19.json`, `Q9NUB1.json`, and `Q9H6R3.json`.
- Structures: `https://files.rcsb.org/download/6HXM.cif`, `6O0H.cif`, `9R90.cif`; entity `https://data.rcsb.org/rest/v1/core/nonpolymer_entity/6Z2H/2`; `https://www.ebi.ac.uk/pdbe/search/pdb/select?q=%22bempedoic%20acid%22%5BAll%20Fields%5D&fl=pdb_id&wt=json`. Full JSON responses and search tables are saved locally.

## 1. Disease-target: measured expression, not human genetic causality

### 1.1 Baseline expression in the relevant tissues

GTEx v10 `geneExpression` per-sample TPM arrays (`ENSG00000131473.17`) reproduce accessible ACLY RNA in both candidate target and disease tissues:

| GTEx tissue | n | median ACLY TPM (25th-75th percentile) |
|---|---:|---:|
| Liver | 262 | 13.3205 (8.4559-21.4983) |
| Aorta | 472 | 60.1409 (51.2872-69.6213) |
| Skeletal muscle | 818 | 10.9062 (7.7090-14.2295) |
| Whole blood | 803 | 19.2701 (13.2134-27.9238) |

These are per-sample RNA measurements, giving a **presence association**, not a proof of causal flux or druggable function. Liver/muscle median ratio is 1.221; a two-sided Mann-Whitney test gives P=7.113e-11, but the modest separation is not liver specificity. I did not treat TPM medians as origin-specific causal measurements, pool different analytic-design expression studies, or construct a spurious precision-weighted disease effect.

### 1.2 Tissue modulation in atherosclerosis: one positive, one null cohort

**GSE43292** is a within-person carotid comparison of plaque with distant macroscopically intact artery. I parsed 64 samples and 32 patient identifiers from the series matrix and GPL6244 annotation, selected the unique annotated ACLY probeset (8015460), and compared paired values. This is an observational bulk-tissue comparison, not a perturbation.

- Intact mean normalized expression 9.000674; plaque mean 9.122003 (n=32 pairs).
- Paired difference **+0.121328 normalized signal units**, SD 0.154679, 95% CI [0.06556, 0.177096].
- Paired two-sided t P=**0.00010699**; paired Wilcoxon P=**0.00023426**, a nonparametric control. A seeded 200,000 sign-flip permutation on the 32 paired differences, treating each subject as a unit, gives P=**0.00019500**.

I then tested **GSE100927**, an unpaired design of donor controls and lesions from carotid, femoral and infra-popliteal sites (n=104). Its unique ACLY GPL17077 probe gives a site-adjusted ordinary least-squares estimate of **+0.063482**, heteroscedasticity-robust HC3 SE=0.046761, P=**0.17460**, 95% CI [-0.028, 0.155]. A 10,000-shuffle seeded (20261217) global label permutation gives P=**0.121288**. The by-site two-sided Mann-Whitney controls were carotid P=0.329, femoral P=0.875, infra-popliteal P=0.459. The null artery-study CI includes the paired plaque-minus-adjacent effect, so this should be described as **non-replication, not formal inconsistency**.

**Interpretation:** paired tissue modulation in one cohort is a real empirical signal but remains **observational**. Disease stage, arterial-bed and donor differences, cell composition, and within-patient treatment/context confounding are unremoved. Without the second cohort's design-matched null result it would be overclaiming to call this general upregulation. Neither cohort establishes LDL flux, a human genetic link, or drug engagement.

### 1.3 Common-variant LDL analysis and positive calibrators

I region-queried the indexed harmonized GWAS-SSF file `GCST90498358.h.tsv.gz` (tabix/pysam; N=434,646), which is raw-position GRCh37 transformed to GRCh38 in the supplied harmonized file. There are 6,546 retrieved interval rows; after an INFO>=0.8 QC filter, 6,245 ACLY +/-1 Mb variants contain nominal, not strong target-local LDL associations:

| Window (GRCh38) | n variants | lowest-P variant | beta +/- SE | P |
|---|---:|---|---|---:|
| chr17:40,866,917-42,930,542 | 6,245 | rs13412, chr17:41,811,190 | -0.00915581 +/- 0.00217997 | 2.6696e-05 |
| ACLY gene body | 156 | rs62074954, chr17:41,884,877 | +0.00757505 +/- 0.00210962 | 0.00032977 |

A standard-GWAS threshold is roughly 5e-8; the filtered interval had 6,245 correlated local tests, so multiple-testing alone would not accept either. Most importantly, nearest-gene mapping would be unjustified: GTEx's gene map locates rs13412 within **P3H4** (41,801,947-41,812,604), more than 54 kb upstream of ACLY. Other genes intervene between it and ACLY.

Controls were computed by exactly the same tabix/parser: a PCSK9 local rs11591147 result (beta=-0.218088, SE=0.00789819, P=7.9068e-168, 713 INFO>=0.8-retained rows) and an LDLR local rs141787760 result (beta=-0.109875, SE=0.00325522, P=9.5280e-250, 1,274 INFO>=0.8-retained rows). The maximum relative discrepancy recomputing P from LDL beta/SE is 5.590e-05. These **calibrate file retrieval and numeric parsing only**; they do not rescue ACLY causality.

### 1.4 CAD localization: a GRCh37-specific negative result

I scanned the complete 271,702,636-byte raw `GCST005195/CAD_UKBIOBANK.gz`, SHA256 `ab1f369c8e6a39e9abe6210ed9f3be44899f00064536a9ee5a773838a4bf266a`; the whole gzip passed, as did a fixed-width whitespace parser. Each row has binary-trait beta/SE/P/N=296,525. Original coordinates are GRCh37, supported by its build37-formatted counterpart.

Ensembl GRCh37 gives ACLY=chr17:40,023,161-40,086,795, requiring a +/-1 Mb span of 39,023,161-41,086,795. That exact interval contains 183 retrieved summary rows (178 after INFO>=0.8 QC) and zero gene-body rows (no positive mapping, and no imputation of missing effects). The minimum P is **0.0043** for **rs74933984 at chr17:41,046,727** (beta=0.0287068, SE=0.0100490, allele frequency 0.859646, INFO=1.0). That lead is 959,932 bp from ACLY's end; it is not an ACLY gene-body signal. A deliberately conservative 178-variant Bonferroni adjustment gives P=0.7654. The full region and gene body therefore supply **no CAD association that can be localized to ACLY**. It is a local localization null, not evidence against all ACLY biology or a genome-wide exclusion. A previous numerical candidate from wrong-build coordinates was rejected and is not used here.

### 1.5 eQTLs do not provide the missing hepatic mediator

The GTEx v10 significant-eQTL association endpoint has 2,543 ACLY records spanning 22 tissues; v8 has 1,561 across 17. Neither version has a liver ACLY record; a direct v11 liver query also returns `totalNumberOfItems=0`. This is **no significant liver record in the queried endpoints**, not proof of no hepatic eQTL.

Representative v10 records do exist outside liver: adipose visceral omentum rs12948100 P=1.8693e-07, NES=-0.190882; aorta rs34119367 P=3.15468e-06, NES=+0.454790 (52 significant aorta records); and whole blood rs8078650 P=1.06753e-05, NES=-0.0779773. They establish expression regulation but do not tell us the effect allele lowers ACLY in liver, lowers LDL, or changes disease.

**No colocalization or Mendelian-randomization conclusion was produced.** The LDL local variant lacks strong independent evidence and target assignment, there is no significant liver cis mediator in the queried sets, and an LDL/CAD phenotype association is not itself a valid colocalization signal. I did not pad these gaps with weak-variant MR or correlated variants represented as independent instruments. The needed observation is a strongly associated, fine-mapped ACLY expression effect with shared LDL/CAD signal in an appropriate tissue, or a well-powered stronger cis instrument; then conditional/colocalization and MR with LD and sensitivity analyses would be meaningful. Existing fine-mapping was checked but not substituted for that analysis (v8 DAP-G, not liver).

### 1.6 Rare-variant burden: sparse, nominal, and directionally insufficient

The public AZ 500k-WGS v2 snapshot describes 484,111 genomes and 20,804 phenotypes. I fetched all per-gene association-collapse tables for PTV, rare damaging, flexible damaging, and **synonymous** masks. These are near-raw gene-mask summary tables (carrier counts and association P-values), **not individual genotypes or new burden fitting by me**. A broad string selection of lipid and ASCVD terms produced 121 ancestry/mask/trait rows in four masks; all are in `tables/ACLY_PheWAS_lipid_ASCVD.csv`.

The global minimum is a **synonymous** South Asian row (very-small-VLDL free-cholesterol percentage) with P=0.00110147; a local correction for the 121 candidate rows gives 0.133278. That is not a whole-resource correction (20,804 phenotypes are described in the source), and the keyword-selected rows are correlated, so it is an interpretation aid rather than an omnibus omnigenic significance test. The synonymous rows are not perfectly proof-of-inactivity, but they offer a no-plausible-function comparison: they also produce nominally small values across the full response (1,491 continuous rows, minimum 6.7707e-05; 840 binary rows, minimum 0.000693).

For an example of the strongest non-synonymous result rather than a tiny ancestry row, flexible damaging in the European `Union#I212` acute transmural MI phenotype gives odds ratio 2.9699 (reported CI 1.5807-5.5798), P=**0.0028**, but only **10 qualifying case carriers and 719 control carriers**. The rare damaging collapse for the same phenotype is OR=3.4361, P=0.0096 with 6 case carriers and 371 controls. These rows do not provide independent replication and are sensitive to few carrier calls, mask choices, related outcomes and ancestry. They do not show whether lower, higher or catalytically inactive ACLY mimics exposure to bempedoic acid.

**Conclusion for link 1:** there is a tissue-RNA baseline and an inconsistent observational plaque modulation, but **no supported human genetic causal ACLY -> LDL -> ASCVD chain in these analyses**. The missing decisive evidence is robust, target-localized and directionally coherent LDL and ASCVD genetics, not a bigger list of nominal associations.

## 2. Target-drug: distinct chemical identity plus a CoA-compatible pocket, without direct engagement

### 2.1 Parent versus activated candidate: a necessary distinction

PubChem raw records and downloaded SDF give:

| Entity | CID and identifier check | Graph/formula checks |
|---|---|---|
| Parent bempedoic acid | CID **10472693**; `ETC-1002` and `ESP-55016` synonym resolution returned this CID. Molecular formula C19H36O5; MW 344.5. | RDKit from SDF: 24 heavy atoms, 60 atoms including explicit H; **zero** thioester `C(=O)-S` matches. Both carboxylate motifs remain in connectivity `CC(C)(CCCCCC(CCCCCC(C)(C)C(=O)O)O)C(=O)O`. |
| Bempedoic-acid-CoA (often called bempedoyl-CoA) | CID **71462327**; synonym `ETC-1002-CoA` returned this CID; title `Bempedoic acid-CoA`. Formula C40H70N7O20P3S; MW 1094.0. | 71 heavy atoms, 141 atoms with explicit H; **one** thioester `C(=O)-S` motif. The CoA-containing connectivity is not the same molecule as parent. |

The thioester is therefore a feature of the defined CoA conjugate, not a claim that the parent has already formed such a conjugate in a tissue. The names and raw molecular structures are chemical-identity records, not a new in vivo activity assay. An SDF 3D request for the CoA CID returns 404 (`No records found`); its available record is 2D (`RDKit conformer Is3D=False`). No bound conformation of the conjugate is thereby established.

### 2.2 Compartment and candidate activation enzymes

UniProt `P53396` records the 1,101-residue ACLY as cytosolic, without transit peptide. ACSS2 (`Q9NR19`) is cytosolic/nuclear, also without a mitochondrial transit peptide. ACSS1 (`Q9NUB1`) and ACSS3 (`Q9H6R3`) are mitochondrial matrix proteins, with transit peptides at residues 1-37 and 1-29, respectively. Cytosolic activation by a candidate cytosolic acetyl-CoA synthetase is a **compartment-compatible hypothesis**, not an experimentally assigned bempedoic-acid substrate specificity in this analysis.

The measured GTEx liver/skeletal-muscle median TPM values do not assign a unique activator:

| Gene | Liver n=262 | Muscle n=818 | Interpretive limit |
|---|---:|---:|---|
| ACLY | 13.3205 | 10.9062 | broad target RNA; not activation |
| ACSS1 | 2.947965 | 12.91505 | liver/muscle ratio 0.2283; mitochondria/cytosol issue |
| ACSS2 | 36.43295 | 65.94900 | **greater in muscle**, ratio 0.5524; not liver selective from RNA |
| ACSS3 | 6.237115 | 1.183435 | mitochondrial annotation; no assigned drug substrate |
| SLC27A2 | 87.55585 | 0.013725 | strong mRNA difference; candidate acyl-CoA capacity only |
| SLC27A5 | 250.6835 | 0.86139 | strongest liver-biased candidate measured here, not a specificity test |

Relative to liver/muscle ACLY P=7.113e-11, ACSS1 P=1.709e-74 and ACSS2 P=2.010e-33 (Mann-Whitney) illustrate why differential RNA cannot be simplified into selective drug activation: the obvious cytosolic candidate ACSS2 is highly expressed in muscle too. SLC27A5/SLC27A2 RNA supports possible hepatic acyl-CoA metabolism, **not measurement of bempedoyl-CoA synthesis or its destination**.

**Missing selective-tissue observation:** quantify parent, bempedoyl-CoA and downstream metabolites with authentic standards and isotope tracing in human hepatocytes, muscle cells and whole tissues after drug dosing; include inactive/chiral/isomeric controls where chemically appropriate, ACSS2/SLC27A2/SLC27A5 knockouts, wild-type rescue and catalysis-dead rescue. Co-localize metabolite formation with target engagement. RNA abundance and full-record compartment annotation cannot substitute for that chain.

### 2.3 What human ACLY structures establish: CoA accommodation, not drug binding

The exact human-ACLY RCSB entity-gene query returned 35 entries (local `data/pdb/rcsb_human.json`). I inspected the GraphQL inventory and key coordinate records rather than treating a hit as drug engagement.

- **6HXM** is an experimental 1.3-Angstrom X-ray human ACLY core with CoA (`COA`) and citrate (`FLC`). My Gemmi coordinate analysis used the deposited model and distances between modelled coordinates, not docking. The CoA sulfur (`S1P`) in chain A, alternate conformer A (occupancy 0.55), has protein residues within 5 Angstrom: **Arg934, Phe935, Gly936, Gly974, His975, Asp1026**. The nearest listed protein atom is Arg934 O at 3.2557 Angstrom. CoA alternative B differs (nearest Asp1026 OD1=3.0094 Angstrom), so I do not collapse the alternates into a unique interaction fingerprint. This experimentally confirms local CoA handling near the acyl-receiving region. It assigns **no bempedoic-acid contact**.
- **6Z2H** has experimentally modeled `(3S)-citryl-Coenzyme A` (`Q5B`) by the raw entity API. It is independent convergence that a related acyl-CoA substrate can be accommodated. It is not bempedoyl-CoA.
- **6O0H** has LBG/NDI-091143 in a distinct allosteric complex. It neither identifies bempedoic acid nor proves that its CoA conjugate uses this site; no pocket-epitope substitution was made.
- **9R90** is a different inhibitor, **EVT0185-CoA/W1K**, not bempedoic-acid-CoA: its recorded formula C43H68N7O19P3S differs from C40H70N7O20P3S. The raw protocol says its cryo-EM density supports the adenosine-3'-phosphate-5'-diphosphate moiety; it is a caution about modeling long acyl-CoA tails, not a surrogate ligand contact map for this drug.

An exhaustive absence claim would be unwarranted. At the access date, however, the 35-entry human ACLY inventory did not contain a bempedoic-acid ligand, and PDBe All-Fields searches returned **zero** entries for `"bempedoic acid"`, `bempedoyl`, `ESP-55016`, and `"bempedoic acid" AND "coenzyme A"`. A broader RCSB full-text check later found 9T5S, whose raw entry identifies it as a 1.74-Angstrom **human PPAR-alpha** complex with bempedoic acid, not ACLY. This important control shows why full-text hits cannot be relabeled as target engagement. Other-query zero results document only what was searched, not proof no complex exists anywhere.

**No docking was performed.** It would be unnecessary to hide the central gap: a generated pose would be a model, not a measured affinity or interface. No raw deposition or executed biochemical test here supplies a direct bempedoic-acid or bempedoyl-CoA Kd, kon/koff, ITC/SPR/thermal-binding result, substrate-dependent inhibition, native ACLY occupancy or ligand-bound ACLY structure. The public searches are not exhaustive biochemical-db retrieval. The two-dimensional metabolite structure plus CoA pocket observations are therefore **prediction by independent convergence, not direct measurement**.

**Needed pocket-engagement experiment:** a native ligand-bound ACLY crystal/cryo-EM structure with bempedoyl-CoA at interpretable side-chain density, plus orthogonal direct biophysics comparing parent, activated conjugate and structurally matched nonbinding controls under matched buffer/protein conditions. For intracellular relevance, add chemoproteomic/native target occupancy, rescue against genetic ACLY loss, and matched concentration-time measurements of the active conjugate. There was no functional perturbation with controls here, so an observed disease or transcript association cannot be promoted to drug engagement.

## 3. Final decisions and limitations

1. **Disease-target: weak / association only.** ACLY RNA is measured in disease-relevant tissues, and one paired study shows plaque-versus-adjacent modulation; an independent donor/lesion design is null. The tested LDL and CAD data do not give a target-localized signal, GTEx shows no significant liver eQTL in the queried sets, and rare burdens are sparse, uncorrected-significant only, and directionally uninformative for a drug mimic. **Human genetic and LDL-to-ASCVD causality is unproven, not disproved.** A deleterious-variant burden is not automatically equivalent to controlled pharmacologic lowering of ACLY activity.

2. **Target-drug: chemically plausible / not directly measured.** Public chemical records independently establish distinct parent and CoA conjugates; measured human structures independently establish CoA and related acyl-CoA pocket architecture. But parent and conjugate must not be conflated, and an analogue complex is not a bempedoyl-CoA contact map. **Direct ACLY engagement, relative parent/metabolite binding, intracellular occupancy, in vivo conversion and liver rather than muscle activation remain unmeasured.** The mRNA pattern is compatible with tissue-selective activation but, especially the muscle-high ACSS2 result, is not a demonstration.

3. **Specification of residual uncertainty.** These public datasets were fixed at retrieval; rare-carrier strata are small, and observational expression. No individual-level replication, ancestry-general genetic analysis, functional knockout/rescue, proteomics or single-cell assignment was carried out. GTEx eQTL results are precomputed significant hits, and AZ PheWAS outputs are precomputed collapses; they are near-raw evidence, not raw genotypes. Negative queries are bounded to what was queried and are not universal negatives.

## Analysis trail

The numerical source for the baseline/ genetic/rare-burden tables is `logs/consolidated_results.log`, reproduced by `scripts/consolidate.py`. GRCh37 CAD verification and correct gene localization are `scripts/cad_grch37.py` and `logs/cad_grch37.log`; repeated wrong-build outputs are not evidence and are excluded. GEO effects and controls are in `logs/plaque_analysis.log`, `logs/paired_plaque_analysis.log` with scripts of matching stems. Structurally derived distances are in `scripts/coa_pocket.py`, `logs/coa_pocket.log`, and `tables/6HXM_CoA_S_neighborhood.tsv`; 6O0H raw entity and other tissue controls are in `scripts/large_scale_qc.py`. PubChem formulas, C(=O)S bond matching, UniProt transit/localization checks and the PDB inventory are in `scripts/final_checks.py` and `logs/final_checks.log`.

The report deliberately retains unsupported components: **no human genetic ACLY-ASCVD causal establishment, no direct ACLY-bempedoyl-CoA engagement measurement, and no measured tissue-selective activation**.
