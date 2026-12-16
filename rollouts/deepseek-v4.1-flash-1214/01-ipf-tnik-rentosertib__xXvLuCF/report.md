# TNIK, IPF, and rentosertib: reconstruction from public source data

## Conclusion

The public measurements support a **disease–target association** and a **direct structural target–drug engagement**, but they do not establish a causal role for TNIK in IPF or directly measure ATP-competitive kinetics for rentosertib.

TNIK transcript abundance was lower in IPF than control whole lung in a large RNA-seq cohort after adjustment for patient, sample, and recruitment variables. A second, independently deposited tissue cohort agreed in direction, although its cases and controls came from different repositories. The severity analysis did not find a reproducible relation to FVC, DLCO, or symptom burden.

Within sorted human lung mesenchymal cells, TNIK abundance and detection tracked one prespecified fibroblast-activation panel, including after adjustment for donor and cell quality. The relation was smaller with a second, nonoverlapping activation panel and sensitive to the measure of association. It was positive in most donors' rank analyses, although the study had only five donors per group. This is an association, not a controlled perturbation or disease-specific causal effect.

The drug identity is unambiguous. Rentosertib is PubChem CID 164938183, and its structure matches the `A1D8H` ligand in PDB 8ZML by InChIKey. PDB 8ZML directly shows two occupancy-one ligand molecules contacting the human TNIK kinase domain. Comparison with an ATP-bound kinase places the ligand in the ATP pocket, including contacts with the catalytic lysine, hinge region, and DFG aspartate. This supports ATP-site binding and makes competitive inhibition the structurally parsimonious interpretation. The structure is not an enzyme-kinetic assay, so it does not directly show that inhibition is ATP-competitive or quantify binding affinity.

## Disease–target measurements

### Whole-lung RNA-seq: GSE150910

I downloaded the deposited gene-level count file and GEO family metadata. The series contains 103 IPF, 103 control, and 82 chronic hypersensitivity pneumonitis lung samples. The raw FASTQ files are not deposited; the count file is the closest available measurement and was treated as near-raw data. I excluded the 82 hypersensitivity pneumonitis samples before the IPF comparison.

I tested TNIK after three count normalizations: median-of-ratios size factors, total-count CPM, and a negative-binomial model with a size-factor offset. The primary regression modeled log2 normalized abundance from the median-of-ratios normalization. It included age, sex, ever smoking, race category, institution, and sample type, with HC3 standard errors. Institutions contributing fewer than ten samples were combined as `Other`. Complete covariate data left 190 of 206 samples. The metabolically distinct 82-sample third disease group was excluded from the primary comparison.

The adjusted IPF coefficient was **−0.632 log2 units** (95% CI −0.836 to −0.428, robust p = 1.22×10^-9), corresponding to lower TNIK abundance in IPF. The total-count CPM model gave −0.558 log2 units (95% CI −0.781 to −0.334, p = 1.00×10^-6). The negative-binomial size-factor-offset sensitivity model gave a fold ratio of **0.635** (95% CI 0.545–0.739, p = 5.50×10^-9). Thus the significantly lower whole-lung result did not depend on one normalization.

To test a bulk proxy for fibroblast activation, I formed an unsupervised expression score from `CTHRC1, POSTN, COMP, ASPN, SPP1, COL1A1, COL3A1, FN1, FAP, ACTA2` and a separate mesenchymal-abundance score from `PDGFRA, PDGFRB, DCN, LUM, GSN, COL1A2`. Higher TNIK was associated with a slightly **lower** activation score after diagnosis, demographics, site, sample type, and mesenchymal-score adjustment: −0.091 activation-score SD per TNIK SD (95% CI −0.173 to −0.009, p = 0.0296). The mesenchymal-score result was null (−0.055 SD per TNIK SD, p = 0.635). The sign is opposite to the cell-level activation result below, so the bulk score cannot be interpreted as a consistent positive activation relation. Whole-lung scores also mix changes in cell composition with changes in expression per cell.

### Independent tissue cohort: GSE32537

GSE32537 contains normalized GPL6244 probe measurements, not the raw CEL files. Platform annotation identified one TNIK probe, `8092095`. Of 217 records, 119 were IPF/UIP and 50 were controls, with FVC, DLCO, and St George's Respiratory Questionnaire (SGRQ) values in sample metadata.

In a complete-case case-control model adjusted for age, sex, ever smoking, and pack-years, IPF/UIP had **0.475 SD lower** TNIK than controls (95% CI −0.838 to −0.112, p = 0.0104; 111 cases and 44 controls). This concordance with GSE150910 is limited by a complete separation of repositories: all IPF/UIP samples came from LTRC and all controls came from IIAM/NJH. Repository therefore could not be adjusted and can produce the apparent disease difference.

I then restricted analysis to the 119 IPF/UIP samples and evaluated three clinical severity measures. Lower FVC, lower DLCO, and higher SGRQ all indicate worse disease. Each model adjusted for age, sex, ever smoking, and pack-years and used HC3 standard errors.

| Severity measure | Complete model n | Spearman rho (raw p) | Age/smoking/sex-adjusted beta per TNIK SD (95% CI; robust p) |
|---|---:|---:|---:|
| FVC % predicted | 109 | 0.075 (0.440) | 2.053 points (−0.730 to 4.837; 0.148) |
| DLCO % predicted | 93 | −0.003 (0.980) | 0.864 points (−2.659 to 4.386; 0.631) |
| SGRQ total | 111 | −0.061 (0.522) | −1.748 points (−5.574 to 2.079; 0.371) |

There is no detectable cross-sectional severity relation in this cohort. The confidence intervals do not exclude modest effects, especially for FVC, and the cohort lacks longitudinal decline or quantitative histologic fibrosis measurements.

### Sorted human lung mesenchymal cells: GSE157376

This series contains five IPF and five healthy donor samples of sorted human lung mesenchymal cells. Eight deposited cell-by-gene files are labelled normalized and two are labelled raw. I retained cells with at least 500 detected genes and applied a common log1p transform after scaling each cell to 10,000 total observed expression. Because most deposited files are already normalized, this analysis cannot restore missing raw UMI counts.

I used two activation scores. The primary panel was `CTHRC1, POSTN, COMP, ASPN, COL1A1, COL3A1, FN1`. The prespecified sensitivity panel was `MMP11, COL10A1, TNC, VCAN, SPP1, FAP, ACTA2`. The final analysis contained 3,637 cells.

Donor-level TNIK detection was 14.2% in IPF and 8.49% in healthy mesenchymal cells, a mean difference of 5.67 percentage points (two-sided exact permutation p = 0.254). Mean TNIK log-expression per donor was also not significantly different (difference 0.0075, p = 0.714). This does not show a robust disease-state shift in the sorted cells.

Within donors, TNIK abundance was positively associated with the primary activation score after adjustment for donor, log detected genes, and log total abundance: **0.143 activation-score units per log-TNIK unit** (95% CI 0.092–0.195, HC3 p = 5.19×10^-8). TNIK detection had 2.58-fold higher odds per primary activation-score unit (95% CI 1.89–3.51, p = 1.90×10^-9). Restricting to the two files explicitly labelled raw left 765 cells and 40 TNIK-positive cells; the primary-panel coefficient remained positive (0.227, 95% CI 0.023–0.431, p = 0.0290).

The nonoverlapping sensitivity panel did not reproduce the linear abundance association after quality adjustment: 0.014 per log-TNIK unit (95% CI −0.016 to 0.043, p = 0.360), and its raw-file-only result was also null (0.033, 95% CI −0.045 to 0.111, p = 0.405). Mean sensitivity-panel activation was higher in the five IPF donors (0.218 versus 0.104, exact permutation p = 0.0397), while the primary-panel disease difference was not significant (p = 0.476). With five donors per group and dependence on the chosen activation genes, this is **association evidence of modest and marker-dependent strength**, not strong evidence that TNIK drives activation.

To avoid treating cells from one person as independent replicates, I also calculated a correlation separately in each donor. Before quality adjustment, the primary score correlated positively with TNIK in 10/10 donors (median rho 0.178; two-sided exact sign-test p = 0.00195), and the sensitivity score correlated positively in 9/10 donors (median rho 0.177, p = 0.0215). After linearly removing log detected genes and log total abundance and re-ranking residuals within donor, the correlations were positive in 8/10 donors for the primary score (median rho 0.197, sign-test p = 0.109) and 9/10 for the sensitivity score (median rho 0.089, p = 0.0215). These rank results show that the positive relation is not confined to one donor, while their modest magnitude and disagreement on a 10-donor sign test show why it should remain an association rather than a strong effect.

### Causal and perturbation evidence

I found no GEO series with a controlled TNIK perturbation in IPF human lung fibroblasts. The broader TNIK series search returned epithelial, renal, immune, and cancer perturbation models rather than the required human IPF fibroblast setting. No exact GEO series record was found for rentosertib or the identifier `INS018_055`.

The observational data therefore cannot distinguish whether TNIK contributes to fibroblast activation, marks a preexisting cell state, or changes as a consequence of matrix and inflammatory remodeling. Establishing causality would require donor-level perturbation with matched controls: TNIK knockdown and rescue or a selective TNIK inhibitor in primary IPF and control fibroblasts, measured with target engagement and an off-target control. Relevant endpoints would include contractility, proliferation, extracellular matrix production or deposition, and activation programs. An orthogonal perturbation such as TNIK overexpression in control fibroblasts would test sufficiency, and replication in independent donors would be needed.

## Target–drug measurements

### Chemical identity

PubChem resolved the name rentosertib to CID 164938183. Its synonym record contains `Rentosertib`, `INS018_055`, and related spellings. RDKit calculation from the deposited PubChem SDF and the ideal RCSB chemical-component SDF for ligand `A1D8H` produced the same structure and InChIKey, **ZVDNXHUSIKGTSF-UHFFFAOYSA-N**, with formula **C27H30FN7O**. PDB 8ZML names ligand `A1D8H` as rentosertib and lists `INS018_055` as its synonym. This establishes that the structural measurements concern the intended molecule.

I did not use PubChem activity or ChEMBL-derived mechanism records for this conclusion because those records route the result back through the prohibited publication/ChEMBL layer.

### Direct structural engagement

PDB 8ZML is an X-ray structure titled “Structure of TNIK with inhibitor.” The modeled protein is the TRAF2- and NCK-interacting protein kinase (TNIK) kinase domain. The structure contains two protein chains and two rentosertib molecules, each with 36 modeled ligand atoms and occupancy 1.0. The ligand has lower mean B-factor than the surrounding protein in both copies (48.8 versus 67.5 in chain A; 52.2 versus 71.7 in chain B), which is consistent with an ordered modeled ligand. Resolution is 2.489 Å and the deposited free R-factor is 0.326, so this is useful direct evidence but not a high-precision structure. The two copies occupy different chains in one crystal and are not independent crystal preparations.

All heavy-atom calculations used a 4 Å contact cutoff. In chain A, rentosertib contacts 23 protein residues, including catalytic lysine Lys54, hinge-region Glu106/Phe107/Cys108, and DFG aspartate Asp171. These are geometry-based contacts rather than an assignment of hydrogen-bond directions.

To interpret pocket location without taking that claim from a publication, I structurally aligned TNIK to PKA bound to ATP (PDB 1ATP). A BLOSUM62 sequence alignment followed by removal of aligned C-alpha positions lying more than 5 Å apart in a core fit retained 67 corresponding positions with C-alpha RMSD 1.43 Å. Under that fit, 15 of the 23 TNIK residues contacting rentosertib also align to PKA residues contacting ATP. The correspondence includes the catalytic lysine (TNIK Lys54 to PKA Lys72), hinge residues (TNIK Glu106/Phe107/Cys108 to PKA Glu121/Tyr122/Val123), and DFG aspartate (TNIK Asp171 to PKA Asp184). Rentosertib atoms had a median nearest-atom distance of 2.79 Å to the aligned ATP, with 52.8% of ligand atoms within 3 Å; the ligand and ATP centroids were 4.24 Å apart. The core selection makes this a conservative, limited structural comparison, but the shared contact identities specifically place the compound in the ATP-binding site.

This is **direct structural engagement** with human TNIK and the strongest available evidence for the target–drug link. It does not supply a dissociation constant, association rate, residence time, or other solution binding measurement.

### Inhibition mechanism

ATP-site occupancy and contacts to the catalytic lysine, hinge, and DFG motif make ATP-competitive inhibition a plausible mechanism. That mechanistic label remains a structural inference. A competitive inhibitor should show an ATP-dependent rise in IC50, a corresponding Km change in enzyme kinetics, and a direct binding estimate consistent with the Cheng–Prusoff relation. None of those varying-ATP measurements is deposited in the structural record used here. A direct solution-binding assay with and without ATP, using orthogonal detection such as SPR, ITC, or a displacement assay, would be needed to measure affinity and competition independently of the crystal.

## Reproducibility and evidence boundary

The executed analysis files are under `/app/analysis/`. The principal scripts are `analyze_gse150910.py`, `analyze_gse32537.py`, `analyze_gse157376.py`, and `analyze_structure.py`; their captured outputs are the corresponding `*_results.txt` files. Downloaded files, metadata, result tables, the PubChem SDF, PDB coordinates, and GEO annotation mapping are retained under `/app/analysis/downloads/`.

The strongest defensible statement is therefore:

1. **Disease–target:** TNIK is present in lung and mesenchymal cells and is associated with IPF tissue status, mainly as lower whole-lung abundance. The within-mesenchymal association with fibroblast activation is positive but modest and panel-dependent. Severity association is not supported. There is no disease-specific causal or perturbation result.
2. **Target–drug:** Rentosertib is directly observed bound in the human TNIK kinase domain in a crystal structure and occupies the ATP pocket by comparison with a bound ATP structure. This is direct engagement and structural support for an ATP-site inhibitor, but ATP-competitive kinetics and quantitative binding strength have not been directly demonstrated in the allowed public raw data.
