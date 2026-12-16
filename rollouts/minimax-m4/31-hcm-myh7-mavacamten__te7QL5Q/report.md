# Independent evidence reconstruction: MYH7, sarcomeric hypertrophic cardiomyopathy, and mavacamten

**Analysis date:** 2026-12-15. **Scope:** human beta-cardiac myosin heavy chain (MYH7, UniProt P12883) and mavacamten (PubChem CID 117761397).

## Conclusions first

1. **Disease–target link: strongly supported, with important ascertainment limits.** The ClinVar submission file contains 5,980 unique MYH7 variation IDs; 323 are classified Pathogenic/Likely pathogenic (P/LP) and have an HCM term in the submitted phenotype list. Of those, 200 have either expert-panel review or multiple submitters without conflicts. Among the 303 with a parseable protein position, 181 (59.7%) fall in the annotated myosin motor domain (residues 85–778), although that domain is only 35.9% of the 1,935-aa protein. The variant-level comparison with HCM-annotated non-P/LP variants gives an odds ratio of 2.82 (Fisher *p* = 2.5 × 10^-17). gnomAD v4.1 independently shows strong depletion of MYH7 missense variation (observed/expected 0.634, 95% CI 0.608–0.661; missense *z* = 6.81) and loss-of-function variation (observed/expected 0.556, 95% CI 0.481–0.644; *z* = 5.73), while synonymous variation is near expectation (0.932). GTEx shows very high cardiac expression (left ventricle 4,513.66 median TPM; atrial appendage 592.18; skeletal muscle 3,692.76; median across 54 tissues 1.21). These data support MYH7 as a constrained, cardiac sarcomeric motor in which damaging variation is associated with HCM. They do not estimate penetrance, effect size, or prove that every HCM-annotated variant is causal.

2. **Target–drug link: direct physical binding to human MYH7 is well established.** PubChem and the RCSB chemical component `XB2` have the same formula (C15H19N3O2), exact mass (273.147727), stereochemical SMILES, and InChIKey (`RLCLASQCAPXVLM-NSHDSACASA-N`); RDKit graph matching is bidirectional. Four cryo-EM entries contain `XB2` in a human MYH7 heavy-chain construct (9GZ2, 9GZ1, 9YP9, 9YR7), giving seven ligand copies. The heavy-chain sequence is 1,136/1,137 identical to P12883 over the aligned region in 9GZ1/9GZ2 and 1,016/1,016 identical in 9YP9/9YR7. Every copy makes a close contact with the same motor-domain pocket; the minimum protein–ligand distance is 2.16–2.84 Å. The ligand is 20.17–21.84 Å from the annotated ATP-binding loop (residues 178–185), 24.75–27.29 Å from bound ADP, and 26.25–27.82 Å from the phosphate analogue. Thus the structural evidence supports an allosteric MYH7 ligand, not a nucleotide-competitive ligand.

3. **Effect on the motor: human tissue contractility is reduced, while direct purified-motor ATPase inhibition remains unmeasured.** A raw GraphPad project deposited in BioStudies (S-EPMC9898377) contains a table labelled “Human right atrium MYK (n=10)” with 10 replicate columns and seven mavacamten concentrations. I extracted the numeric table from the embedded EMF records and analyzed it independently. Force falls from 100% at 1 nM to 87.33% at 10 nM, 76.96% at 30 nM, 69.97% at 100 nM, 62.49% at 300 nM, 53.90% at 1 µM, and 44.51% at 3 µM. One-sample tests against the 100% row give *p* = 0.0030, 0.00077, 0.00045, 0.000136, 3.3 × 10^-5, and 5.0 × 10^-6, respectively. Across all 70 values, log-dose and force are negatively correlated (Spearman ρ = −0.786, *p* = 7.2 × 10^-16). This is direct human-tissue evidence of a concentration-dependent negative inotropic effect. It is not a purified MYH7 ATPase, actin-activated ATPase, motility, or single-molecule force-generation assay, so the exact motor step remains unresolved.

## Data and processing

All calculations are in `/app/analysis/`; the complete order is encoded in [run_all.sh](/app/analysis/run_all.sh). Raw-file URLs, sizes, and SHA-256 checksums are in [data_manifest.json](/app/data/data_manifest.json), [structure_manifest.json](/app/data/structure_manifest.json), and [biostudies_manifest.json](/app/data/biostudies/biostudies_manifest.json). The most useful consolidated output is [key_results.json](/app/data/key_results.json).

- **ClinVar.** I downloaded the 2026-12-09 `variant_summary.txt.gz` file (459,392,210 bytes), selected `GeneSymbol == MYH7`, and collapsed duplicate GRCh37/GRCh38 rows by `VariationID`, preferring GRCh38. A variant was “HCM-annotated” when its submitted `PhenotypeList` contained “hypertrophic cardiomyopathy”; P/LP was restricted to the exact ClinVar categories `Pathogenic`, `Likely pathogenic`, or `Pathogenic/Likely pathogenic`. Protein positions were parsed from the HGVS `p.` field. “High confidence” means expert-panel review or multiple submitters with no conflicts. This is submission data, not an independent case–control study.

- **gnomAD.** I used the v4.1 constraint metrics file and selected the canonical MANE Select row for MYH7. I report observed/expected ratios, confidence intervals, and *z* scores rather than interpreting the file’s unusual pLI field. I also queried gnomAD r4 through its public GraphQL endpoint and saved the unchanged response; the query returned 8,212 MYH7 variants. A later rerun was rate-limited (HTTP 429), so the script uses the cached response.

- **GTEx.** I extracted the MYH7 row from the v8 median-TPM GCT file; this is a tissue-level summary rather than individual-level expression.

- **Human HCM transcriptomics.** I used raw count matrices and GEO sample characteristics, not published differential-expression tables or series conclusions. Counts were filtered to genes with at least 10 counts in at least three samples, normalized with DESeq-style median-of-ratios size factors, transformed as log2(normalized count + 1), and compared with Welch’s *t* test; MYH7 was also tested with Mann–Whitney. Benjamini–Hochberg correction was applied across tested genes. The three datasets were GSE249925 (97 HCM, 23 controls), GSE180313 (13 HCM, 7 donor controls), and GSE206978 (8 HCM, 5 aortic-stenosis controls). A normalization sensitivity analysis used CPM, upper-quartile, raw-log, and leave-one-out calculations for GSE249925.

- **Protein and chemical structures.** I downloaded RCSB mmCIF coordinate files and the `XB2` chemical-component files. Coordinates were parsed with Biopython. Ligand contacts were calculated from all non-hydrogen atoms, using a 4 Å primary cutoff and a 5 Å secondary cutoff. Polymer sequences were independently aligned to P12883 with a local pairwise aligner. The ligand comparison used RDKit, including formula, InChIKey, stereochemical SMILES, and bidirectional substructure matching. Structural comparisons used common Cα atoms and a rigid superposition; no entry title, abstract, DOI, or citation text was used as evidence.

- **Perturbation control.** GSE326720 contains expected gene counts from WT control, R502W control, and R502W mavacamten-treated mouse hearts. I normalized these counts and compared the two R502W groups. This is an indirect transcriptomic control, not a motor assay.
- **BioStudies raw functional data.** I downloaded the eight GraphPad Prism project files in BioStudies S-EPMC9898377, extracted their embedded EMF records, and parsed the numeric table text. The analysis uses the table labelled “Human right atrium MYK (n=10)” and, as a comparator, the table labelled “Human right atrium OME (n=10)”. I did not use the archive abstract, DOI, or publication text. The GraphPad files are raw project data; the EMF parser is in [emf_parse.py](/app/analysis/emf_parse.py). The force values are numeric text records in the project, not points digitized from a rendered image.

I did not use PubMed/Europe PMC article records, abstracts, or full text as evidence. I did use the BioStudies raw-file archive (S-EPMC9898377), whose metadata identifies Europe PMC as the data source; only the raw GraphPad project files were analyzed. I also did not use Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL, BindingDB, Wikipedia, or a chat assistant. RCSB publication titles and GEO series summaries were not used to infer the conclusions.

## Link 1: MYH7 and sarcomeric HCM

### Evidence supporting the link

**Human P/LP variation is abundant and concentrated in the motor.** The 323 HCM-annotated P/LP variants comprise 310 single-nucleotide variants, 9 deletions, and 4 microsatellites. The review breakdown is 52 expert-panel, 148 multiple-submitter/no-conflict, 119 single-submitter, and 4 records without assertion criteria. A stricter sensitivity set that excludes any record carrying a dilated-cardiomyopathy term still contains 263 P/LP variants; 84 have the exact phenotype string “Hypertrophic cardiomyopathy.” The data therefore are not driven only by records explicitly labelled as mixed cardiomyopathy, although ClinVar’s phenotype and classification fields remain dependent on submitter interpretation.

The UniProt feature record places the myosin motor at residues 85–778, an IQ region at 781–810, and a coiled-coil tail beginning at 839. Among HCM P/LP variants with a protein coordinate, 181 are in the motor, 14 in the IQ region, 108 in the coiled-coil tail, and none in the N-terminal SH3-like region. The motor fraction is 59.7% versus 35.9% expected from protein length. In the high-confidence subset, 110/190 parsed variants (57.9%) are in the motor. Comparing HCM P/LP with HCM non-P/LP variants gives the 2×2 table [[181, 122], [1,025, 1,948]], odds ratio 2.82, Fisher *p* = 2.5 × 10^-17. This is evidence of domain localization, not an estimate of variant penetrance; the classification and phenotype labels are not independent.

**Population constraint is consistent with a dosage- and sequence-sensitive cardiac motor.** The gnomAD MANE Select row reports 1,649 observed missense variants versus 2,599 expected (observed/expected 0.634, CI 0.608–0.661; *z* = 6.81), 129 observed loss-of-function variants versus 231.92 expected (0.556, CI 0.481–0.644; *z* = 5.73), and 971 synonymous variants versus 1,042.4 expected (0.932). The near-unity synonymous ratio is a useful internal control: the depletion is not simply a global sequencing artifact. The missense ratio is in the lowest 6.8% of the 17,476 genes with a value in this file, while the loss-of-function ratio is less extreme by rank but still clearly below one.

**The gene is highly expressed in the relevant tissue.** GTEx median MYH7 expression is highest in left ventricle (4,513.66 TPM), with high skeletal-muscle expression (3,692.76 TPM) and atrial appendage expression (592.18 TPM), compared with a median of 1.21 TPM across all 54 tissues. This supports the biological plausibility of a cardiac motor target, but expression alone does not establish disease causality.

**HCM tissue expression is supportive context, not a consistent causal signature.** The independent raw-count analyses give:

| Dataset | Comparison | MYH7 log2 fold change | Welch *p* | BH-adjusted *p* | Mann–Whitney *p* |
|---|---|---:|---:|---:|---:|
| GSE249925 | 97 HCM vs 23 controls | 0.682 | 0.0082 | 0.0202 | 0.0020 |
| GSE180313 | 13 HCM vs 7 donors | 0.097 | 0.528 | 0.673 | 0.817 |
| GSE206978 | 8 HCM vs 5 aortic stenosis | 0.014 | 0.956 | 0.989 | 0.943 |

The GSE249925 result is modest (about 1.6-fold on the log2 scale) and remains positive under CPM, upper-quartile, raw-log, and leave-one-out sensitivity checks (median-ratio log2 fold change range 0.546–0.736). The other two datasets do not reproduce it. Thus MYH7 is abundantly expressed in HCM myocardium, but the disease link should not be reduced to an expression change; the genetic and constraint evidence is more consistent.

### Evidence that limits or qualifies the link

- ClinVar is an aggregate of submissions. It is useful for locating human variants and their submitted classifications, but it is not a population case–control burden test and does not independently establish segregation, penetrance, or pathogenicity.
- MYH7 is pleiotropic. The same file contains 116 P/LP MYH7 variants without an HCM term, and some variants have HCM, dilated cardiomyopathy, or myopathy terms together. The 263-variant stricter HCM set reduces, but does not remove, this issue.
- gnomAD constraint is gene-level and not HCM-specific. It shows selection against damaging MYH7 variation, not that every constrained gene causes HCM.
- The transcriptomic results are inconsistent across cohorts and can reflect tissue composition, fibrosis, medication, disease stage, or batch. No age/sex covariates were available in the GSE249925 sample characteristics used here.
- I did not perform a common-variant GWAS colocalization or Mendelian-randomization analysis; the rare-variant and constraint evidence is more directly relevant to MYH7, but this remains a limitation.

**Link 1 conclusion.** The available primary data strongly support MYH7 as a human sarcomeric HCM gene: HCM-annotated P/LP variants are numerous, include splice/indel as well as missense alleles, are enriched in the motor domain, and occur in a gene under strong missense and loss-of-function constraint. The evidence is strongest for a disease-associated motor-domain mechanism and weaker for any claim about the magnitude of risk or the fraction of HCM explained by MYH7.

## Link 2: mavacamten and MYH7

### Chemical identity and direct binding

The PubChem SDF for CID 117761397 and the RCSB `XB2` ideal SDF have identical formula, exact mass, InChI, InChIKey, and stereochemical SMILES. RDKit finds bidirectional graph matches. This is an identity control: the ligand in the structures is the same chemical entity as the PubChem mavacamten record.

A chemical-component search of RCSB returned exactly six entries containing `XB2`:

| Entry | Heavy-chain source | Method and resolution | MYH7-region identity to P12883 | XB2 copies |
|---|---|---|---:|---:|
| 9GZ2 | Human | cryo-EM, 2.9 Å | 1,136/1,137 (99.91%) | 1 |
| 9GZ1 | Human MYH7; mouse light chains | cryo-EM, 3.7 Å | 1,136/1,137 (99.91%) | 2 |
| 9YP9 | Human MYH7 residues 1–1,016 plus fusion tags | cryo-EM, 3.0 Å | 1,016/1,016 (100%) | 2 |
| 9YR7 | Human MYH7 residues 1–1,016 plus fusion tags | cryo-EM, 3.0 Å | 1,016/1,016 (100%) | 2 |
| 8QYR | Bovine | X-ray, 1.8 Å | 749/781 (95.90%) | 1 |
| 8QYQ | Bovine | X-ray, 2.61 Å | 774/807 (95.91%) | 2 |

The four human entries provide seven independent ligand copies. The bovine structures are useful conservation controls but are not counted as direct human target evidence. Some human entries contain mouse light chains or fusion tags; the direct claim is therefore specifically that the human MYH7 heavy-chain motor binds the ligand.

Across all seven human ligand copies, the closest protein atom is 2.16–2.84 Å away. Eight residues are within 4 Å in every copy: Tyr164, Thr167, Asp168, His666, Pro710, Asn711, Arg712, and Glu774. Additional frequent contacts are Leu770 (6/7 copies), Arg721 and Tyr722 (5/7), and Ile713 (3/7). Each copy has 10–12 protein residues within 4 Å and 12–16 within 5 Å. The ligand contacts the heavy chain, not the light chains, in the multi-chain structures.

### What the structures say about the motor

The pocket is not the ATP site. The ligand is 20.17–21.84 Å from the UniProt-annotated ATP-binding loop (178–185), 24.75–27.29 Å from bound ADP, and 26.25–27.82 Å from the phosphate analogue in the human entries. This argues against direct nucleotide competition. His666 lies in the annotated actin-binding region 655–677, and Leu770 lies in the second actin-binding region 757–771; their minimum ligand distances are 3.15–3.64 Å and 3.35–3.94 Å, respectively. The geometry is therefore compatible with allosteric regulation of the motor/actin interface, but geometry alone does not specify whether the result is inhibition, activation, or altered state occupancy.

A matched human structural control is particularly informative. 31GZ is a human MYH7 motor structure with Mg/ADP/PO4 but no small molecule in the pocket; its nearest non-polymer to the pocket is 20.96 Å away. 9GZ2 has `XB2` at 2.80 Å, and 31GY has the chemically distinct `2OW` ligand at 2.74 Å. All three have the same 764-residue resolved range. Rigid superposition gives:

| Comparison | Global Cα RMSD | Pocket Cα RMSD | Mean pocket Cα displacement |
|---|---:|---:|---:|
| 31GZ apo vs 9GZ2 mavacamten | 1.204 Å | 1.083 Å | 0.988 Å |
| 31GZ apo vs 31GY `2OW` | 1.564 Å | 1.955 Å | 1.841 Å |
| 31GY `2OW` vs 9GZ2 mavacamten | 1.004 Å | 1.257 Å | 1.199 Å |

These are ligand-associated coordinate differences, not a kinetic measurement. The mavacamten difference is measurable but not large, and resolution, modeling, and state differences can contribute.

The same-construct human IHM-like comparison is compatible with a more contact-rich inter-head arrangement in the mavacamten entries. Counting residue pairs with any heavy-atom distance ≤8 Å between the two heavy-chain motor domains gives 201 and 179 contacts for 9YP9 and 9YR7, versus 168 and 163 for the apo entries 9YOP and 9YRG; motor-domain centroid distances are 70.50/71.77 Å versus 71.50/73.12 Å. This is descriptive evidence of altered head–head geometry, not proof of an inhibited catalytic state.

A useful negative control is the `2OW` ligand. In the matched human motor structure 31GY, 9 of the 10 mavacamten-contact residues are also within 4 Å of `2OW` (Jaccard overlap 0.56). Thus the pocket is a shared regulatory pocket, and the direction of the functional effect cannot be inferred from occupancy alone.

### Raw human atrial force data

The BioStudies project provides a direct functional readout in human cardiac tissue. The MOESM7 table is labelled “Human right atrium MYK (n=10)” and contains 10 replicate columns at 1 nM, 10 nM, 30 nM, 100 nM, 300 nM, 1 µM, and 3 µM mavacamten. The values are force as percent of control; the 1 nM row is exactly 100 in all 10 columns.

| Mavacamten concentration | Mean force (% control) | SD | One-sample *p* vs 100% |
|---:|---:|---:|---:|
| 1 nM | 100.00 | 0.00 | — |
| 10 nM | 87.33 | 9.96 | 0.0030 |
| 30 nM | 76.96 | 14.66 | 0.00077 |
| 100 nM | 69.97 | 17.70 | 0.00045 |
| 300 nM | 62.49 | 18.74 | 0.000136 |
| 1 µM | 53.90 | 19.16 | 3.3 × 10^-5 |
| 3 µM | 44.51 | 18.25 | 5.0 × 10^-6 |

The extracted table is [biostudies_MYH7_human_atrial_force.tsv](/app/data/biostudies_MYH7_human_atrial_force.tsv), and the long-form values are [biostudies_MYH7_human_atrial_force_long.tsv](/app/data/biostudies_MYH7_human_atrial_force_long.tsv). The dose-response plot is [human_atrial_force.png](/app/proof/human_atrial_force.png). The 70 raw values show a strong dose–force relationship (Spearman ρ = −0.786, *p* = 7.2 × 10^-16). Treating the 10 columns as repeated preparations gives a mean slope of −15.96 percentage points per log10 concentration unit (SD 5.61; one-sample *t* = −9.00, *p* = 8.5 × 10^-6). A three-parameter Hill fit to the row means, with the top fixed at 100%, gives an apparent tissue IC50 of 1.23 × 10^-7 M and R² = 0.984; because the experiment does not reach a clear high-dose plateau, this is descriptive and is not a binding affinity.

The same archive contains a separate table labelled “Human right atrium OME (n=10)” (extracted to [biostudies_OME_human_atrial_force.tsv](/app/data/biostudies_OME_human_atrial_force.tsv)). Its means also fall below 100% (80.36% at 10 nM, 70.21% at 30 nM, 65.27% at 100 nM, 62.33% at 300 nM, 61.42% at 1 µM, and 62.51% at 3 µM), with one-sample *p* values from 0.0083 to 0.00015. This is a useful assay control: the tissue preparation detects negative inotropy from another ligand, so the force result is not by itself a mavacamten-specific target signature. It does, however, establish that mavacamten has a concentration-dependent functional effect in human atrial muscle.

### What the evidence does not establish

- **No direct purified-motor activity measurement was used.** The structures contain ADP/PO4 or related analogues, not a time-resolved MYH7 ATPase, actin-activated ATPase, motility, or single-molecule force assay. The human atrial force data establish a tissue-level contractility effect, but not which catalytic or structural step is altered.
- **No permitted binding-affinity measurement was found.** The RCSB coordinate records do not supply a usable Kd or binding affinity, and the apparent tissue IC50 from the force curve is not a binding constant. A PubChem provenance audit returned 42 records for the compound; 9 were ChEMBL-sourced, including all three myosin-named records, and 0 non-ChEMBL records were myosin-named. Those ChEMBL records were excluded.
- **The constructs are not identical.** 9GZ1/9GZ2 contain a 1,145-aa heavy-chain construct; 9YP9/9YR7 contain a 1,315-aa fusion construct with an exact 1,016-aa MYH7 segment. Mouse light chains and fusion tags are present in some entries. The human heavy-chain identity is strong, but the complexes are not all fully human.
- **The IHM metrics are not a functional assay.** They can be influenced by resolution, map fitting, construct composition, and the particular structural state. They should be treated as a conformational clue.
- **The force experiment is not a disease-model test.** It uses human right-atrial tissue and does not test an HCM genotype, a MYH7 pocket variant, or ventricular HCM tissue. It establishes drug-induced negative inotropy, not mutation-specific therapeutic rescue.
- **The perturbation control is indirect.** In GSE326720, Myh7 expected counts in R502W mavacamten-treated hearts were not significantly different from R502W controls (log2 fold change −0.452, Welch *p* = 0.338, four animals per group). This argues against a simple MYH7 mRNA-reduction explanation in that dataset, but it does not test motor activity.

**Link 2 conclusion.** The direct target–drug link is strong: the exact mavacamten molecule is resolved in multiple human MYH7 motor structures, in a reproducible pocket, with a clear apo-pocket control. The raw human atrial data add an independent functional result: mavacamten reduces force in a concentration-dependent manner. Together, the structural and tissue data support a negative-inotropic effect consistent with motor inhibition. They do not directly measure purified MYH7 ATPase or prove the precise conformational mechanism, and the shared `2OW` pocket remains a reason not to infer the sign of an effect from binding alone.

## How the two links bear on each other

The two links converge at the same protein region. Five HCM-annotated P/LP substitutions—Pro710Ala, Pro710His, Pro710Ser, Arg712Gly, and Arg712Ser—occur at residues that are direct mavacamten contacts in the human structures. Among 303 HCM P/LP variants with protein coordinates, 5 fall in the 12 core contact positions versus 1.88 expected from protein length (fold 2.66; exploratory Fisher *p* = 0.028; binomial *p* = 0.042). A gnomAD r4 query returned no exact record for any of these five amino-acid changes. This is an appealing disease–drug convergence, but it is post hoc: the contact positions were selected after inspecting the structures, ClinVar classifications are submitter-dependent, and no experiment here tests whether these variants alter mavacamten binding or response.

The most defensible combined interpretation is:

- MYH7 is a constrained, highly cardiac-expressed sarcomeric motor with a large body of HCM-annotated P/LP variation, especially in the motor domain.
- Mavacamten is a direct ligand of the human MYH7 motor, in a conserved pocket distinct from the nucleotide site and overlapping annotated actin-binding regions.
- The same pocket contains HCM P/LP substitutions, making a mechanistic connection plausible.
- The present raw-data analysis establishes a human-tissue force reduction but does **not** directly measure MYH7 ATPase, does not establish a binding affinity, and does not show that the pocket variants are mavacamten-sensitive.

The experiments that would resolve the remaining uncertainty are purified human MYH7 actin-activated ATPase and motility/force assays with mavacamten, matched pocket-mutant binding and rescue experiments, and independent human genetic burden/segregation analyses. Those are hypotheses for future work, not claims made by this report.

## Reproducibility

Run `cd /app/analysis && ./run_all.sh` to regenerate the tables and figure. The principal scripts are [clinvar_summary.py](/app/analysis/clinvar_summary.py), [clinvar_domain.py](/app/analysis/clinvar_domain.py), [gnomad_constraint.py](/app/analysis/gnomad_constraint.py), [gnomad_variants.py](/app/analysis/gnomad_variants.py), [gtex_expression.py](/app/analysis/gtex_expression.py), [geo_expression.py](/app/analysis/geo_expression.py), [ligand_identity.py](/app/analysis/ligand_identity.py), [structure_contacts.py](/app/analysis/structure_contacts.py), [structure_sequence_identity.py](/app/analysis/structure_sequence_identity.py), [structure_compare.py](/app/analysis/structure_compare.py), [ligand_pocket_compare.py](/app/analysis/ligand_pocket_compare.py), [pocket_occupancy_control.py](/app/analysis/pocket_occupancy_control.py), [ihm_metrics.py](/app/analysis/ihm_metrics.py), [download_biostudies.py](/app/analysis/download_biostudies.py), [extract_emf.py](/app/analysis/extract_emf.py), [emf_parse.py](/app/analysis/emf_parse.py), [biostudies_force.py](/app/analysis/biostudies_force.py), [make_force_figure.py](/app/analysis/make_force_figure.py), and [pubchem_assays.py](/app/analysis/pubchem_assays.py). The residue-level variant/pocket map is [myh7_variant_pocket.png](/app/proof/myh7_variant_pocket.png), and the raw force plot is [human_atrial_force.png](/app/proof/human_atrial_force.png).
