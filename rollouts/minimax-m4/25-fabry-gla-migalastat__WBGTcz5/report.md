# GLA in Fabry disease and migalastat engagement

## Conclusions and evidence strength

| Link | Conclusion | Strength reached here | Main limitation |
|---|---|---|---|
| Fabry disease → GLA | **Supported as the causal gene.** | Strong, convergent human-genetic evidence: many distinct pathogenic/likely pathogenic (P/LP) alleles, a large loss-of-function class, population constraint, and independent enrichment of pathogenic missense positions in buried and catalytic-pocket structure. | This analysis did not add individual-level pedigree segregation, an isogenic knockout/rescue experiment, or allele-specific enzyme assays. |
| GLA → migalastat | **Yes: migalastat directly engages human GLA.** | Direct X-ray measurement with exact chemical identity, strong ligand density, four ligand copies across two crystal structures, reproducible pose, and overlap with galactose-bound controls. | The structures do not provide a solution binding constant. The one allowed raw GLA qHTS curve was not identifiable as a potency measurement. |
| Migalastat selectivity | **Broad selectivity against related human glycosidases is not supported.** | Direct active-site structures for human GLB1, NAGA, and MYORG, plus a complete raw qHTS inhibition curve for human GBA1 N370S. | No matched WT GLA/off-target affinity or activity panel was available, so a quantitative selectivity window cannot be estimated. |

The full therapeutic chain is therefore only partly established by these data: GLA is strongly supported as Fabry's causal gene, and migalastat directly binds its catalytic pocket. The data do **not** by themselves establish mutant-enzyme stabilization, intracellular trafficking rescue, clinical benefit, or a selective chaperone profile.

## Data, processing, and source discipline

All data were retrieved on 2026-12-15. Raw files, scripts, and processed outputs are under `/app/analysis/`; `sh /app/analysis/run_all.sh` regenerates the processed results from the downloaded snapshots.

- **ClinVar:** NCBI E-utilities `clinvar` search for `GLA[gene]` returned 2,368 records. I consolidated all records and restricted sequence-level analysis to 2,143 records whose title explicitly used MANE Select `NM_000169.3(GLA)`. Classifications were taken from the record-level germline classification, but only criteria-provided P/LP records were used for the primary disease set. Protein effects were classified from the MANE protein HGVS, not from consequence terms assigned to overlapping read-through transcripts.
- **gnomAD v4:** GraphQL queries returned the GRCh38 GLA constraint metrics and 1,174 variants on MANE Select `ENST00000218516` (`NM_000169`). The raw transcript query and the constraint model use different filtering and were not treated as interchangeable.
- **Protein and structures:** UniProt `P06280` supplied the 429-aa sequence and raw feature landmarks. RCSB searches identified 31 human GLA entries and, separately, 11 entries containing exact chemical component `DGJ`. Coordinates, structure factors, and wwPDB validation XML were downloaded.
- **Chemical identity:** PubChem CID 176077 supplied migalastat's identity and 3D SDF. RCSB `DGJ` and PubChem migalastat were compared by isomeric SMILES and InChIKey.
- **Raw functional data:** NCGC qHTS rows were extracted from NCBI BioAssay FTP archives for AIDs 1467, 2590, and 2671 and fit independently. AID 2590 and 2671 have identical response vectors and count as one curve, not two replications.
- **Excluded sources:** No conclusion was taken from PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL, BindingDB, Wikipedia, or a chat assistant. PubChem's assay summary was used only to locate candidate AIDs; ChEMBL- and BindingDB-derived AIDs were excluded. No docking or predicted interface was promoted to binding evidence.

## Link 1: Fabry disease → GLA

### Human genetic evidence

The primary set contains **1,174 criteria-provided P/LP small-variant records** in `NM_000169.3(GLA)`. They affect **361 distinct amino-acid positions** across the 429-aa protein. The MANE-based consequence classes are:

- 604 missense
- 307 frameshift
- 141 stop-gained
- 48 canonical splice-site
- 36 in-frame indels
- 17 splice-region/exon-boundary variants
- 7 deep intronic variants
- 7 coding-effect-unresolved variants
- 4 start-lost
- 3 stop-lost

A conservative loss-of-function class—frameshift, stop-gained, canonical splice, or start-lost—contains **500/1,174 records (42.6%)**. This is not merely a missense-association signal: many distinct submitted alleles predict loss of the encoded enzyme.

Phenotype convergence is also strong. **1,148/1,174 P/LP records (97.8%)** explicitly list Fabry disease. The stricter set of **422 P/LP records with criteria from multiple submitters and no conflicts** all list Fabry disease. ClinVar is ascertainment-prone and submitters may already know the GLA–Fabry relationship, so this is not independent of prior gene–disease knowledge; it is nevertheless a large, repeatedly asserted human-genetic burden.

The population data independently support constraint but also expose important heterogeneity:

- gnomAD's constraint model reports **4 observed versus 28.18 expected LoF variants**, O/E **0.142**, reported lower/upper O/E bounds **0.070–0.325**, and pLI **0.9998**. Missense O/E is **0.627** with missense Z **2.861**. The upper O/E bound is the more useful metric here because pLI was developed primarily for diploid autosomal genes and is less straightforward for an X-linked gene.
- The direct MANE transcript query returned 40 annotated pLoF variants. Seven had unfiltered exome calls, ten had any exome allele count above zero, and the only annotated pLoF hemizygote was an `AS_VQSR`-filtered terminal-truncating call. This raw count is not the same quantity as the constraint model's four curated observations.
- **61 ClinVar P/LP alleles exactly matched gnomAD by HGVS cDNA**, including 39 multi-submitter P/LP alleles. Their maximum exome AF was **3.49×10^-5**, with 42 hemizygote observations in total. This is counterevidence to a simplistic “pathogenic means absent from the population” model and is compatible with variable penetrance, late-onset or hypomorphic alleles, and classification uncertainty. gnomAD is not a Fabry-free cohort.
- The stricter pLoF overlap is much rarer: five distinct P/LP pLoF variants had nonzero exome counts, totaling **7 allele copies**, with **zero hemizygotes**.

Together, the pattern is coherent for an X-linked disease gene: severe truncating alleles are strongly depleted, while some missense alleles classified as pathogenic persist at very low frequency. That supports causality but not uniform penetrance or severity.

### Mapping pathogenic variation onto sequence and structure

I mapped variants to the 2.105-Å WT GLA structure 3S5Y. Chain A resolves residues 32–421 continuously. Of 361 P/LP amino-acid positions, **336 are resolved**; the 25 unresolved positions comprise 22 in the signal peptide (residues 1–31) and three at the C-terminal tail (427–429). A residue-level map is in [gla_3S5Y_chainA_residue_features.tsv](/app/analysis/results/gla_3S5Y_chainA_residue_features.tsv), a sequence/structure figure is in [gla_variant_structure_map.png](/app/analysis/results/gla_variant_structure_map.png), and a 3D coordinate file with B-factors encoding the number of P/LP records per residue is in [3S5Y_PLP_variant_load.pdb](/app/analysis/results/3S5Y_PLP_variant_load.pdb).

For structural enrichment, I used unique residue positions, protein-only Shrake–Rupley SASA, relative SASA below 0.20 as “buried,” a 4-Å heavy-atom contact cutoff to migalastat, and an 8-Å near-pocket cutoff. gnomAD MANE missense positions served as the main population control; ClinVar benign/likely benign missense positions were too few after structure mapping (three resolved positions) to support a meaningful test.

- **Buried residues:** 189/225 resolved P/LP missense positions (84.0%) are buried, versus 99/191 gnomAD missense positions (51.8%); Fisher OR **4.88**, p **1.76×10^-12**.
- **Near the catalytic pocket:** 33/225 P/LP missense positions lie within 8 Å of migalastat, versus 12/191 gnomAD positions; OR **2.56**, p **0.00679**.
- **Distance to the ligand:** median minimum heavy-atom distance is **16.28 Å** for P/LP missense positions versus **19.87 Å** for gnomAD positions; two-sided Mann–Whitney p **8.78×10^-7**.
- **Spatial clustering:** a 20,000-draw permutation of all resolved Cα positions gave a mean nearest-neighbor distance of **3.945 Å** for P/LP missense positions versus a null mean of **4.074 Å**, lower-tail p **2.0×10^-4**.
- All four primary structural tests remain significant after a four-test Bonferroni correction: buried p **7.04×10^-12**, near-pocket p **0.0272**, ligand-distance p **3.51×10^-6**, and spatial-clustering p **8.0×10^-4**.
- Sensitivity analyses strengthen rather than weaken the result. Removing all positions shared with gnomAD gives buried OR **14.39**, p **1.22×10^-23**, and near-pocket OR **17.19**, p **4.59×10^-5**. Restricting to multi-submitter P/LP missense positions gives buried OR **5.41**, p **4.53×10^-11**, and near-pocket OR **3.42**, p **5.74×10^-4**.

The catalytic-pocket convergence is especially direct. All **11 residues that contact migalastat in WT GLA** have criteria-provided P/LP records: 59 records in total, 38 missense and 22 with multiple concordant submitters. The two catalytic residues, Asp170 and Asp231, each have four P/LP records, including a multi-submitter P/LP substitution at each site. This is independent convergence between human disease variation and the experimentally observed catalytic site.

### Evidence against or limiting the disease-target link

- ClinVar classifications are assertions, not raw case-level measurements, and can be circular with prior gene–disease knowledge.
- The presence of 61 P/LP alleles in gnomAD, including multi-submitter alleles and hemizygotes, argues against uniform penetrance and shows that “P/LP” is not a simple proxy for complete loss of function.
- The gnomAD pLI metric is less interpretable for an X-linked locus; the raw pLoF depletion and upper O/E bound are supportive but model-dependent.
- Structural enrichment is an independent convergence, not a controlled functional test of each variant.

**Disease-target judgment:** GLA is strongly supported as the causal Fabry gene at the level of convergent human-genetic evidence. The missing observations for a newly demonstrated causal chain are individual-level segregation, biochemical loss of enzyme activity for each representative allele, substrate accumulation after isogenic GLA disruption, and rescue by wild-type GLA.

## Link 2: migalastat → GLA

### Exact chemical identity

PubChem CID 176077 and RCSB chemical component `DGJ` have the same isomeric SMILES and the same InChIKey, `LXBIFEVIBLOUGU-DPYQTVNSSA-N`. This is an exact stereochemical match, not a name match.

I found and excluded an important potential error. PDB 3GXT is titled as a deoxygalactonojirimycin complex, but its deposited ligand is `NOJ`, with InChIKey `LXBIFEVIBLOUGU-JGWLITMVSA-N`, a different stereoisomer. 3GXT therefore does not count as migalastat evidence. The exact-migalastat GLA structures are 3S5Y and 3TV8.

### Direct binding and ligand validation

The primary structure is **3S5Y**, WT GLA at **2.105 Å**, Rwork/Rfree **0.1936/0.2299**. Each dimer subunit contains one DGJ molecule at full occupancy. The two ligand copies have:

- RSCC **0.966 and 0.936**
- RSR **0.061 and 0.076**
- EDIAm **0.923 and 0.954**

A second structure, **3TV8**, is D170A GLA at **2.639 Å**, Rwork/Rfree **0.2014/0.2388**. Its two DGJ copies have RSCC **0.933 and 0.945**, RSR **0.116 and 0.085**, and EDIAm **0.449 and 0.495**. It is a replication of binding, not of WT sequence.

The pose is highly reproducible. After protein Cα alignment, ligand heavy-atom RMSDs are:

- 3S5Y chain A versus chain B: **0.088 Å**
- 3TV8 chain A versus chain B: **0.209 Å**
- 3S5Y versus 3TV8, corresponding chains: **0.238 and 0.308 Å**

This is direct structural evidence of engagement, observed in four ligand copies across two crystal structures. The two structures are separate experiments, while the two chains within each dimer are repeated copies rather than independent biological replicates.

### Binding pocket and residue-level interactions

DGJ sits in the catalytic pocket. The 11 WT contact residues within 4 Å are **Trp47, Asp92, Asp93, Tyr134, Cys142, Lys168, Asp170, Glu203, Tyr207, Arg227, and Asp231**. The D170A structure retains ten of these contacts; one site additionally has a marginal 3.98-Å Ala143 contact.

| GLA residue | Recurrent interaction | Minimum heavy-atom distance across observed sites |
|---|---|---:|
| Asp92 | ligand O4 | 2.58–2.67 Å |
| Asp93 | ligand O6 | 2.75–3.09 Å |
| Lys168 | ligand O3/O4 | 2.65–3.00 Å |
| Asp170 | ligand N5, WT only | 2.73–2.75 Å |
| Glu203 | ligand O2 | 2.51–2.59 Å |
| Arg227 | ligand O2/O3 | 3.02–3.28 Å |
| Asp231 | ligand O2 | 2.57–2.74 Å |
| Trp47, Tyr134, Cys142, Tyr207 | aromatic/nonpolar or weak polar contacts | approximately 3.2–3.7 Å |

The N5–Asp170 and O2–Asp231 distances are consistent with strong polar interactions, potentially a salt bridge or hydrogen bond, but the crystal structures do not resolve ligand hydrogens. I therefore report them as polar heavy-atom contacts rather than definitive protonation-specific bonds. D170A still binds DGJ, so Asp170 is not required for engagement, although the mutation prevents a direct WT N5–Asp170 contact.

Three galactose-bound GLA structures (3S5Z, 3GXP, and 3HG5; six ligand copies) contact the same pocket. Their contact-set Jaccard similarity to the 11-residue migalastat core is **0.83–1.00**. This establishes that migalastat occupies the substrate/product-binding site rather than an unrelated surface pocket.

### Conformational effect relative to unbound GLA

I compared bound structures with 3HG2, whose active site contains no ligand within 8 Å of both catalytic residues, and 3GXN, an explicitly apo structure. 3TV8 and 3HG2 share pH 4.6 and space group P 32 2 1, but 3TV8 is D170A. 3S5Y is WT but differs from 3HG2 in pH and crystal form. The two comparisons therefore bracket the main confounders.

| Comparison | Global Cα RMSD, chains A/B | Pocket Cα RMSD | Pocket side-chain RMSD | Interpretation |
|---|---:|---:|---:|---|
| WT 3S5Y bound vs 3HG2 empty | 0.288/0.389 Å | 0.146/0.155 Å | 0.209/0.208 Å | Small local difference |
| D170A 3TV8 bound vs 3HG2 empty | 0.155/0.157 Å | 0.122/0.145 Å | 0.277/0.473 Å | Small; mutation confounds |
| Apo 3GXN vs 3HG2 empty | 0.350/0.439 Å | 0.260/0.257 Å | 0.558/0.418 Å | Crystal-to-crystal control |

Protein-only pocket SASA changes are also within the apo control: mean absolute per-residue differences are **1.83 Å²** for 3S5Y versus 3HG2, **3.15 Å²** for 3TV8 versus 3HG2, and **3.50 Å²** for the 3GXN versus 3HG2 apo control. Dimer Cα RMSDs are 0.583, 0.159, and 0.426 Å, respectively.

The largest bound-versus-empty side-chain difference is Glu203 in one 3TV8 chain (1.36 Å), but Glu203 also differs by 1.45 Å in the apo-versus-empty control. It is therefore not a consistent ligand-induced rearrangement. The largest Cα displacements are in distal loops or the C-terminal region, not the pocket.

**Conformational conclusion:** the data support a preorganized catalytic pocket and show no large, consistent induced-fit rearrangement. They do not exclude subtle changes in dynamics, thermal stability, or folding in solution. A same-condition WT bound/apo pair and solution thermal-stability measurements are missing.

### Functional evidence and its limits

The allowed raw NCGC GLA qHTS dataset (AID 1467, pH 4.5) contains only five nonzero concentration-response points for migalastat and no lower plateau. A four-parameter fit drove the bottom parameter to its bound and produced an unusably wide IC50 interval; I therefore classify the curve as **non-identifiable** and do not treat PubChem's extrapolated 28.18-µM value as a potency measurement. This is a limitation of the functional data, not evidence against the direct binding seen crystallographically.

The data also do not measure the pharmacological-chaperone effect: mutant GLA folding, lysosomal trafficking, enzyme rescue after washout, and substrate reduction remain unmeasured here.

## Selectivity against related human glycosidases

An exact-`DGJ` RCSB search returned 11 structures. Five are human: two GLA structures and one each for GLB1, NAGA, and MYORG. The other six are nonhuman glycosidases. The human off-target structures are high-resolution, well-supported ligand models:

| Human protein | Structure | Sequence status | DGJ copies | Minimum ligand RSCC | Distance to annotated catalytic residues |
|---|---|---|---:|---:|---|
| GLB1 beta-galactosidase | 3THD, 1.79 Å | WT | 4 | 0.995 | Glu188: 3.33–3.45 Å; Glu268: 2.56–2.78 Å |
| NAGA alpha-N-acetylgalactosaminidase | 4DO5, 1.51 Å | N201Q | 2 | 0.963 | Asp156: 2.71–2.74 Å; Asp217: 2.57 Å |
| MYORG glycosidase | 7QQG, 2.43 Å | WT | 4 | 0.905 | Asp463: 2.59–2.76 Å; Asp520: 2.22–2.29 Å |

These are active-site complexes, not weak surface associations. NAGA is also the closest of the three to GLA by sequence (51.6% identity over the shorter sequence in a global alignment), while GLB1 and MYORG are approximately 34% identical over their shorter sequences. Exact DGJ engagement of the more distant enzymes argues against a narrow GLA-only binding profile.

The raw NCGC GBA1 N370S qHTS curve adds functional off-target evidence. My independent four-parameter fit gives an apparent half-maximal inhibitory concentration of **1.22 µM** (fit-derived 95% interval **1.00–1.49 µM**, R² **0.9958**, 24 nonzero points). AID 2590 and AID 2671 contain the identical response vector, so this is one curve. It is also a disease-associated GBA1 variant, not WT GBA1.

A mouse galactocerebrosidase structure (4UFM) contains DGJ but places it 14.8 and 26.1 Å from the annotated catalytic residues. I therefore do not count it as active-site inhibition; it is a useful reminder that a ligand-bound structure does not automatically establish catalytic engagement.

**Selectivity judgment:** GLA-exclusive binding is refuted by direct human off-target structures, and GBA1 N370S supplies functional off-target evidence. This does not rule out preferential GLA potency. A quantitative claim such as “X-fold selective for GLA” is not supported. The missing observation is a matched panel measuring WT GLA, GLB1, NAGA, MYORG, GBA1, and other human glycosidases under the same assay conditions, ideally with direct binding and catalytic readouts.

## Overall assessment

1. **Disease-target:** GLA is strongly supported as Fabry's causal gene by convergent human-genetic and structural evidence. The evidence includes 1,174 criteria-provided P/LP variants, 500 conservative loss-of-function records, repeated Fabry phenotype assertions, population constraint, pathogenic enrichment in buried and pocket residues, and P/LP variation at all 11 migalastat-contact residues. The main counterevidence is the persistence of some P/LP alleles in gnomAD, which indicates allelic and penetrance heterogeneity rather than overturning causality.

2. **Target-drug:** migalastat directly binds WT human GLA in the catalytic pocket. This reaches the level of direct structural measurement with exact ligand identity and replication in a second structure. The ligand pose is reproducible, and the pocket is independently established by galactose-bound controls.

3. **Conformational effect:** no large or consistent rearrangement is detected relative to unbound GLA; bound-versus-empty differences are no larger than apo-versus-apo crystal variation. Subtle solution dynamics or stabilization remain unresolved.

4. **Selectivity:** migalastat is not broadly selective across related human glycosidases. Direct active-site structures exist for GLB1, NAGA, and MYORG, and a complete qHTS curve supports GBA1 N370S inhibition. A quantitative GLA selectivity window remains unknown.

## Traceability

Key numerical claims are collected in [key_metrics.json](/app/analysis/results/key_metrics.json). The most relevant executed outputs are:

- Disease genetics and structure: [map_variants_structure.stdout.txt](/app/analysis/results/map_variants_structure.stdout.txt), [variant_structure_tests.tsv](/app/analysis/results/variant_structure_tests.tsv), [variant_structure_sensitivity.tsv](/app/analysis/results/variant_structure_sensitivity.tsv), [clinvar_gnomad_exact_hgvsc_overlap.tsv](/app/analysis/results/clinvar_gnomad_exact_hgvsc_overlap.tsv)
- Population constraint: [gnomad_gla_constraint.json](/app/analysis/raw/gnomad_gla_constraint.json), [analyze_gnomad.stdout.txt](/app/analysis/results/analyze_gnomad.stdout.txt)
- Chemical identity and ligand fit: [chemical_identity.stdout.txt](/app/analysis/results/chemical_identity.stdout.txt), [DGJ_ligand_validation.tsv](/app/analysis/results/DGJ_ligand_validation.tsv)
- Pocket and interactions: [migalastat_contact_consensus.tsv](/app/analysis/results/migalastat_contact_consensus.tsv), [migalastat_polar_interaction_consensus.tsv](/app/analysis/results/migalastat_polar_interaction_consensus.tsv), [galactose_control_contacts.tsv](/app/analysis/results/galactose_control_contacts.tsv)
- Conformation: [conformation_comparisons.tsv](/app/analysis/results/conformation_comparisons.tsv), [dimer_conformation_comparisons.tsv](/app/analysis/results/dimer_conformation_comparisons.tsv), [pocket_residue_changes.tsv](/app/analysis/results/pocket_residue_changes.tsv)
- Selectivity and raw qHTS: [DGJ_structure_inventory.tsv](/app/analysis/results/DGJ_structure_inventory.tsv), [offtarget_DGJ_catalytic_distance_summary.tsv](/app/analysis/results/offtarget_DGJ_catalytic_distance_summary.tsv), [pubchem_qhts_migalastat_fits.tsv](/app/analysis/results/pubchem_qhts_migalastat_fits.tsv)
