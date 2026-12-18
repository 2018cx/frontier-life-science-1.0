# Reconstructing the PKLR–pyruvate-kinase-deficiency and PKLR–mitapivat evidence chain

## Bottom line

I evaluated the two relations separately using variant-level records, population allele counts, submitted erythroid transcript measurements, erythrocyte peptide identifications, deposited atomic coordinates, chemical structures, and numerical biochemical-assay records. I did not use a literature conclusion or a curated target–redacted-host assertion as evidence.

| Relation | Assessment from the data analyzed here | Main qualification |
|---|---|---|
| **PKLR-encoded erythroid pyruvate kinase → inherited red-cell pyruvate kinase deficiency** | **Supported strongly as a germline genetic and erythroid-protein association.** Numerous PKLR alleles are submitted as pathogenic/likely pathogenic for the named deficiency; disrupting alleles include stop-gain, frameshift and splice variants. The correct enzyme is also detected in precursor cells and mature erythrocytes. | This is not a new pedigree or functional experiment. The archive includes uncertain, benign and conflicting records. Rare frequency and a submitter label do not establish segregation, mechanism or penetrance for every allele. |
| **Mitapivat → erythroid pyruvate kinase** | **Supported strongly for direct binding and in-vitro activation of catalytic output.** SDF identity matching independently links PubChem CID 59634741 and PDB ligand WV2; PK-R deposits from one structural series reproduce a two-subunit interface, and two numerical assay records report PK-R/PKLR activation in the tens of nanomolar range. | Coordinates alone would not demonstrate activation. The kinase measurements establish the functional direction, but their single submitted summaries do not permit an independent curve fit, affinity estimate, intact-cell response, or patient-genotype rescue claim. |

Taken together, the data make **activation of residual PK-R activity a biologically plausible intervention for at least some PKLR-associated deficiency**. They do not, by themselves, demonstrate that mitapivat restores enzyme activity in patient erythrocytes or improves anemia. They also argue against treating every PKLR variant as equivalently drug-responsive: truncating alleles and missense alleles need not leave the same activatable enzyme.

## Data, execution and normalization

All scripts used for the calculations are in `../analysis/`; working logs and result tables are in `../analysis/logs/` and `../analysis/tables/`. The compact result index is `../analysis/tables/summary_quantitative_results.json`. Commands below were run from `/app` as `python analysis/SCRIPT.py`.

### Coordinate system and chemical identity

I used the 574-aa Ensembl `ENST00000342741` protein as the PK-R reference and checked it against `P30613`. The alternative PK-L transcript `ENST00000392414` encodes 543 aa. Every modeled residue in the five PK-R structures `9WDO`, `9WDQ`, `9WDT`, `9VXP` and `9WEZ` matched this reference at its deposited position. `9VXP` starts at residue 68 and was not silently renumbered. Peptides were searched exactly against PK-R, 543-aa PK-L, and 531-aa PKM sequences. `8XFD` was tested against both PKLR products: its complete deposited polymer is an exact PK-L match, and its author residue labels are author + 2 = PK-L, author + 33 = the aligned PK-R equivalent. It is therefore not presented as PK-R replication.

Independent raw SDF records for PubChem CID **59634741** and RCSB component **WV2** were read with RDKit. Both yielded formula **C24H26N4O3S**, InChIKey **XAYGBKHKBBXDAK-UHFFFAOYSA-N**, 32 heavy atoms, and the same canonical SMILES. Thus the ligand measured in the PK-R coordinate records can be linked to the requested compound without relying on its name alone (`analyze_structures.py`; `chemical_identity.csv`).

### Variant and population data

`download_clinvar.py` retrieved the complete NCBI ClinVar `variant_summary.txt.gz` archive, not a preselected PKLR answer. Its size is **459,755,069 bytes** and SHA-256 is **a932d685ceecb232dcdae793b47c5ad8a1395515f3ef7410645838c05cbf9f7d**. `analyze_clinvar.py` selected rows whose `GeneSymbol` field is exactly `PKLR`, retained all classifications and phenotypes, removed duplicate GRCh37/GRCh38 representations by variation ID, and preserved unmatched variants. The local archive is `../data/raw/clinvar/variant_summary.txt.gz`.

I joined records to gnomAD v4 only on exact GRCh38 chromosome/position/REF/ALT identity. Allele frequency is `AC/AN`; homozygote count is the database genotype count. These are population frequencies, not affected-carrier rates and not evidence of clinical status. Computations are reproducible with `analyze_clinvar.py`, `analyze_gnomad.py`, and `finalize_summary.py`, with outputs in `clinvar_gnomad_PKLR_exact_GRCh38_join.tsv` and `variant_classification_frequency_summary.csv`.

### Erythroid expression and mature-cell protein

For **GSE53635**, `process_gse53635.py` unpacked the 15 submitted `.xprs.txt.gz` transcript-quantification files. `analyze_gse53635_expression.py` computed RPKM from `est_counts`, supplied effective lengths and each library's total estimated counts, and matched this calculation to submitted FPKM. `analyze_gse53635_robustness.py` aggregated only currently annotated PKLR transcript IDs represented in the archive and retained the three-donor structure. The five sorted stages therefore provide a within-donor erythroid series, not 15 independent people.

For **PXD002339**, the local MaxQuant `proteinGroups.txt` and `peptides.txt` were processed by `analyze_proteome.py`. I excluded reverse, contaminant and site-only groups and kept sample-specific intensities rather than calling an undetected intensity zero abundance. `verify_peptide_isoforms.py` then performed exact peptide-to-sequence matching against PK-R, PK-L and PKM. This is processed near-spectrometer evidence, not a reanalysis of vendor raw spectra. The SDRF and MaxQuant parameter table were retained in `../data/raw/pride/`.

### Atomic coordinates and assay measurements

`analyze_structures.py` parsed mmCIF coordinates directly with Gemmi, measured all ligand-to-protein heavy-atom distances, and used matched Cα atoms for Kabsch superpositions with pocket residues excluded. Without assuming that a PKLR-labelled deposit is erythroid PK-R, `verify_structure_isoforms.py` checked every modeled residue against both isoforms and repeated the contact calculations. `9VXP` is a ligand-free PK-R control and `9WEZ` contains the physiological ligand FBP. These alignments describe deposited conformations; they are not molecular dynamics and do not prove a transition path. `8XFD` is retained only as a PK-L binding/isoform control and to measure WV2–FBP separation. Optional mutant-coordinate QC is in `qc_mutant_structures.py`.

`analyze_biochemical_effects.py` extracted the **numerical activity values and assay protocols** for CID 59634741 from PubChem's assay records. A selected record is one submitted concentration/result summary, not a deposited dose-response series. I therefore report the recorded AC50/EC50 as an apparent value, do not recompute a confidence interval, and distinguish target accession P30613 from off-target P14618/PKM2 records.

## Link 1: disease to target

### Germline evidence

The exact-PKLR extraction contained **980 rows**, representing **489 unique variation IDs after assembly deduplication**. The submissions were predominantly germline (**482** germline, 4 unknown and 3 not applicable). Counts by submitted classification were:

| Submitted interpretation | Unique variation IDs |
|---|---:|
| Pathogenic, likely pathogenic, or P/LP | **126** |
| Uncertain significance | 243 |
| Conflicting classifications of pathogenicity | **55** |
| Benign, likely benign, or B/LB | **61** |
| Affects | 1 |
| `-` | 3 |

**154** records explicitly included “Deficiency of pyruvate kinase” in their phenotype list; 59 also contained “PKLR-related disorder.” Multiple submitter counts on illustrative alleles indicate broad clinical molecular-genetic support linking this exact locus to the requested phenotype. This does not make all submissions statistically independent—all may share samples or assertions—and does not convert all 489 records into causal alleles.

Among the 82 P/LP records that had an exact gnomAD match, the consequence annotations were 43 missense, 12 frameshift, 11 splice-donor, eight stop-gain, four splice-acceptor and four other consequences. This mixture matters: stop-gain, frameshift and essential-splice records provide particularly coherent genetic evidence for loss of PKLR function, while a missense submission alone leaves enzyme-level causality less certain. Illustrative exact-allele joins were:

| Allele | Submitted class and phenotype | gnomAD v4 AC/AN, AF | Homozygotes |
|---|---|---|---:|
| Arg486Trp (c.1456C>T) | P/LP, includes deficiency; 33 submitters | 4,345/1,461,136; **0.002974** | **7** |
| Arg510Gln (c.1529G>A) | Pathogenic, includes deficiency/congenital anemia; 26 submitters | 1,162/1,461,800; **0.0007949** | 0 |
| Asp331Glu (c.993C>A) | P/LP, includes deficiency; seven submitters | 142/1,461,852; **0.00009714** | 0 |
| Glu241Ter (c.721G>T) | Pathogenic stop-gain, includes deficiency; 10 submitters | 137/1,461,632; **0.00009373** | 0 |

The frequency control does not reduce causality to an arbitrary AF threshold. Across exact matches, median AF was **2.394×10⁻⁶** for the 82 P/LP records including one nonobserved allele (**2.736×10⁻⁶** among 81 observed alleles), versus **2.976×10⁻⁵** for 50 B/LB records. At the same time, Arg486Trp had seven observed homozygotes and some other submitted classes had higher-frequency alleles. Public genotype tables do not reveal those participants' phenotype, so this cannot be used either to claim nonpenetrance or to erase the clinical association. Frequencies also vary by ancestry and ascertainment, which were not modeled here.

The gene-wide gnomAD v4 response contained **2,876 PKLR variants**. Its constraint record gave loss-of-function observed/expected = **0.7094** (38 observed versus 53.57 expected), pLI = **1.17×10⁻⁹**, and missense Z = **1.296**. These are compatible with tolerance of heterozygous loss and are not evidence for a dominant, universally haploinsufficient mechanism. They are a calibration/control, not a substitute for pedigree evidence or a direct test of recessive inheritance.

### Erythroid expression addresses “red-cell enzyme,” not merely “gene-disease”

Aggregated current PKLR transcripts in GSE53635 produced these medians of three donor-level FPKM values:

| Sorted erythroid stage | Median PKLR FPKM |
|---|---:|
| Proerythroblast (ProE) | **82.3657** |
| Early basophilic | 68.6875 |
| Late basophilic | 46.7245 |
| Polychromatic | **1.9679** |
| Orthochromatic | **1.0525** |

Orthochromatic/ProE ratios within the three donors were **0.002492, 0.011354, 0.013006**. The canonical R-isoform transcript showed the same decline. Submitted FPKM and independently computed RPKM agreed to a maximum relative difference of approximately **3.1×10⁻⁷**, which is a useful processing control, not biological replication. HBB and GAPDH were examined as stage references, and the markedly different library depths across donor batches were retained rather than pooled away.

![PKLR transcript abundance across erythroid maturation, with each donor shown separately](../analysis/figures/pklr_erythroid_expression.png)

*Figure 1. PKLR transcript abundance across the five sorted erythroblast stages. Each trace is a separate donor batch; values aggregate the three currently annotated PKLR transcript IDs. These are RNA measurements, not mature-cell enzyme activity. Image generated by `make_figures.py` from `GSE53635_PKLR_current_isoform_aggregate.csv`.*

The interpretation is expression during erythroid differentiation, not transcription in an enucleated mature erythrocyte. It also is not a mature-RBC enzyme-activity measurement. To close that tissue/isoform gap, the independent PXD002339 erythrocyte proteome contained a PKLR/P30613 protein group with **62.2% sequence coverage, 28 razor+unique peptides and six group-unique peptides**. After reverse/contaminant/site-only filtering, 910 groups remained and this group survived. **23 of 28** linked peptides had PEP < 0.01.

Two exact peptides distinguished PK-R from both PK-L and PKM:

- `SILIGAPGGPAGYLR`: PEP = **3.7518×10⁻⁷**, unique to the protein and the group;
- `SIQENISSLQLR`: PEP = **0.0065179**, unique to the group.

PKLR LFQ intensities in the three hemoglobin-depleted preparations were **10.397, 11.249 and 10.277 million**. The paired pre-depletion Hb lanes had no reported PKLR LFQ intensity. That is a depletion/sensitivity contrast dominated by globin context, not evidence that PK-R is absent from untreated cells.

### Link 1: supporting, contradicting and unresolved evidence

**Supports:** exact-gene germline records explicitly name the deficiency; multiple severe-consequence P/LP alleles are present; P/LP alleles generally sit at low population frequencies; the target transcript is present in erythroblasts; and two isoform-discriminating peptides support the correct protein in mature erythrocytes.

**Tempers or contradicts simple interpretations:** 243 variants are uncertain and 55 conflicting; common/benign records exist; the most frequent P/LP allele has seven homozygotes with unknown phenotype; gene-wide heterozygous-loss constraint is weak; and no disease-enriched expression or patient enzyme deficit was measured in the expression/proteome datasets. These observations contradict “every PKLR change causes deficiency” and “one heterozygote is sufficient,” not the narrower locus–disease association.

**Unresolved:** individual-level zygosity, segregation and clinical ascertainment; the functional effect of each missense allele; the fraction of deficiency explained by each allele; and enzyme activity in the participants supplying the genotype data. The mutant-coordinate check (`mutant_structures_verified.txt`) showed T384M in `2VGF`, but no catalytic activity, so it was not promoted to functional proof.

## Link 2: target to mitapivat

### Direct physical contact

The primary full-length PK-R deposit **9WDO** (2.57 Å cryo-EM) contains four WV2 molecules in the deposited model. At a 4.5 Å heavy-atom contact cutoff, each ligand contacts **two protein subunits**. The two A/C sites each have 14 contact residues, and one B/D site has 15 while the other has 14. Contact positions include **69, 70, 73, 354, 357, 358, 396, 397, 431, 432, 433, 436, 437 and 440**, with 434 added in one copy. Minimum drug–protein heavy-atom distances across copies were **3.00–3.13 Å**. The full atom-level measurements are in `9WDO_ligand_contacts.csv`; these are physical coordinate contacts, not a docking prediction.

A second full-length PK-R deposit **9WDQ** (2.93 Å cryo-EM) reproduces the A/C two-chain interface. Its one WV2 copy has 11 contact residues at a 4.5 Å cutoff (69, 70, 354, 396, 397, 431, 432, 433, 436, 437 and 440), with closest distance **2.9362 Å**; observed chain residues again match the 574-aa reference. **9WDT** (2.93 Å) has two WV2 copies with 14 and 16 contact positions, closest distances **3.0587 and 2.8778 Å**, and the same two-subunit geometry. These are separate coordinate deposits from one structural series, so they corroborate geometry rather than supplying independent biological replication (`verify_structure_isoforms.py`; `logs/structure_isoform_verification.txt`).

![Measured mitapivat–PK-R contact distances across the two-subunit interface](../analysis/figures/drug_contact_interface.png)

*Figure 2. The plotted A:601 full-length PK-R WV2 site in `9WDO` has contacts on both A and C chains. Distances are measured directly between deposited heavy atoms, not predicted by docking. The other ligands are C:601 on the A/C interface and D:601/D:602 on the B/D interface. The plot displays one representative site rather than all four copies.*

A useful contradiction to a generic “PKLR” assignment arose in the independent isoform audit: **8XFD** (2.1 Å X-ray) is the **543-aa PK-L splice isoform**, not full-length PK-R. Its deposited entity sequence exactly matches P30613-2, and all modeled chain residues match after applying the explicit author-position mapping above. It contains two WV2 and four FBP records. Each WV2 again contacts two protein subunits (minimum heavy-atom distances **2.4169 and 2.6852 Å**), supporting ligand binding to this PKLR splice product, and its minimum WV2–FBP distance is **24.5659 Å**. This does not establish PK-R replication or erythroid specificity. Ligand copy counts are properties of the deposited model, not a universal cellular stoichiometry.

The structural-state controls document different deposited pocket conformations, but **not** a causal ligand-induced transition. Superposing bound `9WDO` onto ligand-free `9VXP` using 808 non-pocket Cα atoms (RMSD 1.0634 Å) places the drug as close as **0.8616 Å** to Phe69 in the fixed apo model; Phe69 Cα moves approximately **5.8 Å** between deposited states. A corresponding FBP-bound `9WEZ` comparison uses 794 Cα atoms (RMSD 1.5843 Å) and gives minimum **2.0537 Å**. Differences in construct, crystallization, experimental method and static-model selection are alternative explanations. These clashes and displacements do not establish affinity, allosteric coupling, a transition pathway or activation.

### Functional measurements establish the direction of effect

| Assay ID | Target field | Assay/readout | Submitted apparent potency |
|---|---|---|---:|
| 1696504 | P30613 / PK-R | Recombinant N-terminal His6-PK-R, spectrophotometric activation | **AC50 29 nM** |
| 2061040 | P30613 / PKLR | ATP generated from ADP+PEP, Kinase-Glo luminescence | **EC50 32.1 nM** |
| 2061039 | P14618 / PKM2 | Paired ATP-production design | **EC50 321 nM** |
| 1881889 | P14618 / PKM2 | Separate PKM2 activation record | **EC50 37 nM** |

AID 2061040 reports 5 pM human PKLR, 10-minute compound incubation, a 60-minute catalytic reaction, and ATP-dependent luminescence. Therefore it is evidence for increased **catalytic output**, not only binding. In the paired assay design the PKM2/PKLR EC50 ratio is exactly **10-fold** from the two submitted values. This is not a general selectivity claim: the independent 37 nM PKM2 activation result demonstrates cross-reactivity among pyruvate-kinase isoforms.

The raw record for 2061040 calls for “254 μM ADP and 53 μM ADP” despite saying ADP+PEP substrate. That internally inconsistent protocol text is preserved, rather than silently changing the second concentration to PEP. The numerical record supplies only a single summarized potency; it contains no concentration-response curve, replicate errors, negative analogue, or confidence interval. No EC50 was refit. AID 2129039 additionally lists a 20 nM **PKM2 IC50** while other records list PKM2 activation. That contradictory off-target metadata lacks sufficient design detail for reconciliation; it is not evidence for PK-R inhibition and does not negate the atomic PK-R contacts.

### Link 2 assessment

**Supports:** chemical identity is exact; multiple full-length PK-R coordinate records from one structural series place this compound directly on the correct protein; the contact site bridges subunits and is distant from FBP in the separately audited PK-L model; and two separate numerical assay records report PK-R/PKLR activation at 29 and 32.1 nM. Together, coordinates + functional assays support **direct enzymatic activator**, not merely “interactor.” The coordinate deposits corroborate geometry, but are not independent biological replicates.

**Limitations:** the structures do not show a kinetic mechanism; no Kd, occupancy, thermodynamic stability or curve-level binding measure was derived; summary potencies have no variance estimate; and PKM2 cross-reactivity plus direct PK-L binding preclude strong target selectivity. The records also do not show that all disease-associated PK-R mutants retain the pocket, fold, tetramerization, or sufficient catalytic machinery to be activated. No measurement here contradicts direct PK-R binding or activation; the conflicts concern isoform specificity, potency metadata and how far the evidence generalizes.

## Joint interpretation and what would resolve it

Both links point to the **same molecular entity**, which matters. This is not a chain joining a generic “pyruvate kinase” to an unrelated red-cell protein: the SDF identity matches the ligand, the structural residues match 574-aa PK-R, the numerical assays name P30613, and isoform-discriminating peptides identify PKLR protein in erythrocytes. Erythroid expression and mature-cell peptide data supply the relevant cellular context; coordinates and enzyme output supply direct compound action.

A conservative conclusion is therefore: **PKLR is a strongly supported inherited-deficiency locus; mitapivat is a directly bound in-vitro activator of its erythroid enzyme. Target engagement is much better established than disease modification.** The next decisive experiments would be full raw dose-response and orthogonal affinity measurements, followed by matched untreated/compound-exposed patient-derived erythroid cells stratified by PKLR genotype, measuring ATP production, enzyme activity, cellular ATP/ADP state and hematologic phenotype. Wild-type, inactive-analogue, nonresponsive-genotype and vehicle controls would separate PK-R rescue from off-target effects. Clinical anemia response and variant-specific penetrance remain untested here.

### Figure index

- `../analysis/figures/variant_allele_frequency.png`: classifications versus exact population allele frequencies.
- `../analysis/figures/pklr_erythroid_expression.png`: donor-aware erythroid transcript measurements.
- `../analysis/figures/drug_contact_interface.png`: deposited WV2–PK-R distances (additional kept deposits and numerical assays are described in the text).
- `../analysis/figures/pocket_conformation_change.png`: aligned apo/FBP/ligand-bound state comparisons, explicitly descriptive.

All numerical statements above were produced by the saved Python calculations and their raw local inputs; `final_consistency_check.txt` and `summary_quantitative_results.json` provide a compact final audit.
