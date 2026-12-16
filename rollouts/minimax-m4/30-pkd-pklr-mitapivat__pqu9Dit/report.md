# Independent evidence reconstruction: PKLR, inherited red-cell pyruvate kinase deficiency, and mitapivat

**Retrieval date:** 2026-12-15.  **Primary conclusion:** the two links are supported at different levels.  Human genetic data strongly support `PKLR` as the gene encoding the erythrocyte pyruvate kinase that is defective in inherited pyruvate kinase deficiency (PKD).  Experimental structures strongly support direct mitapivat binding to PKLR, and one primary patent disclosure supports activation of recombinant human PKLR.  The evidence does not establish that every disease allele is rescued, that the effect is PKLR-selective, or that the recombinant-enzyme result predicts clinical erythrocyte response.

## 1. Data and processing

| Evidence stream | Raw data used | Processing and purpose |
|---|---|---|
| Human variation | ClinVar GRCh38 VCF dated 2026-12-08; ClinVar submission summary; ClinVar E-utilities records | Extracted all rows with `GENEINFO=PKLR:5313`; retained the dated VCF as the quantitative snapshot.  Parsed `CLNSIG`, `CLNDN`, `CLNREVSTAT`, `MC`, coordinates, and alleles.  Matched alleles to gnomAD by `(chrom,pos,ref,alt)`. |
| Population variation | gnomAD GraphQL API, `ENSG00000143627`, GRCh38, `gnomad_r4`; sensitivity queries for `gnomad_r4_non_ukb` and `gnomad_r3` | Counted variants, high-confidence loss-of-function (`lof=HC`) alleles, joint allele counts, homozygote counts, and gene constraint.  No gnomAD clinical conclusion was used. |
| Sequence identity | UniProt P30613 FASTA/JSON; Ensembl `ENST00000342741` CDS and protein | Translated the Ensembl CDS and compared it with UniProt.  Used UniProt feature coordinates for annotated substrate, ATP, metal, and FBP sites; the UniProt disease assertion was not used as the evidence for causality. |
| Structures | RCSB PDB entries returned by a full-text search for “mitapivat”; mmCIF/PDB files and entry/chemical-component metadata | Selected every returned PKLR entry containing ligand component `WV2`; used apo and FBP-bound structures as controls.  Calculated heavy-atom contacts, polar contacts, pocket distances, residue mapping, and Cα RMSDs. |
| Chemical identity | PubChem CID 59634741 properties and [2D SDF](/app/data/raw/pubchem_mitapivat_2d.sdf); RCSB chemical component `WV2` | Compared formula, InChIKey, heavy-atom count, and component name. |
| Functional assay | [US20250051313A1.html](/app/data/raw/US20250051313A1.html) and [US20250051313A1.pdf](/app/data/raw/US20250051313A1.pdf), especially Table 2 and paragraphs [0226]-[0230] | Parsed the disclosed assay protocol and numeric table.  The patent's narrative claims were not treated as evidence; only the disclosed method and table values were used. |

### Evidence matrix

| Link | Evidence for | Evidence against or limiting evidence | Assessment |
|---|---|---|---|
| Disease → PKLR | PKLR sequence identity; 153 PK-deficiency-labelled ClinVar records; 53 P/LP records; repeated homozygous/compound-heterozygous submitter descriptions; no gnomAD homozygotes among 98 high-confidence LOF alleles | 243 VUS and 55 conflicting records; mixed review quality; phenotype heterogeneity; some P/LP alleles present in gnomAD; no independent patient-level genotype/phenotype files | Strong human-genetic support, with allele-specific uncertainty |
| PKLR → mitapivat | Six PKLR structures with chemically identical WV2/mitapivat; reproducible two-chain pocket; patent PKLR EC50 0.0321/0.0234 µM and Emax 107.2% | No binding affinity or raw curves; recombinant PKLR preparation only; substrate-text ambiguity; PKM2 activity; no mutant or erythrocyte rescue data | Strong direct-binding evidence; moderate-to-strong activation evidence |
| Combined chain | Same P30613 protein and pocket connect the disease and drug evidence | Pocket residues include ClinVar P/LP variants; PKM2 pocket conservation; clinical and mutation-specific response untested | Mechanistically coherent, but not a complete therapeutic proof |

Throughout, `P/LP` means pathogenic or likely pathogenic, `B/LB` means benign or likely benign, and `VUS` means uncertain significance.

The current ClinVar E-utilities query returned 513 PKLR IDs, whereas the dated VCF contained 488 simple records; the 25-record difference is largely structural-variant records absent from the simple-variant VCF.  I used the dated VCF for the main counts and the current E-utilities snapshot only for protein-position and pocket-overlap annotations.

The raw files and scripts are under `/app/data/raw` and `/app/analysis`.  The main reproducibility entry point is [run_all.sh](/app/analysis/run_all.sh); the provenance notes are in [README.md](/app/analysis/README.md).  Key machine-readable outputs are [key_results.json](/app/analysis/tables/key_results.json), [clinvar_gnomad_overlap.tsv](/app/analysis/tables/clinvar_gnomad_overlap.tsv), [pdb_mitapivat_contacts.tsv](/app/analysis/tables/pdb_mitapivat_contacts.tsv), [pdb_contact_residue_mapping.tsv](/app/analysis/tables/pdb_contact_residue_mapping.tsv), and [patent_assay_values.tsv](/app/analysis/tables/patent_assay_values.tsv).

I did not use ChEMBL, BindingDB, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, PubMed/Europe PMC, Wikipedia, or a chat assistant as evidence.  PubChem assay-summary records were inspected only for triage; records whose provenance was ChEMBL or BindingDB were excluded.  Literature citations embedded in ClinVar submitter text were treated as provenance, not as independently analyzed evidence.

## 2. Disease-target link: `PKLR` and inherited red-cell PK deficiency

### 2.1 Target identity and sequence

Ensembl places `PKLR` at GRCh38 chr1:155,289,265-155,301,443 on the minus strand, with canonical transcript `ENST00000342741.6` ([ensembl_gene.json](/app/data/raw/ensembl_gene.json)).  The Ensembl CDS is 1,725 nt and translates to a 574-aa protein.  That translation is exactly identical to the 574-aa UniProt P30613 sequence ([sequence_check.txt](/app/analysis/logs/sequence_check.txt)).  The UniProt record describes alternative R-type and L-type products and gives the enzyme the name “red cell/liver pyruvate kinase”; I used those sequence/isoform records for target identity, not the record's disease assertion.

The structural records independently map the protein to UniProt P30613.  The six mitapivat-bound entries include four cryo-EM PKR structures and two X-ray structures, one of which is explicitly the liver pyruvate kinase form ([pdb_entry_summary.tsv](/app/analysis/tables/pdb_entry_summary.tsv)).  Thus the target is the PKLR/P30613 protein, not a database alias or a different pyruvate kinase.

### 2.2 Human genetic evidence

The dated ClinVar VCF contains **488 simple PKLR records**.  Of these, **153** carry “Deficiency of pyruvate kinase” in the preferred-condition field.  The aggregate classifications are:

| ClinVar snapshot | Count |
|---|---:|
| All PKLR VCF records | 488 |
| PK-deficiency-labelled records | 153 |
| Pathogenic | 48 |
| Likely pathogenic | 56 |
| Pathogenic/Likely pathogenic | 21 |
| Uncertain significance | 243 |
| Conflicting classifications | 55 |
| Likely benign | 49 |
| Benign | 9 |
| Benign/Likely benign | 3 |
| No current classification | 3 |
| Affects | 1 |

The 125 records in the three pathogenic categories are strongly enriched for protein-altering consequences: 59 missense, 25 frameshift, 17 nonsense, 12 splice-donor, 6 splice-acceptor, and 1 in-frame deletion, for **120/125 protein-altering records**.  The remaining records include two synonymous, one intronic, and two records without a consequence annotation.  Restricting to the 153 PK-deficiency-labelled records gives **53 pathogenic/likely pathogenic records**, of which 50 have a protein-altering consequence (28 missense, 8 nonsense, 7 frameshift, 5 splice-donor, 1 splice-acceptor, and 1 in-frame deletion).  These counts come from [genetics_summary.txt](/app/analysis/logs/genetics_summary.txt) and [key_results.json](/app/analysis/tables/key_results.json).

The review quality is mixed rather than uniformly strong.  Among the 153 PK-deficiency-labelled records, 66 have criteria from one submitter, 46 have criteria from multiple submitters without conflicts, 35 have conflicting classifications, and 6 have no assertion criteria.  Among the 53 PK-deficiency-labelled pathogenic/likely pathogenic records, 24 have multiple submitters without conflicts, 23 have one submitter, and 6 have no assertion criteria.  The 35 conflicting records are a real limitation: the database supports a disease association, but not a claim that every submitted allele has the same effect.

The submission-level file provides a second, less aggregated view.  It contains **627 current submissions with submitted gene symbol PKLR**, from **57 submitters**, covering **372 variation IDs**.  **164 submissions** explicitly report the PK-deficiency phenotype, spanning 131 variation IDs and 39 submitters.  A text search of the submitter descriptions found 47 records (26 variation IDs) mentioning “homozygous”, 42 records (28 IDs) mentioning “compound heterozygous”, and 36 records (31 IDs) mentioning “in trans”.  These are text mentions, not independently verified patient counts; some descriptions refer to population-database homozygotes, and submissions can reuse the same published cases.

Representative raw submitter records are more informative than the text-search totals.  For example:

- `PKLR` p.Arg510Gln (Variation 1511; SCV001984862.1 and SCV001156713.5) is described as occurring in homozygous and compound-heterozygous patients, with reduced pyruvate kinase activity in blood samples.
- p.Arg486Trp (Variation 1513; SCV000713497.4) is described in more than 30 compound-heterozygous individuals with PKD and in one affected relative.
- p.Glu241Ter (Variation 280113; SCV000348603.3) is described across 15 individuals with PKD: one homozygous, 12 compound heterozygous, and two heterozygous without a second identified variant.
- p.Arg103AlafsTer5 (Variation 1163647; SCV007586359.1) is described in a compound-heterozygous individual with significantly reduced erythrocyte pyruvate kinase activity.

The examples are in [biallelic_examples.tsv](/app/analysis/tables/biallelic_examples.tsv).  They support the recessive, biallelic model and a direct enzyme defect, but they are submitter narratives, not raw sequencing files or independently re-measured enzyme assays.

### 2.3 Population-genetic evidence and controls

The gnomAD `gnomad_r4` query returned **2,876 PKLR-region variants**.  Ninety-eight were annotated as high-confidence loss-of-function (`lof=HC`); 92 had a nonzero joint allele count and **none had a homozygote count above zero**.  The largest joint allele frequency among those 98 alleles was 8.73685 × 10^-5 (p.Glu241Ter, 141/1,613,854).  I also queried `gnomad_r4_non_ukb` and `gnomad_r3` as dataset-size sensitivity checks; they returned 71 and 20 high-confidence LOF records, respectively, but the API response used here did not expose joint homozygote fields for those datasets.  I therefore do not count them as independent homozygote evidence ([gnomad_sensitivity.txt](/app/analysis/logs/gnomad_sensitivity.txt)).

The gnomAD gene constraint model reports observed/expected LOF = **0.709** (lower/upper bounds 0.547-0.930), with 38 observed versus 53.57 expected LOF variants.  The pLI value is 1.17 × 10^-9, so this is not a classic high-pLI haploinsufficiency gene.  That is compatible with a recessive disease model, but it also means that “strong LOF constraint” should not be overstated.  The absence of homozygotes among the 98 high-confidence LOF alleles is the more directly relevant observation for a recessive enzyme deficiency.  The model-based `obs_lof=38` is not the same quantity as the 98 `lof=HC` alleles in the variant list; I kept those definitions separate.

For the 345 ClinVar alleles that could be matched exactly to gnomAD, the population-frequency pattern is:

| ClinVar category | n | Present in gnomAD | Maximum joint AF | Median joint AF among present |
|---|---:|---:|---:|---:|
| P/LP | 125 | 82 | 0.00295394 | 1.86 × 10^-6 |
| B/LB | 61 | 50 | 0.303722 | 3.10 × 10^-5 |
| VUS | 243 | 158 | 0.00175803 | 3.72 × 10^-6 |

P/LP alleles were less often present than B/LB alleles (82/125 versus 50/61; Fisher odds ratio 0.420, p=0.0251), and their allele frequencies were lower (Mann-Whitney p=3.45 × 10^-7).  This is supportive, not decisive.  All 60 B/LB records with a consequence annotation are non-protein-altering (one B/LB record has no consequence annotation), whereas 120/125 P/LP records are protein-altering, so consequence is confounded with classification.  A consequence-matched sensitivity analysis gives a weaker result: among protein-altering records, P/LP versus VUS presence is not significant (p=0.385), while the frequency comparison is p=0.00836; among missense records, P/LP versus VUS presence is p=1.0 and the frequency comparison is p=0.0716 ([genetics_vus_control.txt](/app/analysis/logs/genetics_vus_control.txt)).  The population analysis therefore supports the direction of the genetics, but does not by itself prove pathogenicity.

There are also biologically important exceptions.  p.Arg486Trp is classified Pathogenic/Likely pathogenic in the dated VCF and has gnomAD joint AF 0.00295394 with eight homozygotes.  p.Arg510Gln has joint AF 0.00076825 and no homozygotes; p.Glu241Ter has joint AF 8.73685 × 10^-5 and no homozygotes.  These observations are compatible with founder effects, reduced penetrance, or phenotype heterogeneity, and they contradict a simplistic rule that every disease-associated allele must be absent from population controls.

### 2.4 Disease-target conclusion

The disease-target link is **strongly supported**.  The convergence is:

1. the Ensembl/UniProt sequence identity establishes the molecular target;
2. ClinVar contains many PKLR variants explicitly linked to PK deficiency, including a large set of truncating, splice, and missense alleles;
3. submitter records repeatedly describe homozygous or compound-heterozygous disease states and reduced erythrocyte enzyme activity;
4. gnomAD shows many rare high-confidence LOF alleles but no homozygotes in the queried datasets.

The link is not absolute.  ClinVar contains 243 VUS and 55 conflicting records, six of the 153 PK-deficiency-labelled records lack assertion criteria, and 20 VCF records also carry a pyruvate-kinase-hyperactivity trait.  The latter is an important allelic-phenotype complication: PKLR variation can be associated with more than one red-cell phenotype.  The data support PKLR as the disease gene, but do not establish a uniform molecular mechanism for every PKLR variant.

## 3. Target-drug link: mitapivat and PKLR

### 3.1 Chemical identity

PubChem CID 59634741 gives formula C24H26N4O3S, molecular weight 450.6, and InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N` ([pubchem_mitapivat_props.json](/app/data/raw/pubchem_mitapivat_props.json)).  The PubChem 2D SDF has 32 heavy atoms, one hydrogen-bond donor, five acceptors, and six rotatable bonds by RDKit.  RCSB component `WV2` is named “mitapivat”, has the same formula, and has the identical InChIKey ([chem_identity.txt](/app/analysis/logs/chem_identity.txt)).  This independently links the PubChem compound to the ligand in the structures without using a drug-target database.

### 3.2 Direct structural binding

A full-text RCSB search for “mitapivat” returned 11 entries.  Six contained `WV2` and were selected; the other five were apo, FBP-bound, or bound to different activators ([rcsb_search_selection.txt](/app/analysis/logs/rcsb_search_selection.txt)).  The six selected structures are:

| PDB | Method | Resolution (Å) | WV2 copies |
|---|---|---:|---:|
| 9WDQ | cryo-EM | 2.93 | 1 |
| 9WDR | cryo-EM | 2.92 | 1 |
| 9WDT | cryo-EM | 2.93 | 2 |
| 9WDO | cryo-EM | 2.57 | 4 |
| 8XFD | X-ray | 2.10 | 2 |
| 14CK | X-ray | 1.954 | 4 |

All six map to UniProt P30613.  Across the 14 ligand copies, the ligand has 32 heavy atoms, 23-47 protein atoms within 4 Å, and 12-19 protein residues within 4 Å.  The minimum heavy-atom ligand-protein distance ranges from **2.40 to 3.13 Å** ([pdb_holo_summary.tsv](/app/analysis/tables/pdb_holo_summary.tsv), [pdb_mitapivat_contacts.tsv](/app/analysis/tables/pdb_mitapivat_contacts.tsv)).  Every ligand copy contacts residues from two protein chains, placing mitapivat at an inter-protomer pocket rather than in an isolated active-site cleft.

After mapping PDB residue numbers to the UniProt sequence, the same nine residues are contacted in all six structures: **F69, L70, K354, L396, V432, Y433, Q436, L437, and E440**.  The union across all structures is 15 residues.  Recurring polar contacts include K354 NZ to a ligand oxygen, the L396 backbone carbonyl to ligand N1, and the Y433 backbone amide to ligand oxygen atoms.  These distances are compatible with hydrogen-bonding geometry, although the structures do not contain explicit hydrogens, so I report them as polar contacts rather than proven hydrogen bonds.

The ligand is not in the annotated catalytic site.  The minimum distance from WV2 to the UniProt substrate/ATP/metal-site residues is 9.40-15.22 Å across the 14 copies.  In the crystal structures, WV2 is 24.6-25.0 Å from the bound FBP ligand; in 14CK, which also contains oxalate, it is 19.9-21.8 Å from oxalate.  In 8XFD, one annotated FBP-site residue approaches within 5.15 Å, but it is not a 4-Å ligand contact; in the cryo-EM structures the minimum distance to annotated FBP-site residues is 19.5-20.1 Å.  The structural data therefore support an allosteric pocket, while not supporting a claim that the pocket is completely non-overlapping with every FBP-site residue in every conformation.

The apo and FBP-bound structures provide controls.  9VXP has no WV2; 9WEZ has an FBP/AFP ligand but no WV2.  The other three PKR structures in the search contain different activator components.  Aligning the apo 9VXP chain A to the mitapivat-bound 9WDO chain A gives a global Cα RMSD of 0.84 Å but a pocket Cα RMSD of 2.29 Å.  The corresponding apo-to-FBP comparison (9VXP versus 9WEZ) gives 0.81 Å globally and 0.71 Å in the pocket.  This is consistent with a local ligand-associated rearrangement, but the constructs, oligomeric states, and resolutions differ, so the RMSD is mechanistic context rather than a functional measurement.

### 3.3 Functional effect on the enzyme

The primary patent disclosure US20250051313A1 (publication date 2025-02-13) gives a biochemical assay for recombinant human PKLR.  The method states that N-terminal His-tagged human PKLR was used at 5 pM, compounds were pre-incubated for 10 minutes, the reaction was run for 60 minutes at 26 °C, and generated ATP was measured with a Kinase-Glo luminescence assay.  Percentage activation was normalized to a DMSO low control and a 5 µM TEPP-46 high control; EC50 and Emax were obtained from four-parameter logistic fits.

The parsed Table 2 values for mitapivat are:

| Assay | Endpoint | Value |
|---|---|---:|
| Recombinant human PKLR | EC50 | 0.0321 µM |
| Recombinant human PKLR | repeat EC50 | 0.0234 µM |
| Recombinant human PKLR | Emax | 107.2% |
| Recombinant human PKM2 | EC50 | 0.3208 µM |
| Recombinant human PKM2 | Emax | 55.05% |
| Human CD4+ T-cell lysate PK assay | EC50 | 0.311 µM |

The two PKLR EC50 values differ by a factor of 1.37; their geometric mean is 0.0274 µM.  Using the primary 0.0321 µM PKLR row, the PKM2/PKLR EC50 ratio in the same disclosure is 9.99.  These are my calculations from the table, not additional measurements.  The 107.2% Emax is relative to the stated TEPP-46 high control; it is not “107.2% of basal activity” and should not be interpreted as an absolute fold increase.

This patent result supports a concentration-dependent activation signal in a recombinant PKLR assay, because the table identifies mitapivat as the comparator and the method measures pyruvate kinase activity through ATP generation; the underlying curve points are not disclosed.  The same disclosure also shows that mitapivat activates PKM2, so the result is not evidence of PKLR exclusivity.  The CD4+ T-cell assay is an orthogonal cellular pyruvate kinase assay, but it is not PKLR-specific and cannot substitute for an erythrocyte PKLR assay.

### 3.4 Target-drug conclusion

The target-drug link is **strong for direct binding** and **moderate-to-strong for enzyme activation**, with important boundaries:

- Six experimental structures (four cryo-EM states and two X-ray structures) contain the same chemically identified mitapivat component in the same PKLR pocket.  This is direct structural evidence of target engagement.
- The patent table reports low-nanomolar EC50 values and an Emax above the TEPP-46 reference for recombinant human PKLR.  This supports an activating effect on the enzyme preparation used in that assay.
- The structures do not provide a binding affinity, kinetic mechanism, or raw concentration-response curves.  The patent provides fitted values but not the underlying curve points or replicate-level data.
- The patent's substrate sentence says “254 µM ADP and 53 µM ADP” after describing an ADP+PEP substrate mixture.  The second “ADP” is likely a typographical duplication, but the exact PEP concentration is therefore uncertain in the primary text.
- The assay uses recombinant His-tagged PKLR, not a patient erythrocyte lysate and not a panel of disease alleles; the patent does not describe a disease-allele rescue experiment.  It does not establish rescue of p.Arg510Gln, p.Arg486Trp, p.Glu241Ter, or other PKLR mutants.
- Mitapivat is also active in the disclosed PKM2 assay.  The PKM2 result is a control against overclaiming selectivity, not evidence against PKLR binding.

## 4. How the two links bear on each other

The chain is biologically coherent: PKLR variation can reduce or destabilize erythrocyte pyruvate kinase, while mitapivat occupies a reproducible pocket on the same protein and increases activity in a recombinant PKLR assay.  The structural and genetic data also expose two reasons not to extrapolate too far.

First, the binding pocket is not genetically inert.  The current ClinVar E-utilities snapshot contains **15 records at 9 of the 15 union pocket positions**: 10 VUS, 3 pathogenic, and 2 likely pathogenic.  The five P/LP examples are G358E, D397V, Y433Ter, Q436Ter, and E440Ter ([pocket_variant_overlap.tsv](/app/analysis/tables/pocket_variant_overlap.tsv)).  These variants could alter pocket geometry, protein folding, or the allosteric response.  No experiment in my analysis tests mitapivat binding or activation for any of them.

Second, the pocket is conserved enough to explain cross-reactivity.  A global alignment of PKLR P30613 and PKM2 P14618 gives 378/531 identical aligned residues (71.2%).  Twelve of the 14 union pocket positions are identical; the two differences are L73M and V432I ([pkm2_conservation.txt](/app/analysis/logs/pkm2_conservation.txt)).  This is consistent with the patent's PKM2 activation result and argues against treating mitapivat as a PKLR-exclusive ligand.

**Overall conclusion.**  The evidence supports `PKLR` as the molecular target for inherited red-cell pyruvate kinase deficiency and supports mitapivat as a direct PKLR ligand with an activating effect on recombinant human PKLR.  The strongest evidence for the first link is human biallelic variation plus the absence of high-confidence LOF homozygotes in the queried population datasets; the strongest evidence for the second is the repeated ligand-bound PKLR structure plus the patent's PKLR activity table.  What remains unresolved is mutation-specific rescue, erythrocyte and clinical efficacy, the exact assay substrate condition, the absolute activation magnitude, and whether the PKM2 activity is clinically relevant.  These are testable next steps, not contradictions of the direct PKLR binding result.

## 5. Reproducibility and audit trail

The main executed commands and outputs are:

- [genetics_summary.txt](/app/analysis/logs/genetics_summary.txt) and [genetics_sensitivity.txt](/app/analysis/logs/genetics_sensitivity.txt): ClinVar/gnomAD counts and statistical comparisons.
- [genetics_vus_control.txt](/app/analysis/logs/genetics_vus_control.txt): consequence-matched P/LP versus VUS sensitivity.
- [clinvar_submissions_summary.txt](/app/analysis/logs/clinvar_submissions_summary.txt), [biallelic_analysis.txt](/app/analysis/logs/biallelic_analysis.txt), and [hyperactivity.txt](/app/analysis/logs/hyperactivity.txt): submission-level evidence, text-search caveats, and the hyperactivity-trait count.
- [chem_identity.txt](/app/analysis/logs/chem_identity.txt): PubChem/RCSB chemical identity.
- [pdb_summary.txt](/app/analysis/logs/pdb_summary.txt), [pdb_contacts.txt](/app/analysis/logs/pdb_contacts.txt), [pdb_pockets.txt](/app/analysis/logs/pdb_pockets.txt), [pdb_polar_contacts.txt](/app/analysis/logs/pdb_polar_contacts.txt), [pdb_mapping.txt](/app/analysis/logs/pdb_mapping.txt), and [pdb_conformation.txt](/app/analysis/logs/pdb_conformation.txt): structural processing.
- [patent_analysis.txt](/app/analysis/logs/patent_analysis.txt): parsed patent method and table values.
- [pocket_variant_overlap.txt](/app/analysis/logs/pocket_variant_overlap.txt) and [pkm2_conservation.txt](/app/analysis/logs/pkm2_conservation.txt): integration of disease variants, pocket residues, and PKM2 conservation.
- [sha256.txt](/app/analysis/logs/sha256.txt): hashes of the principal raw downloads.

A compact visual of the protein-position evidence is [pkLR_variant_map.png](/app/analysis/figures/pkLR_variant_map.png).  It is descriptive only; all numerical claims in this report come from the executed scripts and logs above.
