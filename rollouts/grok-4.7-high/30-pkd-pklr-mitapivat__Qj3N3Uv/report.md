# PKLR, red-cell pyruvate kinase deficiency, and mitapivat

Two links were tested separately from primary records, coordinates, and population genotypes. The disease–target link is supported by the gene’s red-cell expression, by loss-of-function and missense variation concentrated on the catalytic machinery, and by mutant crystal structures that still fold and still bind the metal and a substrate analog. The target–drug link is a direct physical interaction: the compound named mitapivat in PubChem is the ligand built into PDB 8XFD, bound at a subunit interface of PKLR, away from the active site. The structure shows where it binds. It does not show whether binding raises, lowers, or leaves unchanged the catalytic rate.

Numbering below is the 574-residue R-type protein, UniProt P30613 and RefSeq NP_000289.1, which is the protein product of the MANE Select transcript NM_000298.6 / ENST00000342741. The liver L-type isoform is the same chain after residues 1–33 are replaced by a Met-Glu dipeptide, so L-type residue *n* ≥ 3 is R-type residue *n* + 31.

## Data and processing

Protein identity and the curated natural-variant list came from the reviewed UniProt record P30613 (574 amino acids, gene PKLR, synonyms PK1 and PKL). The canonical and L-type translations were checked against Ensembl proteins ENSP00000339933 (574 aa) and ENSP00000376214 (543 aa). NP_000289.1, fetched from NCBI as the protein linked to NM_000298.6, matched P30613 exactly.

Variation came from two places. ClinVar was queried for `PKLR[gene]` (513 records returned by the search). ESummary JSON was retrieved for the first 500 identifiers. Protein changes in titles use NM_000298.6 numbering; every parsed missense reference amino acid matched P30613 (285/285). Population counts came from the gnomAD r2.1.1 exome sites VCF for GRCh37 chromosome 1, sliced with pysam to the Ensembl GRCh37 liftover of the PKLR locus, 1:155259056–155271234 (1,014 site records). Coding consequences were assigned locally. GRCh37 exons of ENST00000342741 and the Ensembl CDS were used to build a genomic-to-codon map on the minus strand. The translated CDS matches P30613 and ends in a stop (1,725 bp, 575 codons). All 517 coding SNVs in the slice had a reference base consistent with that CDS.

Expression came from the Human Protein Atlas consensus tissue table (`rna_tissue_consensus.tsv`, 51 tissues) and single-cell type table (`rna_single_cell_type.tsv`, 155 cell types), restricted to ENSG00000143627.

Structures were the PDBe/RCSB mmCIF files for the P30613 entries, plus the ideal SDF of chemical component WV2 and the PubChem 2D/3D SDF of CID 59634741. Ligand identity was compared with RDKit (InChIKey and mutual substructure match). Distances are heavy-atom distances after mapping L-type `label_seq_id` onto R-type numbering. Chain pairing between 8XFD and 2VGB was fixed by rigid superposition, because the author chain names do not describe the same interface. Statistics used Fisher exact tests (one-sided, greater) and Mann–Whitney tests as implemented in SciPy. The reproducible identity and mapping check is `/app/analysis/rebuild_evidence.py`.

## Disease to target

### What the enzyme is

P30613 is annotated as pyruvate kinase PKLR, EC 2.7.1.40, a homotetramer that interconverts phosphoenolpyruvate and pyruvate with ADP and ATP. The same record lists Mg2+/Mn2+ and K+ as cofactors, and fructose 1,6-bisphosphate as an allosteric activator at residues 475, 525, 532, and 559. Those annotations are sequence-feature statements. The crystal structures test them. In 8XFD the magnesium ion on each chain sits 2.19 Å from Glu315 OE1 and 2.30 Å from Asp339 OD2. In 2VGB, the erythrocyte tetramer, each manganese ion is 1.52–1.75 Å from Glu315 OE2 and 1.72–1.87 Å from Asp339 OD2, and 1.97–2.15 Å from the bound substrate analog 2-phosphoglycolate. Fructose 1,6-bisphosphate is bound at the annotated C-terminal site in both crystals. So the catalytic and allosteric sites on this polypeptide are not only labels; they are occupied in the experimental coordinates.

### Where the protein is made

In the HPA consensus RNA table, PKLR is strongly tissue-biased. Across 51 tissues the specificity index tau is 0.985. Liver is 86.5 nTPM (56.9% of the gene’s tissue sum), kidney 23.5 (15.5%), bone marrow 18.4 (12.1%). Those three tissues are 84.5% of the summed signal. Liver is 3.7-fold the kidney value. In the single-cell table, tau is 0.997 across 155 cell types. Erythrocyte progenitors are 53.7 nCPM, 69.6% of the gene’s single-cell sum and 4.7-fold the next cell type (proximal tubule cells, 11.5). Hepatocytes are only 0.5 nCPM in that table, and mature erythrocytes are 0.0, which is the pattern expected if the mRNA is present in erythroid precursors and the polypeptide, not the transcript, persists in circulating red cells. The liver signal is real and matches the L isoform encoded by the same gene. The single-cell peak is erythroid, not a generic blood or immune signal: the HPA blood-lineage summary for this gene is “not detected” in immune cells.

This places the gene in the two tissues that use the R and L polypeptides. It does not by itself prove that loss of the red-cell enzyme causes hemolytic anemia.

### Germline variation

Of 108 UniProt natural variants on P30613, 106 are annotated to congenital non-spherocytic hemolytic anemia 2 (CNSHA2), one (Gly37Glu) to pyruvate kinase hyperactivity, and one (Val506Ile) is a polymorphism without that disease tag. One hundred and four are single-residue substitutions whose reference amino acid matches the sequence. The rest are short or undefined changes, including an in-frame interval at 48–53.

ClinVar, on the 500 records actually downloaded, is broader than that curated list and is not restricted to a disease assertion:

| Coarse germline class | Records |
| --- | ---: |
| Pathogenic, likely pathogenic, or the combined P/LP label | 135 |
| Uncertain significance | 246 |
| Benign or likely benign | 61 |
| Conflicting | 55 |
| Empty | 3 |

Only 43 of the 135 P/LP records are explicitly attached to the trait “Deficiency of pyruvate kinase.” Another 16 records mention pyruvate kinase hyperactivity, mostly as uncertain or conflicting. The benign set contains no missense variants at all: 30 intron variants, 27 synonymous variants, and a handful of UTR calls. That is evidence that benign variation is tolerated outside the coding sequence, not a matched missense control.

Among the 135 P/LP records, the molecular consequences are mixed: 53 missense, 25 frameshift, 16 nonsense, 12 splice donor, 6 splice acceptor, plus 20 without a parsed consequence (mostly deletions and copy-number calls). Restricted to the 43 records whose trait is pyruvate kinase deficiency: 22 missense, 7 nonsense, 6 frameshift, 5 splice donor, 1 splice acceptor, 1 in-frame deletion, and 1 synonymous. Nineteen of those 43 are therefore nonsense, frameshift, or splice alleles, which remove or truncate the erythrocyte polypeptide rather than subtly retuning it. No benign or likely-benign record in this download is a nonsense, frameshift, or splice allele.

gnomAD r2.1.1 exomes give the population contrast. In the coding sequence there are 314 PASS missense sites (sum of allele counts 4,042) and 10 PASS stop-gained sites (sum of allele counts 29). The stop alleles are almost all singletons or doubletons; the largest stop count is Glu241Ter, AC 12, AF 4.8×10⁻⁵. No stop-gained homozygote is present. A strict constraint ratio was not calculated, because the expected number of stop alleles depends on mutation rate and sample coverage that this slice does not contain. The qualitative pattern is that truncating alleles are rare and heterozygous, which is what an autosomal-recessive loss-of-function disease looks like in a population sample, and what a common haploinsufficient disease would not.

The same slice corrects a misleading raw allele. The variant at GRCh37 1:155260383 with AF 0.337 (AC 84,394 / AN 250,236, 16,297 homozygotes, rs1052176) is the synonymous change CGG>AGG, Arg569Arg, not Arg569Trp. Arg569Trp itself is AC 4. The common coding picture is therefore not a high-frequency catalytic-site missense. The most frequent PASS missense alleles are Val506Ile (AF 0.00436, AC 1,096, 5 homozygotes), Arg486Trp (AF 0.00305, AC 765, 2 homozygotes), Arg569Gln (AF 0.00106, AC 265, 1 homozygote), and Glu277Lys (AF 0.00069, AC 174, 1 homozygote). Val506Ile is the UniProt polymorphism and is conflicting in ClinVar. Arg486Trp is also conflicting in the ClinVar download even though it is a repeatedly observed disease substitution; its population frequency, including two homozygotes, means it cannot be treated as a private null allele.

### Where disease substitutions sit on the structure

Cα distances were measured on 8XFD, which has 517 of 574 residues ordered. For each residue the distance is the minimum over chains to the nearest ligand heavy atom (mitapivat or fructose 1,6-bisphosphate) or to the magnesium ion.

UniProt CNSHA2 missense positions that are ordered (86 unique positions) are enriched near the catalytic metal and not near fructose 1,6-bisphosphate:

| Site, Cα cutoff | Disease positions | Other ordered positions | Odds ratio | One-sided Fisher *p* |
| --- | ---: | ---: | ---: | ---: |
| Mg ≤ 8 Å | 5/86 | 7/431 | 3.74 | 0.034 |
| Mg ≤ 12 Å | 16/86 | 30/431 | 3.06 | 0.0013 |
| Mitapivat ≤ 8 Å | 6/86 | 16/431 | 1.95 | 0.14 |
| Mitapivat ≤ 12 Å | 15/86 | 50/431 | 1.61 | 0.097 |
| FBP ≤ 8 Å | 6/86 | 22/431 | 1.39 | 0.32 |
| FBP ≤ 12 Å | 10/86 | 52/431 | 0.96 | 0.61 |

The closest CNSHA2 substitutions to the metal include Asp339His (4.95 Å; Asp339 is a metal ligand), Phe287Val (5.4 Å), Glu315Lys (6.1 Å; Glu315 is the other metal ligand), Gly159Val (6.4 Å), and Ala336Ser (6.5 Å). The closest to fructose 1,6-bisphosphate include Gly557Ala (3.1 Å), Thr477Ala (3.6 Å), Arg479His (3.9 Å), and Arg559Gly (4.6 Å). So some disease alleles do hit the allosteric activator site; they are just not enriched once the whole protein is the background. The median Cα–metal distance for these 101 ordered CNSHA2 substitution records is 20.2 Å, against 26.0 Å for all ordered residues to mitapivat and a metal-site background that makes the enrichment specific to the catalytic ion.

ClinVar pathogenic or likely pathogenic missense positions (45 unique ordered positions) agree in direction. Median Cα distance to Mg is 20.0 Å versus 23.3 Å for 138 VUS positions (Mann–Whitney one-sided *p* = 0.013). The fraction within 12 Å of Mg is 8/45 versus 10/138 VUS (OR 2.77, *p* = 0.043) and 8/45 versus 38/472 other ordered residues (OR 2.47, *p* = 0.036). A 5,000-draw permutation of the mean Mg distance gave *p* = 0.0066. The FBP shell is not enriched (6/45 within 12 Å versus 56/472, OR 1.14, *p* = 0.46).

Three erythrocyte mutant crystals make the same point without a statistical model. 2VGF, 2VGG, and 2VGI differ from 2VGB by exactly one substitution each: Thr384Met, Arg479His, and Arg486Trp. All four are tetramers and all four still contain manganese, potassium, 2-phosphoglycolate, and fructose 1,6-bisphosphate. After superposition, whole-chain Cα RMSD versus 2VGB is about 0.35–0.59 Å. Local Cα movement at the substituted residue is sub-ångström and is not larger than the neighboring residues in any consistent way. Metal-to-Glu315 and metal-to-Asp339 distances stay in the 1.5–2.0 Å range in every mutant chain, and the nearest phosphoglycolate atom stays within 2.2 Å. Arg479His, which removes a side chain at the FBP site, still has FBP 3.5–3.7 Å from residue 479 and 2.2–2.9 Å from Arg532. These crystals therefore contradict a model in which the classic alleles unfold the subunit or eject the catalytic metal. They are compatible with a subtler catalytic or stability defect, but the coordinates do not measure activity.

### What this does not establish

The expression data show an erythroid and hepatic gene, not a measured enzyme activity in a patient’s red cells. ClinVar “pathogenic” is a submitted classification; 92 of 135 P/LP records in this download are not even attached to the pyruvate-kinase-deficiency trait string, and several well-known alleles (Arg486Trp, Arg569Trp) are conflicting. The UniProt disease tags are literature-derived assertions, which is why the structural enrichment and the gnomAD rarity of stop alleles were computed independently of those tags. No assay of pyruvate-kinase activity was reanalyzed here. Inheritance is supported by the recessive-looking frequency spectrum, not by a counted pedigree.

## Target to drug

### The molecule is mitapivat

PubChem CID 59634741, title Mitapivat, has formula C24H26N4O3S, molecular weight 450.6, and InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N`. The isomeric SMILES is `C1CC1CN2CCN(CC2)C(=O)C3=CC=C(C=C3)NS(=O)(=O)C4=CC=CC5=C4N=CC=C5`, i.e. N-[4-[4-(cyclopropylmethyl)piperazine-1-carbonyl]phenyl]quinoline-8-sulfonamide. Synonyms deposited on that record include AG-348, AG348, and PKR-IN-1. Those are names, not evidence of activity.

### The same molecule is built into a PKLR crystal

PDB 8XFD is titled as a pyruvate kinase tetramer in complex with mitapivat (MTPV, AG-348). The polymer entity is human PKLR, UniProt P30613 isoform L-type (P30613-2), expressed from a construct whose sequence matches the L isoform, produced in *Escherichia coli*. The crystal is X-ray, 2.10 Å, Rwork 0.232, Rfree 0.265, deposited 2023-12-13. The non-polymer entities are magnesium, fructose 1,6-bisphosphate, water, and chemical component WV2. The component dictionary name for WV2 is mitapivat and its formula is C24H26N4O3S.

The ideal SDF of WV2 was compared with the PubChem structure. Both have formula C24H26N4O3S, the same canonical SMILES `O=C(c1ccc(NS(=O)(=O)c2cccc3cccnc23)cc1)N1CCN(CC2CC2)CC1`, the same InChI, and InChIKey `XAYGBKHKBBXDAK-UHFFFAOYSA-N`. Each molecule is a substructure of the other, and the Morgan fingerprint Tanimoto coefficient is 1.0. Across the 58 PDB entries cross-referenced from P30613, the PDBe ligand-monomer list contains WV2 in exactly one entry, 8XFD. Two copies are present, on chains B and D, 32 heavy atoms each.

This is direct evidence that mitapivat binds purified human PKLR tightly enough to be seen at 2.1 Å. It is not a measured Kd, and the crystal is the L isoform rather than a red-cell-specific R-isoform construct. The ordered body of the two isoforms is the same sequence from R-type residue 34 onward; the mitapivat site mapped below is entirely in that shared region (R69–R440).

### Where it binds

WV2 on chain B makes 19 residues with at least one heavy atom within 4.0 Å, from chains A and B. Mapped to R-type numbering they are:

- Chain A: Phe69, Leu70, Leu73, Lys354, Leu396, Asp397, Val401, Tyr402, Leu406
- Chain B: Phe69, Leu73, Asn361, Leu396, Asp397, Val401, Tyr402, Gln405, Leu406, Glu409

The closest atoms are backbone contacts, not a covalent modification: WV2 atom N1 is 2.42 Å from Leu396 O on chain B, WV2 atom O is 2.85 Å from Tyr433 N on chain B, and WV2 atom O1 is 3.23 Å from Lys354 NZ on chain A. Eighteen ligand–protein atom pairs are within 3.5 Å. The ligand therefore sits in a pocket made by two subunits of the large interface.

It is not in the active site and not in the fructose 1,6-bisphosphate site. The centroid of WV2 on chain B is 28.7 Å from the chain B magnesium and 29.1 Å from the chain A magnesium. The nearest WV2 atom is still 24.6 Å from the nearer magnesium. The nearest approach to any fructose 1,6-bisphosphate atom is 24.6 Å. FBP contacts (Thr475, Arg479, Trp525, Arg532, Arg559 and neighbors) do not overlap the mitapivat contact set. Magnesium contacts are Glu315 and Asp339, also disjoint.

The pocket is already present without mitapivat. Author chain names differ between 8XFD and the unliganded erythrocyte structure 2VGB: the A–B pair that sandwiches WV2 superposes on the 2VGB A–C pair (the large interface, 127 Cα–Cα pairs under 8 Å), not on the small interface. After that matching, 86 pocket-residue Cα pairs that are within 20 Å change by a median of +0.06 Å (maximum absolute change 0.59 Å). All interface Cα pairs under 8 Å change by a median of +0.02 Å. Same-chain distances among the contact residues differ by a mean of 0.10 Å. Tetramer radius of gyration is 40.60 Å in 2VGB and 40.58 Å in 8XFD. So mitapivat occupies a preformed interface cleft. This crystal does not show an induced closure, an active-site rearrangement, or a shift of the FBP site (Thr475–Arg532 Cα distance remains 10.3–10.5 Å).

### The site is used by other synthetic ligands, and not by every PKLR ligand

Domain-corrected superposition puts two unrelated activators in the same cleft. 8TBS chain HVI (the ligand in the erythrocyte structure titled as an AG-946 complex) has a closest heavy atom 0.42 Å from a mitapivat atom and a centroid 3.0 Å away, after superposition on residues 400–560 (RMSD 0.26 Å). Eight of its twelve 4 Å contact residues are shared with mitapivat: 69, 70, 396, 397, 433, 436, 437, 440 (Jaccard 0.67). 7FRV is a domain-B deletion of the liver isoform; after mapping its two sequence segments onto R-type numbering, ligand OD5 (an allosteric modulator in that entry’s title) is 0.61 Å at the nearest atom from mitapivat and shares 8 of 12 contact residues (Jaccard 0.67). The anthraquinone E6K in 5SC8 does not: nearest atom 26.8 Å, contact residues 93, 96, 116, 118 and neighbors, overlap zero. Fructose 1,6-bisphosphate, oxalate, and phosphoglycolate remain at the allosteric or active sites, 20–35 Å away. Binding at the mitapivat interface is therefore a property of this chemotype and of at least two other synthetic ligands, not a generic “anything soaked into PKLR lands here.”

### What binding does not say about function

Nothing in these coordinates measures kcat, Km, or thermostability. Both 8XFD and 2VGB already contain the physiological activator fructose 1,6-bisphosphate, so the mitapivat complex is not an apo-versus-activated comparison. The L-isoform crystal was expressed in *E. coli*, not isolated from erythrocytes. A structural title that calls the ligand an activator was not used as evidence of activation; the activation claim would need a rate or a binding isotherm, which was not reanalyzed here.

Disease missense alleles are not specifically clustered on this pocket once the active site is taken into account. In the raw ClinVar P/LP set, 12 of 45 ordered positions fall within 12 Å of mitapivat versus 53 of 472 other positions (OR 2.87, *p* = 0.0056). That signal shrinks after the metal and FBP neighborhoods are removed, but it does not disappear: 12 of 31 P/LP positions outside a 12 Å shell of either Mg or FBP are still within 12 Å of mitapivat, versus 53 of 378 other such positions (OR 3.87, *p* = 0.0012) and versus 20 of 108 VUS positions in the same shell (OR 2.78, *p* = 0.020). The residues driving it include Asp397, Gly358, Asn393, Ala394, and Arg359. Asp397 is itself a 4 Å contact residue (backbone carbonyl 3.36 Å from the ligand). This is consistent with some pathogenic substitutions touching the drug site. It is not evidence that mitapivat repairs them, and the UniProt CNSHA2 list, which is enriched at the metal (OR 3.06 at 12 Å) but not at the mitapivat site (OR 1.61, *p* = 0.097), shows that the drug pocket is not the main mutational target.

Arg486Trp is the clearest caution. It is 11.4 Å from mitapivat and 13.3 Å from FBP, is present in gnomAD at AF 0.003 with two homozygotes, has a conflicting ClinVar classification in this download, and in 2VGI the substituted tetramer still binds metal, phosphoglycolate, and FBP with sub-ångström global RMSD to wild type. A variant can sit near the pocket, be reported in patients, and still be too common and too structurally quiet to count as a simple loss of the drug site.

## The two links together

The erythrocyte enzyme and the drug target are the same polypeptide. NM_000298.6 encodes P30613, the single-cell RNA peak of that gene is in erythrocyte progenitors, truncating alleles are rare and are classified as pathogenic in pyruvate kinase deficiency, and catalytic-site substitutions are enriched among both the curated hemolytic-anemia variants and ClinVar P/LP missense. Mitapivat, as defined by PubChem CID 59634741, is the WV2 ligand in 8XFD, bound at a preformed A/B interface of that same chain, 25 Å from the catalytic metal and from fructose 1,6-bisphosphate, with the identical interface used by at least one other synthetic activator and not by the anthraquinone series.

The two links meet at a gap. The genetic evidence says that damaging PKLR alleles cause red-cell enzyme deficiency. The crystal says mitapivat binds PKLR at a distance from the broken catalytic machinery. Binding at a remote, preformed site can be the behavior of an activator, an inhibitor, or a silent ligand. These data establish the binding and the disease relationship. They do not establish that mitapivat restores pyruvate-kinase activity, and the mutant structures give no coordinate change that would demonstrate restoration.

## Limits

ClinVar summaries were retrieved for 500 of 513 identifiers, so the class counts can move slightly with the remaining 13. gnomAD r2.1.1 exomes are not the current gnomAD release; the API for release 4 returned HTTP 429 in this session, and the r2.1.1 slice has no per-base coverage, so constraint was not quantified. HPA nTPM and nCPM are processed expression values, not raw reads. Distance cutoffs of 8 and 12 Å are analysis choices; the metal enrichment is present at both, the mitapivat enrichment is cutoff- and background-dependent, and the FBP enrichment is absent at both. Crystal contacts and 2.1 Å resolution limit the hydrogen-bond inventory to heavy-atom distances. No enzyme-kinetics experiment was executed.
