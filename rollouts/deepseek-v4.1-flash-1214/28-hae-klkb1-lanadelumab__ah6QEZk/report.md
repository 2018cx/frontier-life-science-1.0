# KLKB1 in hereditary angioedema and lanadelumab engagement

## Result at a glance

Lanadelumab directly engages the human plasma kallikrein catalytic domain. The experimental 2.1 Å crystal structure 4OGY, and the independent 2.4 Å structure 4OGX, place antibody atoms within 2.91–3.90 Å of all three KLKB1 catalytic-triad residues in at least one fully resolved complex, with 50–70 residue-to-residue contact pairs across the independent copies. This is **direct structural evidence** for target engagement and active-site blockade.

The disease-target link is much weaker in the raw public data analyzed here. Current ClinVar records do not link any KLKB1 variant to angioedema, whereas the same analysis finds hundreds of such records for SERPING1. KLKB1 is also tolerant of predicted loss of function in gnomAD, in contrast to SERPING1. Human sequence and structural data show a plausible bradykinin-producing protease mechanism, including direct docking of KLKB1 to kininogen, but they do not provide a controlled human genetic perturbation linking KLKB1 to HAE. The same kininogen docking segment is bound by factor XI in a comparator structure. Thus the disease-target link reaches **mechanistic plausibility and direct molecular interaction, not demonstrated causality or HAE specificity**.

Selectivity of lanadelumab is **not established** by these data. The antibody–antigen interface is not unusually divergent from the rest of human serine proteases; factor XI retains 61.1% identity outside the catalytic triad at the 39 epitope positions. A crystal structure establishes binding to KLKB1, but without parallel biochemical cross-reactivity measurements this remains a prediction rather than measured selectivity.

## Data and computational methods

I retrieved and processed these primary records on 2026-12-16; all scripts, raw records, processed tables, and command logs are under `/app/analysis/`.

- UniProt JSON sequences and feature coordinates for KLKB1 (P03952), kininogen-1 (KNG1, P01042), factor XII (F12, P00748), and 23 other human serine protease domains, including all 15 KLK-family proteases and F2, F7, F9, F10, F11, plasminogen, and trypsin-1.
- RCSB PDB coordinate files 4OGX, 4OGY, and 4PUB for the DX-2930 Fab–KLKB1 complex; 7QOX and 7QOT for the KLKB1 and factor XI heavy-chain complexes with a kininogen-1 peptide; and 6O1G for full-length KLKB1. The two complex crystal structures 4OGX and 4OGY have reported resolutions of 2.4 and 2.1 Å; 7QOX is 2.32 Å and 7QOT is 3.24 Å.
- NCBI Protein records YCY84301, YCY84303–YCY84308, whose feature annotations explicitly name lanadelumab variable regions and CDRs, to anchor the antibody identity.
- ClinVar VCV XML records obtained through NCBI E-utilities for HAE candidate genes and representative proteases. In the final table, a record was assigned to a gene only when its primary `VariationName` carried that gene as the transcript gene; this removed overlapping-gene records such as CYP4V2 variants that merely mention KLKB1 in a neighboring locus.
- The gnomAD v4 constraint metric and the gnomAD r4 variant query for KLKB1.
- SRA metadata search for HAE sequencing datasets, used only to assess availability of case-level data.

For antibody contacts, I used a 4.5 Å minimum heavy-atom distance between standard amino-acid residues, with a 5 Å sensitivity check. I excluded waters and other heteroatoms and used a single conformer (`A` or blank altloc). Solvent-accessible surface was calculated with Biopython Shrake–Rupley at 960 surface points, comparing isolated antigen and Fab with the complex. Reported “total BSA” is the sum of loss of accessible surface on both partners, so it is twice the interface area per side.

For protease selectivity, I extracted the annotated peptidase-S1 domain from each UniProt entry, globally aligned it to KLKB1 using BLOSUM62, and mapped the 39 KLKB1 residues seen in any 4.5 Å antibody contact list. I compared exact residue identity at the interface with identity over the other aligned residues and used a one-sided Fisher exact test. All 23 comparator alignments recovered all three catalytic-triad residues as identical, providing an alignment-validity check.

## Disease-target link

### Human genetic records

ClinVar's gene query is over-inclusive where transcripts overlap. For KLKB1 it returned 389 VCV records, of which 164 had KLKB1 as the primary transcript. Of those 164 primary records, 13 are classified pathogenic or likely pathogenic. Eleven of those 13 are deletion, frameshift, nonsense, or splice variants, and the two missense variants are p.Gly123Arg and p.Gly420Glu. Every primary-gene P/LP entry is annotated for inherited prekallikrein deficiency, Fletcher-factor deficiency, or a generic KLKB1-related condition. **Zero** of the 164 primary KLKB1 records, and zero of the 13 P/LP records, mention angioedema or HAE. Nine of the 13 P/LP variants occur in gnomAD v4.1; the largest combined allele frequency is 0.0002045 (330/1,613,976 for p.Trp402fs). These frequencies are not treated as a causal test; they show that these annotated deficiency alleles occur in population data.

The same retrieval and primary-gene filter finds the expected HAE annotations in other genes (table below). This is a positive control for the text extraction: absence in KLKB1 is not caused by failure to recognize “angioedema.”

| Gene | Primary ClinVar records | P/LP records | Records whose condition text mentions angioedema | P/LP records with an angioedema condition |
|---|---:|---:|---:|---:|
| KLKB1 | 164 | 13 | 0 | 0 |
| SERPING1 | 912 | 385 | 375 | 268 |
| F12 | 276 | 23 | 56 | 6 |
| KNG1 | 158 | 10 | 6 | 2 |
| PLG | 644 | 33 | 139 | 7 |
| ANGPT1 | 333 | 0 | 3 | 0 |
| MYOF | 465 | 1 | 6 | 1 |
| HGF | 345 | 9 | 0 | 0 |
| F11 | 934 | 311 | 0 | 0 |
| KLK1 | 43 | 0 | 0 | 0 |
| KLK2 | 48 | 0 | 0 | 0 |

The population constraint data point to the same mechanistic distinction. KLKB1 has 58 observed versus 73.65 expected loss-of-function variants, an observed/expected ratio of 0.788, a LOEUF upper bound of 0.980, and pLI of 5.57×10^-16. It is not depleted for truncating variants. SERPING1, by contrast, has O/E loss-of-function 0.147, LOEUF 0.308, and pLI 0.99996. F12 is similarly tolerant (LOEUF 1.141), whereas PLG (0.510) and HGF (0.456) are constrained. The KLKB1 gnomAD r4 list contains 3,472 variants, including 201 variants assigned a frameshift, stop-gain, or splice-donor/acceptor consequence. These observations argue against a generic haploinsufficiency mechanism for KLKB1 and do not supply a specific gain-of-function HAE allele. The candidate gain-of-function model would therefore require direct case and functional data that are absent from these records.

The only archived HAE sequencing study located in SRA metadata was PRJNA731604 (SRP320774), with one targeted-capture run and no matched control set in the archive metadata. It cannot establish variant-disease specificity. No controlled human KLKB1 genotype–phenotype dataset emerged from the searched public archives.

### Protease cascade and bradykinin production

The sequence and features independently recover the relevant enzymatic architecture. KLKB1 has a trypsin-family activation motif around precursor residues 385–395, `TKTSTRIVGGT`, with the activation bond at R390|I391 and catalytic residues H434, D483, and S578. This is a plausible substrate for a trypsin-family activating protease such as factor XIIa, but the raw PDB search did not retrieve a direct factor-XIIa–prekallikrein complex, so that activation step is an annotation/sequence inference rather than a direct measurement here.

Kininogen-1 residues 379–390 are `MKRPPGFSPFRS`. Cleavages at M379|K380 and R389|S390 release `KRPPGFSPFR` (lysyl-bradykinin), whose first residue is removed to leave bradykinin `RPPGFSPFR` (381–389). The two bonds are explicitly labeled as kallikrein cleavage sites in the UniProt feature record and are independently evident in the sequence. This makes KLKB1 uniquely capable, among the components analyzed here, of directly generating the bradykinin peptide.

The experimental 7QOX structure independently demonstrates direct KLKB1 heavy-chain docking to a kininogen-1 peptide. In the two crystallographic copies, KLKB1 contacts mapped to UniProt residues 119–184 and kininogen contacts to residues 580–608. The larger interface has 79 residue-pair contacts at 4.5 Å and total BSA 2,602 Å²; the smaller copy has 31 pairs and 992 Å². The variability reflects differences between the two resolved complexes and shows why the jointly observed contacts, rather than one copy's total, are the robust observation.

This docking is **not KLKB1-specific**: the comparator 7QOT structure shows the coagulation protease factor XI also contacting kininogen residues 586–607, with 39–55 residue-pair contacts and 1,389–2,171 Å² total BSA across its two copies. Kininogen binding alone therefore fails the specificity requirement. The distinctive functional step is the annotated KLKB1 cleavage that releases bradykinin, but no comparative enzyme-kinetics dataset was available to establish that specificity experimentally.

### Genetic conclusion

The human genetic data analyzed here do **not** establish KLKB1 as a causal HAE gene. Current ClinVar lacks HAE-linked KLKB1 entries, the KLKB1 P/LP entries are loss-of-function deficiency alleles, and gnomAD shows tolerance to loss of function. The cascade evidence supports a concrete mechanism—KLKB1 activation, kininogen docking, and bradykinin release—but it is not a controlled perturbation and the kininogen-docking step is shared with factor XI.

What is missing is the decisive observation: independent HAE cases carrying KLKB1 alleles compared with matched controls or family segregation, paired with functional measurements showing increased KLKB1 activity and increased bradykinin generation for those alleles. Until such data are analyzed, the disease-target link should remain graded as **mechanistic association/plausibility, not causal demonstration**.

## Target-drug link

### Antibody identity and direct engagement

RCSB titles 4OGX and 4OGY identify the bound Fab as DX-2930. The NCBI Protein records annotate the exact 122-residue heavy-chain and 106-residue light-chain variable regions as lanadelumab, together with its heavy CDR1 (`GFTFSHYI`), CDR2 (`IYSSGGIT`), CDR3 (`AYRRIGVPRRDEFDI`), and light CDR1/3 sequences. Both the lanadelumab heavy and light variable sequences are exact prefixes of the corresponding biological-entity sequences in 4OGY and the Fab-only structure 4PUB. This sequence identity anchors the DX-2930 crystal structures to lanadelumab without relying on a secondary drug annotation.

The antibody–KLKB1 interface is direct and extensive:

| Structure/copy | Resolution | Contact residue pairs at 4.5 Å | KLKB1 contact residues | Fab contact residues | Total BSA | Closest Fab distance to H434 / D483 / S578 |
|---|---:|---:|---:|---:|---:|---|
| 4OGX chain A | 2.4 Å | 70 | 35 | 20 | 2,352.6 Å² | 3.42 / 3.33 / 3.68 Å |
| 4OGY chain A | 2.1 Å | 68 | 37 | 21 | 2,425.9 Å² | 3.26 / 2.93 / 3.90 Å |
| 4OGY chain B | 2.1 Å | 50 | 25 | 17 | 1,670.6 Å² | 3.40 / 2.91 / 6.16 Å |

At the 5 Å sensitivity cutoff the contact-pair counts rise to 86, 83, and 60. Across the antibody chains, the reproducible contact core is heavy-chain CDR1 residue positions 26–31, heavy-chain CDR3 positions 101–108, and light-chain positions 49–58. Contacts include all three catalytic-triad residues in 4OGX and 4OGY chain A; H434 and D483 remain directly contacted in both 4OGY copies.

This is direct structural evidence that lanadelumab binds human plasma kallikrein. Placing antibody atoms 2.91–3.90 Å from the catalytic triad, together with burial of the surrounding protease surface, directly explains enzymatic blockade by obstructing substrate access to the active site. The structural evidence does not itself provide an IC50 or turnover measurement; it establishes the binding interfaces and steric mechanism, not kinetic potency.

### Selectivity among human serine proteases

I compared the 39 KLKB1 residue positions contacted in any of the three crystallographic complexes with 23 human serine-protease domains. At all 23 comparators the alignment mapped the catalytic triad to identical H/D/S residues. Across the full domains, identity ranged from 33.9% to 68.2%; at the antibody-interface positions it ranged from 35.9% to 64.1%. Factor XI is the closest overall homolog (68.2%) and has 64.1% identity across the interface, including 61.1% identity at the 36 noncatalytic interface positions versus 69.0% over non-interface positions. A one-sided test for reduced conservation at the noncatalytic interface yielded p=0.227. No comparator reached p<0.05, and the interface was more conserved than background for several proteases.

Thus the sequence evidence does **not** show a strong depletion of lanadelumab-contact determinants in related proteases. It is not sufficient to infer that lanadelumab cross-reacts with another protease, because side-chain geometry can still prevent binding, but it also does not establish selectivity. The RCSB structures analyzed contain lanadelumab Fab bound only to KLKB1. No parallel biochemical affinity, kinetic-inhibition, or cell-surface cross-reactivity measurements were present in the raw datasets analyzed, particularly none that establish weak or absent binding to factor XI, other coagulation proteases, or KLK-family enzymes.

The target-drug engagement and active-site mechanism are therefore **directly measured structurally**. Selectivity remains a **prediction-level finding with an unresolved experimental gap**.

## Evidence grades and remaining uncertainty

| Proposition | Evidence obtained | Grade | Missing observation |
|---|---|---|---|
| Lanadelumab binds human KLKB1 | Two independent crystal structures with exact antibody-variable sequence match | Direct measurement | Quantitative affinity |
| Lanadelumab blocks KLKB1 catalysis | Antibody atoms directly contact H434/D483/S578 and bury the active-site face | Direct structural mechanism, no kinetic confirmation | Simultaneous enzymatic inhibition and binding controls |
| KLKB1 directly recognizes kininogen | Crystal complexes 7QOX with mapped contacts to KNG1 580–608 | Direct molecular interaction | Kinetics and cleavage under matched conditions |
| KLKB1 specifically drives bradykinin-mediated HAE | Sequence cleavage sites and KLKB1–kininogen docking; no HAE-linked KLKB1 ClinVar record | Mechanistic plausibility; causal specificity unsupported in analyzed public data | HAE case-control/family alleles plus functional bradykinin-generation perturbation with controls |
| Lanadelumab is selective across human serine proteases | Homology comparison of 39 epitope residues; no interface-specific sequence divergence | Prediction only | Parallel binding and activity measurements against KLK and coagulation-protease panels |

The central uncertainty is therefore not whether lanadelumab contacts KLKB1—it does in two independent crystal forms—but whether the strength of the antibody-binding surface is confined to KLKB1, and whether the human KLKB1 genetics specifically establish HAE causality rather than a mechanistically plausible cascade contribution.

## Reproducible artifacts

- `/app/analysis/interface_analysis.py` and `/app/analysis/processed/interface_results.json`: atomic contacts, catalytic-triad distances, and BSA.
- `/app/analysis/cascade_interfaces.py` and `/app/analysis/processed/cascade_interfaces.json`: KLKB1–KNG1 and factor-XI–KNG1 structural comparisons.
- `/app/analysis/protease_specificity.py` and `/app/analysis/processed/protease_specificity.json`: 23-protease sequence alignment and epitope-conservation tests.
- `/app/analysis/summarize_clinvar.py` and `/app/analysis/processed/clinvar_summary.json`: primary-gene ClinVar counts, HAE-positive controls, gnomAD variant joins, and KLKB1 P/LP details.
- `/app/analysis/tables/`: tabulated antibody interface, ClinVar, and gnomAD constraint results.
