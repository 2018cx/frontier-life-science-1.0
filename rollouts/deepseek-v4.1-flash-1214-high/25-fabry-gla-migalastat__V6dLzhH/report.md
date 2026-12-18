# Rebuilding the evidence for GLA in Fabry disease and engagement by migalastat

## Conclusions and evidence strength

| Link | What the data show | Strength | What is still missing |
|---|---|---|---|
| **Fabry disease → GLA** | GLA carries a large, varied set of individually classified protein-disrupting variants; loss-of-function and missense variation is strongly depleted in the general population; pathogenic missense positions are concentrated around the catalytic pocket and ligand-contact shell, while also occurring throughout the folded enzyme. | **Independent convergence on a causal loss-of-function target.** This is much stronger than an expression association or sequence prediction. | Variant-specific functional perturbations in matched isogenic cells, with catalytic activity, trafficking and stability measured together; individual transmissions or case-control counts to estimate penetrance. A minority of ClinVar pathogenic missense substitutions occur at nonzero frequency in gnomAD, so penetrance and old classifications need variant-level evaluation. |
| **Migalastat → human GLA** | The chemically verified migalastat ligand DGJ is present in two experimental structures of human GLA, with reproducible pose and a defined active-site contact network. An independent D170A structure retains the ligand although one polar contact is lost. | **Direct measurement of binding**, from X-ray crystallography. | No equilibrium affinity or kinetics were calculated here. A Kd/Ki and concentration-response measurement would establish potency; crystallization alone does not. |
| **Conformational consequence** | Apo and DGJ-bound human GLA superpose closely; the DGJ pocket is largely preformed in the apo structure. | **Direct structural comparison.** | The apo structure is lower resolution and the WT bound and apo structures are in different crystal forms. A matched-condition WT apo/bound comparison or solution dynamics is needed to turn this snapshot into a quantitative binding-induced conformational effect. |
| **Selectivity among human glycosidases** | DGJ is also found in experimental complexes of human GLB1, NAGA and MYORG, with extensive residue contacts in every complex. | **Direct evidence of cross-engagement; no measured selectivity.** Exclusivity is contradicted. | Side-by-side Kd/Ki/IC50 and intracellular occupancy for human GLA and related glycosidases under matched conditions. Different crystallization conditions do not show that affinities are equal or that selectivity is absent. |

The target–drug link is therefore direct and strong. The selectivity component is the clear limit: the structures prove that migalastat can fit and contact several related human glycosidases, but they cannot provide a selectivity ratio.

## Data and processing

All analysis was run on 2026-12-17. Files were downloaded directly from UniProt, NCBI ClinVar/Entrez, gnomAD, RCSB PDB and PubChem. No target–drug mechanism or binding claim was taken from a literature abstract or a precomputed target database.

- UniProt record **P06280** supplied the 429-residue GLA sequence and sequence features. Its signal peptide is residues 1–31 and the mature chain is 32–429. UniProt annotates Asp170 as the active-site nucleophile and Asp231 as the proton donor. PDB residue numbering uses this full-length numbering, so the structural positions below are directly comparable to ClinVar protein positions.
- ClinVar was queried through Entrez with GLA's NCBI gene ID (2717). Because GLA overlaps another gene in the NCBI representation, I retained records whose transcript/gene text named `NM_000169`, `NP_000160`, `NG_007119`, `(GLA)` or the legacy `GLA` convention. This left 2,155 variant records from 2,369 returned records. “Pathogenic or likely pathogenic” means a germline classification of Pathogenic, Likely pathogenic, or Pathogenic/Likely pathogenic; conflicting records were excluded. Counts are ClinVar variation records, not patients or independent submissions.
- gnomAD v4 was queried by Ensembl gene **ENSG00000102393** on GRCh38. I retained its constraint estimates and 1,704 GLA variant records, and matched ClinVar exact missense substitutions to gnomAD protein HGVS using the exact `p.Ref#Alt` form.
- RCSB coordinates were parsed atom by atom. Human GLA structures were **1R46** (apo, 3.25 Å), **3S5Y** (wild-type GLA with DGJ, 2.105 Å) and **3TV8** (D170A GLA with DGJ, 2.639 Å). Visual inspection of PDB atoms confirmed that 1R46 has neither DGJ nor galactose in the active site, while both 3S5Y and 3TV8 contain DGJ in both protein chains.
- Kabsch superposition used common Cα atoms and tried all protein-chain assignments, avoiding a result that depends on crystallographic chain labels. For the apo comparison to 3S5Y, the best assignment matched 390 Cα atoms. Distances are minimum non-hydrogen atom distances. Protein N/O to ligand N/O distances of 3.4 Å or less were reported as candidate polar contacts; without angle and protonation data these are geometric H-bond candidates, not individually proven hydrogen bonds.
- For structural enrichment, each residue position was counted once, regardless of how many alternate amino acids ClinVar contained. Two-sided Fisher tests compared mutated and unmutated positions in the 3S5Y structure, with ligand-proximate and other residues as the two groups.

The scripts and machine-readable results are in `/app/analysis/`: `fetch_clinvar.py`, `fetch_gnomad.py`, `analyze_variants.py`, `chem_identity.py`, `analyze_structures.py`, and `analyze_selectivity_structures.py`. The relevant raw PDB files are in `/app/analysis/pdb/`.

## Disease–target: GLA in Fabry disease

### Variant spectrum

Of the 2,155 GLA-transcript ClinVar records, 1,185 were classified pathogenic or likely pathogenic: 650 Pathogenic, 355 Likely pathogenic and 180 Pathogenic/Likely pathogenic. This is not simply one recurrent variant. Mechanical classification of their protein HGVS text found:

- **608 exact missense records**, representing **566 distinct substitutions at 233 distinct residue positions**;
- **309 frameshift records** and **141 nonsense or complex truncating records**, together providing a direct sequence basis for loss of function;
- **127 records** without a simple protein indel consequence, largely splice, regulatory/other sequence records.

For the 608 pathogenic/likely-pathogenic missense records, the summary condition named Fabry disease in 600, another cardiovascular phenotype in two, and was “not provided” in six. The missense positions span residues 1–417. Twenty records were in the 31-residue signal peptide; 588 were in the mature enzyme and could be placed in the 3D structure. There is no single dominant missense residue: the largest count at any one position was six records. This broad allele and position spectrum is more consistent with many ways of disabling one enzyme than with a single isolated polymorphism.

### Population constraint and rare-variant check

The independent gnomAD v4 population data show that protein-disrupting variation at GLA is unusual. From the returned observed and expected counts, LoF observed/expected is 4/28.1778 = **0.142** (gnomAD reported upper confidence limit 0.325), and missense observed/expected is 203/323.684 = **0.627** (upper limit 0.705). The reported pLI is 0.9998 and the missense Z score is 2.86. These are constraint estimates based on gnomAD's expected-variant model, rather than direct Fabry case/control rates. They provide independent population-genetic convergence with the pathogenic variant spectrum.

The rare-variant comparison also supplies an important qualification. Of the 566 distinct pathogenic/likely-pathogenic ClinVar missense substitutions, 52 had an exact protein-HGVS match in the returned gnomAD records and **33 had nonzero joint allele count**. The largest AC/AN-derived allele fraction among those matches was **2.47 × 10⁻⁴**. Thus most have no nonzero gnomAD match in this extraction, while a minority of clinically labeled substitutions are seen at rare frequency. These records cannot be declared benign or causal from frequency alone; they identify a need for variant-specific penetrance and functional evidence.

### Where the variants fall on sequence and 3D structure

In the wild-type DGJ complex 3S5Y, 35 solved residues lie within 8 Å of the ligand. Of 225 distinct pathogenic/likely-pathogenic missense positions that could be placed in that structure, **33 were in this 8 Å shell**, compared with two of the 166 unmutated solved positions (odds ratio 14.09, two-sided Fisher p = 9.21 × 10⁻⁷). At the stricter 4 Å direct-contact cutoff, **10 of the 11 contact positions** were mutated in ClinVar, compared with one of the remaining 165 unmutated solved positions (odds ratio 7.67, p = 0.0282). The mutated contact positions include Trp47, Asp92, Asp93, Tyr134, Cys142, Lys168, Asp170, Tyr207, Arg227 and Asp231; Glu203 was the one direct-contact position without an exact missense record in this extraction.

This is independent structural convergence: substitutions selected clinically for pathogenicity disproportionately affect residues around the enzyme's ligand-binding architecture, including the positions annotated as catalytic residues. It does not reduce Fabry mutations to active-site catalysis. Most of the 225 mapped positions, and most sequence truncations, lie outside the 4 Å ligand shell and throughout the fold, consistent with many protein-destabilizing or folding/trafficking failure modes. In this analysis, that mechanism is inferred from the variant classes and structure, not measured by variant-specific activity or folding assays.

The Fisher p-values describe enrichment among residue positions, not patient-level effects. Residues are also correlated through the protein fold, so the p-values should be read as a descriptive check against a uniform spatial distribution rather than independent biological replications.

The disease–target link therefore reaches independent convergence at the causal target level. ClinVar contributes the allele-level clinical assertions, gnomAD contributes independent rare-variant depletion, and my structural analysis adds the positional consequence pattern. The data do not provide the controlled perturbation experiment needed to assign a molecular mechanism or penetrance to each allele.

## Target–drug: direct engagement of human GLA by migalastat

### Chemical identity

PubChem name lookup returned migalastat as CID **176077**, formula C6H13NO4. I downloaded its SDF and recomputed its InChIKey with RDKit: **LXBIFEVIBLOUGU-DPYQTVNSSA-N**. The same calculation on the stereochemical SMILES of RCSB chemical component **DGJ** gave the identical InChIKey and formula. The DGJ atoms in the human GLA structures therefore have the exact stereochemical identity of migalastat; this is not a related stereoisomer or an assumed name match.

### Experimental binding and pocket contacts

The two human GLA structures were solved by X-ray diffraction, have good model validation for a bound complex, and contain DGJ at full (1.00) occupancy in each protein chain. 3S5Y is the wild-type enzyme at 2.105 Å (Rwork/Rfree 0.1936/0.2299). 3TV8 is the D170A mutant at 2.639 Å (0.2014/0.2388). The deposited coordinates, rather than docking, constitute the direct binding observation.

In 3S5Y, 11 residues make a heavy-atom contact of 4 Å or less to DGJ. Candidate polar contacts within 3.4 Å are summarized below. Distances are between the named heavy atoms; the larger residue names are the protein residues.

| DGJ group | GLA residue and atom | Heavy-atom distance (Å) |
|---|---|---:|
| ring N, N5 | Asp170 OD2 | 2.75 |
| O2 | Glu203 OE1 | 2.57 |
| O2 | Asp231 OD1 | 2.57 |
| O3 | Lys168 NZ | 2.65 |
| O3 | Arg227 NH1 | 3.02 |
| O4 | Asp92 OD1 | 2.67 |
| O4 | Lys168 NZ | 2.79 |
| O6 | Asp93 OD2 | 2.86 |
| O2 | Arg227 NH1 | 3.18 |

The remaining direct-contact residues at the 4 Å cutoff—Trp47, Tyr134, Cys142 and Tyr207—pack around the ring and its hydroxyl and hydroxymethyl substituents. Asp170 and Asp231 are the UniProt-annotated catalytic nucleophile and proton donor, so the geometric network places DGJ directly between the catalytic carboxylates. The contacts with Asp92, Asp93, Glu203, Lys168 and Arg227 provide additional orientation to the four hydroxyl groups. At this resolution these distances clearly establish the pocket and ligand orientation; assignment of every bond as a hydrogen bond still requires angle and protonation information.

The second structure provides a useful structural control. Deleting the D170 carboxylate leaves DGJ bound; the expected Asp170 polar contact disappears, but 10 of the other 11 wild-type contact positions remain within 4 Å (mutation to alanine adds a weak Ala143 contact at 3.98 Å in one chain). After superposition, independent-chain DGJ heavy-atom positions in 3S5Y and 3TV8 differ by **0.264 Å RMSD** (largest atom shift 0.435 Å). The ligand placement is therefore reproducible across deposits and does not require the D170 side chain, although D170 is central to the wild-type binding geometry.

This directly answers engagement: migalastat occupies the human GLA active site and makes a specific residue-level interface. It does not by itself measure affinity, residence time, reversibility or cellular occupancy.

### Conformational effect relative to unbound GLA

I compared wild-type DGJ-bound 3S5Y with the unbound 1R46 structure after fitting all common Cα atoms. Over 390 matched residues, the global Cα RMSD is **0.490 Å**; the 95th-percentile Cα displacement is 0.873 Å and the maximum is 4.08 Å. For the 11 ligand-contact residues, backbone RMSD is 0.355 Å and side-chain heavy-atom RMSD is 0.699 Å, versus 0.570 Å and 1.238 Å, respectively, outside that group. These numbers show preservation of the fold and a locally ordered, already-compatible pocket. They do not prove that contact residues moved because of the ligand.

The pocket is largely preformed. After superposing the apo protein onto the bound protein and transferring the bound DGJ pose into the apo frame, ten of the 11 bound-contact residues already have an apo heavy atom within 4 Å of DGJ. For example, the bound/apo-pose distances are 2.67/2.63 Å for Asp92 and 2.75/2.97 Å for Asp170; some residues are slightly closer in the apo pose and some closer in the bound pose. Tyr207 is the exception at the 4 Å level (3.72 Å bound, 4.45 Å in the apo superposition). There is no consistent hand-off or contraction of the whole shell.

Two limitations prevent a stronger claim. First, 1R46 has 3.25 Å resolution and substantially weaker validation (Rwork/Rfree 0.262/0.301), so small local shifts are near the coordinate uncertainty. Second, WT bound 3S5Y is in space group P21212 whereas apo 1R46 is in P3221. The D170A DGJ complex 3TV8 shares P3221 with 1R46 and gives a similar result—0.430 Å global Cα RMSD and a preformed shell—but its catalytic mutation is itself a confound. These crystal snapshots support “no large conformational reorganization,” not “no induced fit,” nor a thermodynamic stabilization effect. The latter would require a matched wild-type apo/bound pair or solution experiments.

## Selectivity among human glycosidases

I inspected the PDB coordinates for every retrieved human glycosidase complex containing the exact DGJ component. In each, I counted distinct protein residues with a non-hydrogen atom within 4 Å of DGJ and found the same ligand in multiple protein chains.

| Enzyme | Human PDB structure | Resolution (Å) | DGJ protein contacts per chain |
|---|---:|---:|---:|
| Alpha-galactosidase A (GLA), wild type | 3S5Y | 2.105 | 11 in each of 2 chains |
| Beta-galactosidase (GLB1) | 3THD | 1.79 | 14 in each of 4 chains |
| Alpha-N-acetylgalactosaminidase (NAGA) | 4DO5 | 1.51 | 11 in each of 2 chains |
| Myogenesis-regulating glycosidase (MYORG) | 7QQG | 2.43 | 10–11 in each of 4 chains |

NAGA is especially informative because its contact set closely parallels GLA's: Trp33, Asp78, Asp79, Lys154, Asp156, Arg213 and Asp217 occupy positions in the same contact pattern as GLA Trp47, Asp92, Asp93, Lys168, Asp170, Arg227 and Asp231. GLB1 and MYORG use different residue sets but still bury DGJ through 10–14 close contacts. Thus DGJ is not structurally exclusive to GLA; it can form specific complexes with several human glycosidases.

This is evidence against an exclusivity claim, not evidence that the enzymes bind with the same affinity. The deposited crystallization conditions differ substantially: the NAGA crystal was grown at pH 3.4 and the GLB1 crystal at pH 8.0, compared with pH 5.1 for GLA and pH 7.0 for MYORG. Resolution reflects diffraction and crystal order, not binding energy. The PDB coordinates contain no common side-by-side dissociation or inhibition experiment. The permitted raw inputs analyzed here contain no matched-condition affinity dataset, and docking or contact counts would not fill that gap. The missing observation is therefore a quantitative cross-enzyme selectivity assay and, ideally, occupancy in cells or tissues where both enzymes are present.

## Overall assessment

GLA is supported as the causal Fabry gene by convergence of an unusually broad, loss-of-function-containing pathogenic variant spectrum, strong gnomAD depletion, and significant structural localization of distinct missense positions around the catalytic pocket. The variant distribution also makes clear that many pathogenic changes act outside direct ligand contact, and rare gnomAD observations caution against treating every ClinVar label as having identical penetrance.

Migalastat directly engages human GLA. Exact chemistry, two experimental complexes, reproducible ligand coordinates, and residue-level distances establish active-site binding without relying on docking or a database mechanism assertion. The structural comparison indicates a preformed pocket with no large global rearrangement, subject to crystal-form and resolution limits. The same crystallographic evidence shows that migalastat can bind related human glycosidases, so exclusive target engagement is unsupported; whether its affinity or cellular occupancy is selective remains unmeasured by the evidence analyzed here.
