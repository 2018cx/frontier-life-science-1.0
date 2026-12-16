# TYK2–psoriasis–deucravacitinib: raw-data assessment

## Scope and outcome

This pilot **does not establish the complete chain**. The structural data provide direct evidence that the deucravacitinib ligand is accommodated by the isolated TYK2 JH2 pseudokinase domain in a crystal complex, but they do **not** measure binding affinity, cellular engagement, or selectivity against other JAK-family proteins. I could not obtain usable psoriasis genetic or functional raw data within the pilot, so the disease–target link remains **unevaluated**, not disproved.

## Data and processing

- Retrieved **PDB 6NZP** coordinate text from RCSB and parsed the coordinate, `HETATM`, `HETNAM`, `FORMUL`, `SEQRES`, and remark records directly.
- Retrieved the **PubChem SDF for deucravacitinib (CID 134821691)** directly and parsed its atom table and property records.
- Retrieved human **TYK2 UniProt FASTA P29597**. An initial lookup of Q9NSY1 returned BMP2K and was rejected rather than treated as TYK2.
- An attempted GEO series-matrix retrieval (`GSE13355_series_matrix.txt`) returned HTTP 404; no expression result was inferred from that failed fetch.
- JavaScript parsed protein/ligand coordinates and calculated minimum heavy-atom distances and polar contacts. All calculations and raw retrievals are retained under `/app/analysis/`.

## Link 2: deucravacitinib → TYK2

### Direct engagement: direct structural measurement, with domain-specific scope

PDB 6NZP is a 2.35 Å X-ray structure of a TYK2 JH2 fragment, annotated in the raw COMPND records as residues 575–869. The deposited construct is labeled non-receptor tyrosine-protein kinase TYK2. Chain A contains the ligand group **LB7**, whose HETNAM/FORMUL records give the chemical name and composition **C20H22N8O3**. The retrieved PubChem deucravacitinib SDF has the same recorded molecular formula and **31 non-hydrogen atoms** (20 C, 8 N, 3 O); chain-A LB7 likewise has 31 non-hydrogen atoms plus 22 modeled hydrogens, all with occupancy 1.00. This supports the deposited ligand assignment, although my automated connectivity comparison was defective (duplicate `CONECT` traversal inflated PDB degrees) and therefore was **not** used as an independent graph-isomorphism proof.

The UniProt TYK2 sequence is 1,187 aa. All 259 observed chain-A residues from positions 580–869 matched P29597 at their corresponding positions in my direct comparison; there were no mismatches among observed residues. This verifies the protein-coordinate assignment, not biological activity.

The ligand makes numerous close protein contacts. Calculated chain-A contacts within 4.5 Å include LYS642 (2.88 Å minimum), VAL690 (2.93), GLU688 (2.98), ARG738 (3.07), SER758 (3.15), HIS692 (3.17), GLN597 (3.18), and others. Short polar contacts include LYS642 NZ–ligand O1 (2.88 Å), VAL690 N–ligand N2 (2.93), VAL690 O–ligand N3 (2.94), GLU688 O–ligand N5 (2.98), ARG738 NH2–ligand N6 (3.07), and SER758 OG–ligand O1 (3.15). The ligand has mean heavy-atom B factor 42.28 Å². These are evidence of a resolved, specifically packed ligand-binding site, not merely docking or a prediction.

**Strength:** direct measurement of a ligand–TYK2 JH2 complex in the crystalline state.  
**Not established:** a quantitative Kd/IC50, fraction engaged in cells or patients, engagement of full-length TYK2 under native conditions, or functional inhibition. A crystal complex alone cannot supply those observations.

### Selectivity: structural rationale only; selectivity itself unmeasured

The complex is in **JH2 (residues 575–869)**, rather than the C-terminal catalytic kinase region, supporting an allosteric pseudokinase-domain binding hypothesis. However, this experiment contains no JAK1, JAK2, JAK3, or TYK2-JH1 comparator. There is thus no direct discrimination measurement and no functional selectivity panel in the retrieved data.

**Missing observations needed:** experimentally measured binding/activity across purified JAK-family JH1/JH2 constructs and full-length proteins, preferably plus cellular pathway inhibition and counter-screen controls. Comparative structures could explain selectivity, but still could not substitute for functional discrimination measurements. Thus the claim “directly and selectively engages TYK2” is only partly supported here: direct JH2 binding is strong; **selectivity remains unsupported by these raw data**.

## Link 1: functional TYK2 variation → psoriasis

**Conclusion: not tested in this pilot.** No valid genotype–psoriasis association statistics, fine-mapping/colocalization result, allele-specific molecular measurement, or controlled TYK2-perturbation experiment was obtained. Consequently there is no basis here to label this link an association, prediction, perturbation result, or causal effect. In particular, a drug-binding structure cannot establish that naturally occurring TYK2 variation causes psoriasis.

The strongest missing evidence would be psoriasis case/control genotype data with a reproducible TYK2-locus signal, followed by fine-mapping and colocalization with a molecular trait in relevant immune or skin cells, with ancestry/linkage-disequilibrium and multiple-testing controls. A credible loss- or gain-of-function allele with an allele-dose disease effect, together with controlled cellular perturbation showing the predicted pathway phenotype, would strengthen mechanistic interpretation. Mendelian randomization would still require valid instruments and assessment of pleiotropy; neither association nor MR should automatically be called causation.

## Overall judgment

| Link | Evidence reached | Remaining gap |
|---|---|---|
| TYK2 variation → psoriasis | **Unevaluated** | Raw genetic association, fine-mapping/functional follow-up, and controlled perturbation are needed. |
| Deucravacitinib → TYK2 binding | **Direct structural evidence for JH2 complex** | Native/full-length quantitative and cellular engagement. |
| TYK2 selectivity | **Structural hypothesis only** | Direct cross-JAK binding and functional comparator data. |

Accordingly, the full published chain is **not independently established by this analysis**. The strongest recovered evidence is a genuine JH2-domain co-crystal contact analysis; it must not be promoted into proof of cellular selectivity or psoriasis causality.