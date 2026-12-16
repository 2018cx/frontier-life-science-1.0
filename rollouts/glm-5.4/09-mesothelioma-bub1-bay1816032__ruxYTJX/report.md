# BUB1 in malignant pleural mesothelioma and engagement by BAY-1816032

**BAY-1816032 is a preclinical compound.** Nothing in this report concerns an approved or clinically
used drug.

## Verdict

| Link | Claim | Strongest level reached here | Outcome |
|---|---|---|---|
| 1a | BUB1 is required in MPM cells | Perturbation with controls (raw CRISPR guide counts, 34 screens, 21 MPM lines; negative and positive control guides) | **Supported, with a caveat**: BUB1 guides deplete in MPM screens, but far less than guides against canonical essentials, and the Chronos gene effect is in the range of a common essential. |
| 1b | The dependency is selective for MPM relative to normal mesothelial cells | Association for expression only; **no perturbation data in normal mesothelial cells exist in the public sources I could reach** | **Not established.** Relative to other cancer lines there is no selectivity at all (MPM ranks 17th of 22 lineages). The normal-mesothelial comparison is missing. |
| 1c | The dependency is linked to spindle-checkpoint function | Perturbation with controls (BUB1 knockout vs Renilla control RNA-seq, 3 MPM lines) | **Weak.** Knockout lowers a mitotic gene programme, but the effect is confounded by proliferation and reproducibility across lines is modest. |
| 1d | The dependency is linked to aneuploidy | Association across 1,401 cell lines | **Not supported.** BUB1 dependency is unrelated to the fraction of genome altered, and MPM lines are not an outlier aneuploid lineage. |
| 2a | BAY-1816032 binds the human BUB1 kinase domain directly | Direct measurement: co-crystal structure with experimental density, ligand identity verified by InChIKey | **Supported.** |
| 2b | It produces an interpretable inhibition | Prediction from structure | **Inferred only.** The ligand occupies the ATP cleft, which predicts ATP-competitive inhibition. I found and analysed no raw biochemical or cellular inhibition data. |

Every number below was produced by a script in `/app/analysis/` (indexed in `analysis/README.md`),
with logs in `analysis/logs/` and tables in `analysis/tables/`.

## Data and processing

**Dependency data.** DepMap Public 24Q4 (figshare article 27993248): the Chronos gene-effect matrix
(`CRISPRGeneEffect.csv`, 1,178 lines × 17,916 genes, Avana library), the merged-screen matrix
(`ScreenGeneEffect.csv`, 1,401 screens), raw Avana guide read counts, the guide map, the screen-to-model
map, model metadata, gene-level copy number, inferred growth rates and RNA-seq (log2 TPM+1).
21 of 36 pleural-mesothelioma models have an Avana gene-effect profile.

**Perturbation transcriptomics.** GEO GSE292620 supplementary files: gene-level featureCounts for BUB1
knockout and Renilla-control cells in H2052, H2452 and H28, two replicates each (H2052 and H28 use one
BUB1 guide set, H2452 another). I used only the count tables. The series title states the authors'
conclusion; I did not read the abstract or any processed result.

**Expression comparator.** GEO GSE117668 series matrix (RMA-normalised arrays), untreated samples:
12 MPM cell lines, one healthy peritoneal mesothelial culture, and one culture each of lung epithelium,
fibroblasts and endothelium.

**Structure and chemistry.** RCSB PDB entry 6F7B (2.0 Å), the PDBe CCP4 map for the same entry, the
UniProt O43683 sequence and the PubChem record for BAY-1816032 (CID 118958833).

**Controls.** Non-targeting guides in the Avana library are intergenic ("safe") guides. As positive
controls I used guides against PLK1, MAD2L1 and RPA3, and against BUB1B, the paralogue whose loss is
expected to matter most to a mitotic checkpoint. Ensembl identifiers were resolved from NCBI
`gene_info` rather than typed from memory; my first attempt used a wrong identifier from memory and
I discarded that result.

**Sources not used.** Literature abstracts, Open Targets, ChEMBL, BindingDB, DrugBank and pathway or
interaction databases. I did issue one Europe PMC title search by mistake at the very start; I saw five
unrelated titles, used nothing from it, and did not query it again. The spindle-checkpoint and mitotic
gene lists below are my own operational lists, not a database pathway.

## Link 1a: BUB1 is required in MPM cells — perturbation with controls

From the raw counts, for each of the 34 MPM screen columns I computed per-guide log2 fold change from
the matching plasmid-library column and centred it on the median of the intergenic guides. BUB1 guides
have a median fold change of −0.39 (below the intergenic median in 32 of 34 screens, Wilcoxon
p = 2 × 10⁻⁸). So BUB1 guides do drop out of MPM populations.

The same screens show how modest that is:

| guide set | median log2 fold change across the 34 MPM screens |
|---|---|
| intergenic controls | 0.00 (by centring) |
| BUB1 | −0.39 |
| BUB1B | −1.18 |
| MAD2L1 | −1.20 |
| RPA3 | −1.22 |
| PLK1 | −1.46 |

The Chronos gene effect agrees. In MPM lines the median is −0.82 and every line scores below −0.5,
so BUB1 is a real dependency there. But across all 1,178 lines the median is −0.84 (IQR −0.95 to
−0.72), and BUB1 ranks 1,042nd of 17,916 genes by median gene effect. Within each MPM line BUB1 sits
at a median of the 6.4th percentile of genes (range 4.4th to 7.4th).

**Against a stronger reading:** BUB1 behaves like a broadly required gene. MPM cells need it, but so
does nearly every other line in the panel.

## Link 1b: Selectivity for MPM relative to normal mesothelial cells — not established

*Relative to other cancers.* MPM lines are not more dependent on BUB1: median gene effect −0.82
(n = 21) versus −0.84 in 1,156 other cancer lines, a median difference of +0.02, Cliff's delta −0.02,
one-sided Mann–Whitney p = 0.56. Ranking lineages by the within-line BUB1 percentile puts MPM 17th of
22. In the merged-screen matrix the picture is the same (MPM −0.61, n = 21; other cancers −0.63,
n = 1,379).

*Relative to normal cells.* DepMap has no CRISPR screen for any of its 13 non-cancerous models and
only one fibroblast model (gene effect −0.67, a single line that proves nothing). I found no
genome-wide CRISPR screen in normal mesothelial cells in GEO. **The observation that is missing is a
BUB1 perturbation with matched controls in normal mesothelial cells**; establishing this link would
need a genome-wide or targeted CRISPR screen, or BUB1 knockdown with growth and mitosis readouts, in
primary or immortalised human mesothelial cells run alongside MPM lines.

*Expression, an association only.* In GSE117668, BUB1 mRNA is higher in the 12 MPM lines (mean 8.47)
than in the single healthy mesothelial culture (7.35), with 11 of 12 lines above it. But MKI67 moves
by a similar amount (10.09 versus 9.43) and GAPDH barely moves (6.80 versus 6.64), so the shift looks
like a proliferation difference, and the normal comparator is one culture. In DepMap RNA-seq, BUB1 in
MPM lines is indistinguishable from other cancers (median log2 TPM+1 5.18 versus 5.23, p = 0.88).
Nothing suggests MPM cells express unusually high BUB1.

## Link 1c: Spindle-checkpoint link — weak perturbation evidence

BUB1 transcript falls in knockout cells relative to Renilla controls (log2 fold change −2.40 in H2052,
−0.80 in H2452, −0.92 in H28), while eight housekeeping genes move −0.34, −0.27 and −0.04. The
knockout is therefore detectable at the transcript level, partially in two of the three lines.

A set of 27 spindle-checkpoint and mitotic genes I defined is lower in knockout cells: mean log2 fold
change −0.61 versus −0.06 for all genes (one-sided Mann–Whitney p = 6 × 10⁻¹⁵). BUB1B, PLK1, CDK1,
MAD2L1 and CDC20 all fall, most in H2052.

Three things keep this weak:

- These data contain no growth, mitosis or mitotic-phenotype measurement. BUB1-knockout cells could
  have a lower mitotic transcript programme simply because they proliferate more slowly, or because
  cloning changed them; the counts cannot tell.
- The effect is reproducible across lines only loosely: Spearman correlation of the knockout-versus-control
  fold changes is 0.24 (H2052–H2452), 0.16 (H2052–H28) and 0.05 (H2452–H28).
- Two replicates per group and one guide set per line give no guide-level replication.

Across DepMap, BUB1 dependency correlates only weakly with dependency on other checkpoint genes
(Spearman 0.19 with BUB1B and CDC20, 0.18 with BUB3, 0.15 with CENPE, and about −0.03 with PLK1 and
AURKB). The genetic data do not place BUB1 in a tight co-essential module.

**Missing observation:** a BUB1 perturbation in MPM cells with normal-mesothelial controls, scored for
checkpoint function (for example mitotic slippage, chromosome mis-segregation or phospho-histone H3
after spindle disruption), with protein-level knockout validation and rescue by a
guide-resistant construct.

## Link 1d: Aneuploidy link — not supported

Per line I computed the fraction of genes with a copy-number log2 ratio more than 0.2 from the line's
median. MPM lines have a median of 0.39 and rank 18th of 30 lineages, in the same range as other
cancers (0.41).

Across 1,401 screened lines, BUB1 gene effect is unrelated to this fraction of genome altered
(Spearman −0.06, p = 0.03, n = 1,401; partial rank correlation given growth rate −0.07, n = 1,266).
Faster-growing lines are, if anything, slightly *less* dependent on BUB1 (ρ = +0.08). Within the 21 MPM
lines the correlation is +0.27 (p = 0.24): no evidence of a link, and too few lines to detect a modest one.

**Missing observation:** any dataset in which BUB1 dependency and aneuploidy are both measured in
MPM cells with enough lines or isogenic pairs; the current data argue against rather than for the link.

## Link 2a: BAY-1816032 binds the BUB1 kinase domain — direct measurement

**Compound identity.** PubChem CID 118958833, "Bay 1816032": C27H24F2N6O4, MW 534.5, XLogP 3.4,
InChIKey QVOGVAVHOLLLAZ-UHFFFAOYSA-N. I computed the InChIKey from the PubChem SMILES myself and it
matches the record.

**The ligand in PDB 6F7B is that compound.** Entry 6F7B (2.0 Å) contains one BUB1 chain (residues
733–1083, identical to UniProt O43683 numbering) and ligand CVQ. I rebuilt the ligand graph from the
deposited chemical-component dictionary (63 atoms including hydrogens, 67 bonds) and computed its
InChIKey: QVOGVAVHOLLLAZ-UHFFFAOYSA-N, the same key, formula and mass (534.52) as the PubChem
compound. The identity does not rest on the entry title.

**The ligand is in the ATP cleft.** All 39 ligand heavy atoms are modelled. Twenty protein residues
come within 4 Å. Close polar contacts (≤ 3.5 Å):

| protein atom | residue | ligand atom | distance (Å) |
|---|---|---|---|
| NZ | Lys821 (in the "VLK" catalytic-lysine motif) | N1 | 3.10 |
| NZ | Lys821 | N8 | 3.39 |
| backbone O | Met850 | O27 | 2.55 |
| backbone N | Met850 | O27 | 3.50 |
| backbone N | Tyr869 (hinge segment Gly866–Tyr869) | N33 | 2.94 |
| backbone N | Asp946 | N8 | 3.36 |

The compound sits between the catalytic-lysine region and the hinge, which is where ATP binds.
Donor and acceptor roles cannot be assigned from a 2.0 Å model without hydrogens, so I am not claiming
specific hydrogen bonds.

**Density check.** Using the PDBe CCP4 map for 6F7B, in units of the map's standard deviation: ligand
heavy atoms average 2.89 (minimum 1.45; all 39 above 1), protein Cα atoms average 2.37, bulk-solvent
points average −0.02. As a control against an indexing error I resampled Cα atoms with two axes
swapped, which gave 0.12. The ligand is supported by the experimental data, not only by the model.

This is a direct measurement of binding for the isolated kinase domain in a crystal. It says nothing
about affinity, about full-length BUB1 in cells, or about other proteins the compound might bind.

## Link 2b: Interpretable inhibition — inferred, not measured

The interpretable part is the binding mode: occupancy of the ATP site predicts that the compound
competes with ATP, a type I kinase-inhibitor mechanism. That is a structural inference.

I attempted to add a docking layer (re-docking the PubChem structure into 6F7B with AutoDock Vina
1.2.5). The binary aborts with an unknown error on this machine, even with a two-atom test receptor,
so **no docking result is reported**. Docking would in any case have been a prediction and would not
have raised the evidence level.

**Missing observations for this link:**

- a raw biochemical binding or inhibition measurement for BUB1 (Kd, IC50 with ATP concentration stated),
  ideally replicated with a mutant that the structure predicts should matter;
- a kinase selectivity panel, since ATP-site binding alone says nothing about which other kinases
  the compound engages;
- target engagement in MPM cells (for example a BUB1-dependent phospho readout that falls with
  compound treatment and is restored by a resistant BUB1 allele), linked to a cellular phenotype;
- any of the above in normal mesothelial cells, which is also what link 1b lacks.

## What I conclude

The two ends of the chain are in very different states. The compound is unambiguously bound to the
BUB1 kinase domain in a published crystal structure with supporting density; that link is a direct
measurement. Its inhibition of the kinase is a reasonable inference from where it binds, not
something I measured.

The disease side is weaker than the published claim. MPM cells do depend on BUB1 in CRISPR screens,
with proper controls, but the dependency is weaker than for canonical essential genes and is shared
with almost all other cancer lines. I found no perturbation evidence in normal mesothelial cells, a
modest and proliferation-confounded transcriptomic response to BUB1 knockout, and no relationship
between BUB1 dependency and aneuploidy. The strongest defensible statement is: BUB1 is a common
essential gene that MPM cells require, and BAY-1816032 is a preclinical compound bound to its kinase
domain in a crystal. Selectivity for MPM over normal mesothelium, a checkpoint-dependent mechanism,
and an aneuploidy link are not supported by the public data I could analyse.

## Limitations

- Gene-effect values are DepMap's Chronos output; I recomputed only the raw-count fold changes, not
  the full Chronos model.
- Raw-count fold changes depend on the passage interval of each screen, which varies (p5 or p6) across
  MPM lines; this affects magnitude, not the comparison with control guides in the same screen.
- The aneuploidy metric is gene-level copy number, a coarse proxy that cannot detect whole-chromosome
  gains relative to ploidy.
- The GSE292620 analysis uses a simple log-CPM fold change with two replicates per group; no
  dispersion-moderated model was fitted.
- The healthy mesothelial comparator in GSE117668 is a single peritoneal culture, compared with
  pleural mesothelioma lines.
- The CCP4 map used for the density check is PDBe's deposited map for the entry; I assumed it is the
  2mFo−DFc map, which its value distribution is consistent with (positive at protein, near zero in
  solvent).
