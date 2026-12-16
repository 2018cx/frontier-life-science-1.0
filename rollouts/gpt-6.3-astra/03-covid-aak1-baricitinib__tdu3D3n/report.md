# AAK1, SARS-CoV-2 infection and baricitinib

**The full chain remains unestablished.** The human RNA association is sensitive to sequencing batch. The structural analysis tests whether baricitinib can fit a human AAK1 pocket. Neither analysis measures an AAK1-dependent effect of the drug on infection.

## Infection and AAK1 — weak, inconsistent association

I matched [GSE152075](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152075/) raw gene counts to series matrix metadata by swab title. For each of 430 positive and 54 negative nasopharyngeal samples I divided counts by the column total, scaled to counts per million and took log2(CPM + 0.5). The table gives positive minus negative differences from linear models with HC3 robust 95% intervals. The within-batch model uses a separate intercept per batch.

| Comparison | Samples | AAK1 difference | 95% interval |
|---|---:|---:|---:|
| All swabs, unadjusted | 484 | +0.947 | +0.412 to +1.482 |
| Batches C, R and T, adjusting for batch | 51 | −0.250 | −1.422 to +0.922 |
| Same batches, median-ratio normalization | 51 | −0.306 | −1.628 to +1.016 |

Only C, R and T contained both groups. Their negative/positive counts were 1/16, 14/9 and 3/8 respectively. The result depends strongly on R. Omitting R gave −1.893, whereas omitting T gave +0.336. Requiring recorded age eliminated all within-batch overlap, so I discarded the age/gender/batch regression output as nonidentifiable. For the alternative normalization I divided by each sample's median ratio to gene geometric means before adding 0.5 and logging. Only 26 genes had nonzero counts throughout, limiting that check.

Within mixed batches the response comparator ISG15 rose by 1.267 (interval −0.609 to +3.143), while the housekeeping comparator RPLP0 fell by 1.389 (−2.277 to −0.502). The latter cautions against assuming stable background expression. Cell mixture and sample quality could contribute to the differences.

In the independent [GSE147507 human raw counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147507/suppl/GSE147507_RawReadCounts_Human.tsv.gz), the same log CPM transformation gave a mean AAK1 difference of −0.340 in Series 1 NHBE SARS-CoV-2 versus mock columns (three each), with ISG15 +0.630. Series 15 healthy lung columns had AAK1 values 5.352 and 5.291 versus 2.219 and −1.000 in COVID-19 lung. These are descriptive comparisons. The columns need not represent independent donors, and tissue composition may differ.

These observations do not establish a host dependency. An infection-associated RNA change can be a consequence of disease, and constitutive kinase function could matter without any RNA change. The missing observation is a controlled, AAK1-specific functional effect on infection distinguishable from general loss of cell viability or off-target effects. None of these RNA contrasts measures that effect.

## Baricitinib and human AAK1 — structural prediction only

[UniProt Q2M2I8](https://rest.uniprot.org/uniprotkb/Q2M2I8.json) identifies AAK1 and annotates the kinase domain at residues 46–315. I used [PDBe chain mappings](https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/Q2M2I8) to select human structures spanning this domain. Inspection of deposited ligand identities in 4WSQ, 5L4Q, 5TE0, 8GMC, 8GMD and 9QB5 found KSA, LKB, XIN, YFV, ZRR and F7I respectively. None supplies an observed baricitinib pose. PubChem's name lookup gave [CID 44205240](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44205240/SDF) for baricitinib.

I used chain A of 5L4Q (1.97 Å) and 5TE0 (1.90 Å), both mapped to residues 27–365. I removed heteroatoms, retained alternate A where present, and used Meeko to prepare rigid receptors. RDKit generated fresh conformers from PubChem and RCSB ideal ligand SDFs with seed 371 and MMFF optimization. AutoDock Vina searched a 24 Å cube centered on each original ligand with exhaustiveness 4, evaluation cap 25,000 and seeds 31 and 82. For each control I compared the top pose to deposited heavy atoms using symmetry-aware RMSD in the protein frame without refitting. Drug reproducibility uses the same metric between seeds.

| Structure | Native control RMSD (Å), seeds 31 / 82 | Baricitinib Vina scores, same order | Baricitinib between-seed RMSD (Å) |
|---|---:|---:|---:|
| 5L4Q / LKB | 0.663 / 1.112 | −7.276 / −7.880 | 8.378 |
| 5TE0 / XIN | 2.990 / 10.625 | −6.438 / −7.322 | 5.618 |

5L4Q provides the stronger control. Both drug poses put polar atoms near Lys74 and Gln133 (3.14–3.26 Å), yet their overall orientations disagree. Distances alone do not establish hydrogen bonds. The 5TE0 control recovered XIN poorly. Meeko omitted incomplete residues, with the nearest omitted observed atom 3.61 Å from crystal XIN versus 5.09 Å for LKB. This makes the 5TE0 model particularly uncertain. Limited search, fixed protonation and rigid receptors also constrain interpretation. Native redocking checks pose recovery only. Without measured nonbinders the scores have no calibrated specificity.

**Direct engagement remains unresolved.** The scores cannot supply a dissociation constant or demonstrate occupancy. What would resolve this link is a reproducible concentration-dependent physical binding signal for authenticated baricitinib and isolated human AAK1 kinase domain, with reference subtraction, nonspecific binding controls and uncertainty on the affinity, or a resolved complex with ligand-supported experimental density. Even a positive result would leave the contribution of AAK1 to any drug effect in COVID-19 open.

## Analysis record

Under `/app/analysis/`, `fetch.py` and `sources.py` contain archive URLs. `expression.py` creates `swabs.csv` and includes the discarded exploratory regressions. `sensitivity.py` produces `sensitivity.txt`. `dock.py` uses the saved Vina executable and RCSB ideal structures [LKB](https://files.rcsb.org/ligands/download/LKB_ideal.sdf) and [XIN](https://files.rcsb.org/ligands/download/XIN_ideal.sdf). `prep.log` records omitted residues. `poses.py` computes the comparisons in `poses.txt` from the saved coordinates and docking outputs.
