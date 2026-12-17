# TYK2 in psoriasis and deucravacitinib engagement

## Findings

| Link | Evidence level | Conclusion |
|---|---|---|
| Psoriasis → TYK2 | Strong replicated association; moderate-to-strong human-genetic causal inference | Protein-altering TYK2 alleles track with lower psoriasis odds in two summary-statistic datasets. This prioritizes TYK2 as causal, but does not by itself prove that either missense change causes the effect. |
| Deucravacitinib → TYK2 | Direct structural measurement for the same heavy-atom molecule; selectivity is only structurally suggestive | A 2.35 Å TYK2 JH2 crystal structure contains a ligand with the same heavy-atom graph as deucravacitinib. JAK-family pocket differences offer a selectivity hypothesis, but this analysis does not establish preferential binding over JAK1/2/3. |

## Disease–target evidence

I extracted GRCh38 chr19:10,345,000–10,385,000 from the tabix-indexed FinnGen R10 psoriasis file (`L12_PSORIASIS`; 296 regional rows). I compared those results with the harmonised regional rows (171 variants) from the separate 18-study European psoriasis meta-analysis file GCST90472771. The latter's deposited metadata describes 494,544 individuals. I matched effect alleles before comparing directions; the alleles below are the FinnGen alternate alleles, and each is also the effect allele in GCST90472771.

| Variant | TYK2 consequence from Ensembl VEP | FinnGen beta (SE), p, alt-allele frequency | GCST90472771 beta (SE), p |
|---|---|---|---|
| rs34536443 G>C | p.Pro1104Ala | −0.276 (0.0447), 6.80×10⁻¹⁰, 0.0302 | −0.508 (0.0270), 2.63×10⁻⁷⁹ |
| rs12720356 A>C | p.Ile684Ser | −0.141 (0.0269), 1.57×10⁻⁷, 0.0821 | −0.170 (0.0166), 1.45×10⁻²⁴ |
| rs2304256 C>A | p.Val362Phe | −0.0997 (0.0165), 1.58×10⁻⁹, 0.2542 | −0.151 (0.0103), 1.43×10⁻⁴⁸ |
| rs35251378 G>A | noncoding, downstream of TYK2 | −0.103 (0.0164), 2.94×10⁻¹⁰, 0.2629 | −0.158 (0.0103), 6.46×10⁻⁵³ |

All four effect estimates point in the same protective direction. This is strong association evidence and independent convergence across a Finnish biobank GWAS and a separate multi-study European meta-analysis. VEP classifies three of the associated variants as missense changes in the TYK2 canonical protein; that makes a TYK2 mechanism more plausible than a nearest-gene annotation alone, but VEP consequence is not a functional assay.

As a linkage-disequilibrium check, Ensembl's 1000 Genomes GBR pairwise estimates give r²=0.973 for rs35251378–rs2304256, so those two signals are largely redundant in that reference population. The low-frequency rs34536443 has r²=0.073 with rs35251378; rs12720356 has r²=0.299 with it. These are reference-population estimates, not FinnGen conditional effects. I did not run conditional association or fine-mapping with an ancestry-matched LD matrix, so the number of independent causal variants and the causal variant(s) remain unresolved. The data do not include a controlled TYK2 perturbation or a direct readout of how these alleles alter TYK2 signaling. Thus the evidence supports a likely causal TYK2 target link, but does not establish variant-level causality or the direction/mechanism of the protein-function change.

## Drug–target evidence

I downloaded the PubChem CID 134821691 SDF for deucravacitinib and compared its molecular graph to RCSB chemical component LB7 in the deposited TYK2 structure 6NZP. The SDF carries three deuterium labels; after removing isotope labels, the drug and LB7 have the same heavy-atom graph and atom/bond counts. In the 2.35 Å 6NZP coordinates, LB7 occupies TYK2's JH2 pseudokinase domain. Coordinate analysis finds 19 TYK2 residues with a heavy-atom contact within 4 Å. Examples of close polar-atom separations are TYK2 Lys642 NZ to ligand O1 at 2.88 Å, Glu688 O to ligand N5 at 2.98 Å, and Arg738 NH2 to ligand N6 at 3.07 Å. These distances and the resolved ligand pose are direct structural evidence of binding by the non-deuterated isotopologue with the same heavy-atom structure; they are stronger than docking, but are not a binding measurement on the exact deuterated material.

For selectivity, I aligned the TYK2 contact residues to experimental JH2 structures for apo JAK1 (4L00) and inhibitor-bound JAK2 (5UT4), and to the JAK3 UniProt sequence. Of the 19 TYK2 contact residues, 8 differ in JAK1, 9 in JAK2, and 10 in JAK3. Examples are TYK2 His692→JAK1 Gly672 / JAK2 Phe631 / JAK3 Leu605, and TYK2 Tyr689→Phe in all three comparators. These substitutions make differential pocket recognition plausible. However, a local rigid alignment of the TYK2 ligand pose to the JAK1 structure has a 0.59 Å contact-residue Cα RMSD and no ligand–protein heavy-atom overlap below 2 Å. In this simple geometric control, the pose is not excluded from JAK1. JAK2's contact-region conformation differs substantially in the selected inhibitor-bound structure, so a rigid transferred pose there is not interpretable as an affinity test.

Accordingly, direct engagement of the deucravacitinib heavy-atom scaffold with TYK2 is strongly supported structurally. Selectivity over the other JAKs is only a prediction from pocket differences; it is not demonstrated by the structures alone. The missing observation is a comparable, direct measurement of binding or target engagement for the same compound across TYK2 and JAK1/2/3. Matched-concentration binding measurements on the JH2 domains, with controls for assay format and protein construct, or a cellular target-engagement experiment with selective pathway controls and pocket-residue swap/rescue tests, would determine whether the structural differences produce selectivity.

## Data and reproducibility

The analysis uses raw or near-raw regional summary-statistic rows, sequence consequences, ligand coordinates, and the ligand SDF. It does not use curated disease–target or drug–target conclusions. The extraction, allele matching, LD lookups, chemical-graph comparison, residue mapping, and distance calculations are in [rebuild.py](/app/analysis/rebuild.py). Key outputs are [evidence_summary.json](/app/analysis/results/evidence_summary.json), the [FinnGen regional rows](/app/analysis/results/finngen_R10_L12_PSORIASIS_chr19_TYK2.tsv), the [GCST regional rows](/app/analysis/results/GCST90472771_chr19_TYK2.tsv), and [VEP annotations](/app/analysis/results/vep_TYK2_variants.json).

Source files: [FinnGen R10 psoriasis summary statistics](https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_L12_PSORIASIS.gz); [GCST90472771 harmonised summary statistics](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90472001-GCST90473000/GCST90472771/harmonised/GCST90472771.h.tsv.gz); [TYK2 structure 6NZP](https://files.rcsb.org/download/6NZP.cif), [JAK1 structure 4L00](https://files.rcsb.org/download/4L00.cif), and [JAK2 structure 5UT4](https://files.rcsb.org/download/5UT4.cif); [RCSB LB7 component](https://data.rcsb.org/rest/v1/core/chemcomp/LB7); [deucravacitinib SDF](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF). VEP consequences and GBR linkage disequilibrium were retrieved from Ensembl; the JAK3 comparison used its UniProt sequence.
