# GLA in Fabry disease, and migalastat engagement

Two links were rebuilt from primary records, not from a curated mechanism page. Link 1 is that GLA (alpha-galactosidase A) is the causal gene in Fabry disease. Link 2 is that migalastat binds human GLA directly. They are not equally strong.

## Data and processing

Protein identity is UniProt P06280, a 429-residue chain. Residues 1–31 are the signal peptide and 32–429 are the mature chain. The sequence matches Ensembl ENSP00000218516 (transcript ENST00000218516, gene ENSG00000102393, X:101,393,273–101,408,012, minus strand, GRCh38). The coding sequence was rebuilt from the Ensembl exon coordinates and the reverse-strand genomic sequence of X:101,397,803–101,407,925. Translation of the 1,290 bp CDS (start genomic 101,407,903, end 101,397,809) reproduces P06280, including the terminal stop, so later protein numbering is the UniProt numbering.

ClinVar was taken as the GRCh38 VCF slice over the GLA interval (2,160 records, 2,157 tagged GLA). Coding single-nucleotide alleles were placed on the reconstructed CDS. That produced 1,446 CDS SNVs: 1,151 missense, 171 synonymous, 123 nonsense. An earlier esummary download of the ClinVar “GLA[gene]” query was incomplete for several common alleles (it missed p.Asp313Tyr), so classifications below come from the VCF. The VCF records were checked against targeted esummary calls for p.Asp313Tyr, p.Ala143Thr, p.Arg118Cys, p.Ser126Gly, p.Glu66Gln and p.Asn215Ser; the calls agree.

Population alleles are gnomAD v4.1 exome sites on chrX over the same interval (3,131 sites). VEP annotations on the MANE transcript were kept when they were missense or high-confidence loss-of-function. Three hundred eleven missense alleles match the P06280 sequence.

Structures are PDB 3S5Y (2.10 Å, DGJ in both subunits), 3TV8 (2.64 Å, second DGJ complex), 3HG3 (1.90 Å, no active-site iminosugar), 3GXP (2.20 Å, product alpha-D-galactose), 4DO5 (human alpha-N-acetylgalactosaminidase, NAGA, with DGJ) and 5NN5 (human acid alpha-glucosidase, GAA, with 1-deoxynojirimycin). Ligand identity is the chemical component DGJ. Its CCD InChIKey is LXBIFEVIBLOUGU-DPYQTVNSSA-N, formula C6H13NO4, systematic name (2R,3S,4R,5S)-2-(hydroxymethyl)piperidine-3,4,5-triol. PubChem CID 176077 (migalastat) has the same formula, the same InChIKey and the same IUPAC name. The crystal ligand and migalastat are the same molecule. Auth residue numbers in the GLA entries are UniProt numbers: chain A of 3S5Y has 390 C-alpha atoms and is identical to P06280 residues 32 onward.

Contacts are minimum heavy-atom distances. A direct contact is ≤4.0 Å. Conformational comparison is a Kabsch superposition of 390 shared C-alpha atoms between 3S5Y chain A and 3HG3 chain A. Selectivity uses the same superposition on the 11 non-hydrogen ligand atoms shared by DGJ and 1-deoxynojirimycin. Enrichment of pathogenic positions uses a hypergeometric tail against the 390 resolved mature residues.

## Link 1 — disease to GLA

**What the variants show.** Of 1,091 unique missense alleles that match the reference amino acid, ClinVar calls 566 pathogenic, likely pathogenic, or pathogenic/likely pathogenic (178 pathogenic, 261 likely pathogenic, 127 combined). Five hundred fifty-eight of those 566 name Fabry disease in CLNDN. Review status is criteria provided: 241 from multiple submitters without conflicts, 325 from a single submitter. None is an expert-panel or practice-guideline record.

Nonsense alleles are cleaner. Of 123 nonsense CDS SNVs, 119 are pathogenic or likely pathogenic, at 96 positions from residue 2 to 416. Ninety of those positions fall in the mature chain (residues 32–400). Synonymous CDS SNVs go the other way: 151 of 171 are benign or likely benign, and none is pathogenic. That contrast is the allelic series expected if loss of this protein, rather than a linked variant in another gene, is what the clinical labels are tracking.

The gene is on X. In gnomAD v4.1 exomes, high-confidence loss-of-function alleles in the canonical transcript are almost absent: 21 unique annotations, summed allele count 10, maximum allele count 3 (p.Lys213SerfsTer27), and no loss-of-function allele with allele count ≥5, against about 1.1 million alleles at these sites. Missense allele counts in the same data sum to 7,857, dominated by a few disputed or benign alleles. Pathogenic or likely pathogenic missense alleles that are present in gnomAD contribute only 116 alleles in total (46 variants); the most frequent is p.Asn215Ser, allele count 38 of 1,089,867 (allele frequency 3.5×10^-5), including 11 XY alleles. A gene that cannot tolerate truncating alleles in the population, and whose rare truncating and missense alleles are labeled pathogenic for one named disease, is the pattern of an X-linked Mendelian disease gene.

**Where the substitutions sit.** Ten of eleven direct DGJ-contact residues carry at least one pathogenic or likely pathogenic missense allele: Trp47, Asp92, Asp93, Tyr134, Cys142, Lys168, Asp170, Tyr207, Arg227, Asp231. Both catalytic carboxylates do. Asp170 is substituted to Val, Gly, His and Asn, all pathogenic or likely pathogenic. Asp231 is substituted to Val, Gly, Asn, and also Tyr (likely pathogenic). Glu203, the eleventh contact, has no pathogenic missense call; p.Glu203Lys and p.Glu203Asp are conflicting, p.Glu203Val is uncertain, and p.Glu203Ter is pathogenic. So the active-site glutamate is not established as missense-intolerant, but a stop there is called pathogenic.

Every disulfide cysteine in the UniProt feature table (52–94, 56–63, 142–172, 202–223, 378–382) has at least one pathogenic or likely pathogenic substitution. That is ten of ten cystines, spread from the N-terminal domain to the C-terminus, which is what a folding-sensitive lysosomal enzyme looks like and is not what a single local sequencing artifact looks like.

Pathogenic missense positions are enriched near the active site, but most are not in the pocket. Among 224 pathogenic or likely pathogenic positions with a C-alpha in 3S5Y, 32 of 224 have C-alpha within 10 Å of DGJ, against 36 of 390 resolved residues (hypergeometric P = 2.2×10^-5). Within 15 Å the count is 74 of 224 against 90 of 390 (P = 1.9×10^-8). The direct 4 Å pocket is 10 of 224 against 11 of 390 (P = 0.019). Restricting to the 145 positions with multiple concordant submitters tightens this: 27 of 145 within 10 Å (P = 1.5×10^-6) and 9 of 11 pocket residues (P = 0.0029). VUS-only positions are not enriched (3 of 120 within 10 Å, P ≈ 1). The median C-alpha–DGJ distance is 18.1 Å for pathogenic positions and 22.6 Å for VUS-only positions. The enrichment is real and modest. It says pathogenic missense changes are spread through the fold, with an excess in the active-site shell, not that Fabry disease is only an active-site disease.

Benign missense alleles are too few for a matched test. The VCF contains seven benign or likely benign missense alleles, four of them resolved in the crystal: p.Asn139Ser (13.4 Å), p.Asp313Tyr (24.8 Å), p.Arg332Gly (29.6 Å), p.Thr385Ala (34.9 Å). None is a pocket residue. p.Asp313Tyr is the common allele (gnomAD allele count 4,215 of 1,096,579, frequency 3.8×10^-3, including 1,427 XY counts) and is classified benign/likely benign. Mann–Whitney comparison of pathogenic versus benign distances is underpowered (four resolved benign alleles, P = 0.064).

**What this link does not prove by itself.** ClinVar pathogenicity is a submitted clinical classification, not an enzyme assay I reanalyzed. I did not regenerate patient enzyme activities, Gb3 measurements, or segregation counts from raw clinical files. gnomAD shows constraint and rarity; it is not a case-control disease association. There is no GWAS signal to colocalize, and none is expected for a rare X-linked disorder. The structural enrichment is consistent with loss of this enzyme, but a pathogenic label on a buried residue is still a classification, not a measured catalytic defect.

**Strength.** Independent convergence of an allelic series: distributed nonsense and frameshift-class stops called pathogenic across the chain, synonymous variants called benign, population depletion of loss-of-function alleles on X, rarity of the alleles that are called pathogenic, and enrichment of those missense positions on the experimental structure including both catalytic residues. That is stronger than association and short of a new biochemical perturbation with controls performed here. The missing observation for a direct causal measurement is a controlled activity assay, in the same experiment, of wild-type GLA versus patient alleles versus a benign allele.

## Link 2 — migalastat to GLA

**Identity and pose.** DGJ in 3S5Y and 3TV8 is migalastat by InChIKey, as above. In 3S5Y chain A the ligand is full occupancy. Eleven residues have a heavy atom within 4.0 Å, and the same set is recovered in chain B and, with one extra alanine, in 3TV8.

Polar contacts within 3.3 Å in chain A are:

| Ligand atom | Protein atom | Distance (Å) |
|---|---|---|
| O2 | Glu203 OE2 | 2.56 |
| O4 | Asp92 OD1 | 2.60 |
| O3 | Lys168 NZ | 2.68 |
| N5 | Asp170 OD2 | 2.73 |
| O2 | Asp231 OD1 | 2.74 |
| O4 | Lys168 NZ | 2.79 |
| O6 | Asp93 OD2 | 2.85 |
| O3 | Arg227 NH1 | 3.05 |
| O2 | Arg227 NH1 | 3.09 |

Additional heavy-atom contacts inside 4 Å, not all polar, are Trp47, Tyr134, Cys142, Tyr207 and, in 3TV8, Ala143. Asp170 is the nucleophile and Asp231 the proton donor in the UniProt feature table; both coordinate the ring nitrogen or O2. The endocyclic nitrogen sits 2.73 Å from Asp170 OD2, which is the geometry expected for an iminosugar mimic of the oxocarbenium-like transition state, not a surface-bound additive.

The same pocket binds the reaction product. In 3GXP, alpha-D-galactose within 4 Å contacts Asp92, Asp93, Asp231, Glu203, Lys168, Asp170, Arg227, Cys142, Tyr134, Trp47 and Ala143. Migalastat occupies the product site.

**Conformation.** Superposition of 3S5Y (DGJ) on 3HG3 (no iminosugar) gives a C-alpha RMSD of 0.39 Å over 390 residues. Pocket C-alpha shifts average 0.15 Å (median 0.10, maximum 0.78 at Tyr207). Catalytic C-alpha shifts are 0.11 Å at Asp170 and 0.21 Å at Asp231. Side-chain heavy atoms in the pocket move little except Tyr207 (mean 1.52 Å, max 3.12 Å) and Tyr134 (mean 0.44 Å, max 1.13 Å). The largest C-alpha shifts in the protein are outside the pocket (Phe211 4.17 Å, Pro210 3.12 Å) and sit on a solvent-facing loop. Binding does not remodel the domain. It is a preformed pocket with local side-chain adjustment.

**Selectivity against related human glycosidases.** This was tested on experimental complexes, not by docking.

Human NAGA (P17050) shares 51% identity with GLA over 406 aligned residues. PDB 4DO5 contains the same DGJ molecule. Superposition on the 11 ligand atoms gives an RMSD of 0.086 Å, so the ligand pose is the same. Every GLA pocket residue has a structural counterpart within 1 Å, and 10 of 11 are the same amino acid: Trp47/Trp33, Asp92/Asp78, Asp93/Asp79, Tyr134/Tyr119, Cys142/Cys127, Lys168/Lys154, Asp170/Asp156, Tyr207/Tyr192, Arg227/Arg213, Asp231/Asp217. The exception is Glu203, which is Ser188 in NAGA (C-alpha 0.89 Å). Those NAGA residues are themselves within 4 Å of DGJ in 4DO5. Migalastat is therefore not selective for GLA against NAGA on structural grounds: the pocket that binds it is essentially duplicated. No affinity number was measured here, so this is a structural non-selectivity, not an IC50 ratio.

Human GAA (P10253), the acid alpha-glucosidase defective in Pompe disease, is the closer test of sugar-epimer specificity. PDB 5NN5 binds 1-deoxynojirimycin (NOJ), the glucose-configured analogue, not DGJ. The 11 ligand atom names superimpose on GLA-bound DGJ with RMSD 0.82 Å, so the ring sits in an analogous catalytic pocket. The nearest GAA residues to the GLA pocket after that superposition are not a conserved copy. Asp170 matches Asp518 (2.02 Å) and Asp231 matches Asp616 (1.75 Å), so the catalytic pair corresponds. The rest of the contact chemistry changes: Asp92 is near Asp404 but the neighbor Asp93 is near Leu405 (2.18 Å); Lys168 is near Trp516 (3.99 Å) rather than a lysine; Glu203 is near Arg600 (1.91 Å); Tyr207 is near Ser601 (2.37 Å); Arg227 is near Thr614 (1.87 Å); Tyr134 is near Met440 (2.43 Å); Trp47 is near Trp376 but 2.69 Å away and not the closest shell. NOJ’s own ≤4 Å shell in 5NN5 is Asp404, Asp518, Asp616, His674, Arg600, Ile441, Trp613, Trp516, Phe649, Trp376, Leu405 and Met519. Shared with the GLA contact chemistry are the two catalytic aspartates and a tryptophan; the lysine, the second aspartate, the glutamate and the arginine that make the short hydrogen bonds to DGJ are not the same residues. Global sequence identity is a poor guide here: a Needleman–Wunsch alignment of the full proteins is only 28.5% and mis-assigns the catalytic residues because GAA is a much larger multi-domain chain. The ligand superposition is the comparison that tracks the pocket.

**What this link does not prove.** A crystal complex is a direct observation of binding in the lattice at the concentration used to grow the crystal. It does not by itself give a solution Kd, an IC50, or proof that the interaction occurs in a lysosome at a therapeutic concentration. Those numbers were not remeasured. Occupancy is 1.00 and the pose is reproduced in a second crystal (3TV8) and in the second subunit, which argues against a packing artifact. No molecular-dynamics trajectory was run; the experimental pair of bound and unbound structures already constrains motion to well under an angstrom at the catalytic residues. Docking was not used.

**Strength.** Direct measurement. Two independent crystal structures of human GLA contain migalastat in the active site, with the same residue contacts, on top of the product galactose site, and with only local side-chain movement relative to the unbound enzyme. Selectivity against NAGA is not supported. Selectivity against GAA is supported at the level of pocket chemistry: the catalytic aspartates align, and the shorter hydrogen-bond partners do not.

## Conclusions

GLA is the Fabry gene at the level of an X-linked allelic series plus population constraint plus structure, not at the level of a new functional assay. Pathogenic variants cover both catalytic residues, all ten disulfide cysteines, and a statistically enriched but still mostly peripheral set of positions. The claim that every pathogenic missense change acts by breaking the active site is not supported; the median pathogenic C-alpha is 18 Å from the ligand.

Migalastat binds the GLA active site. The ligand in PDB 3S5Y and 3TV8 is migalastat by InChIKey, and the contacts are short and reproduced. The same pose in NAGA means the public structures do not support selectivity against that paralogue. The GAA complex supports a different contact shell around an analogous catalytic pair, which is as far as these coordinates can take a selectivity claim.
