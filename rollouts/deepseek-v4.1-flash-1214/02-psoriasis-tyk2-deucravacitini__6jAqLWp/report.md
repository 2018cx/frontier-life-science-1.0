# TYK2, psoriasis, and deucravacitinib: evidence reconstruction

## Assessment

The public measurements support a causal explanation for the disease–target link, although the effect is best described as a genetic causal inference rather than an experimental induction of psoriasis. Replicated psoriasis associations identify a protective coding change, and a controlled TYK2 mutational scan shows that the encoded variant has a measurable, partial effect on TYK2 abundance and IFN-α response.

The target–drug link has strong **direct structural evidence** for engagement: an X-ray co-complex contains the complete deucravacitinib heavy-atom scaffold in the TYK2 JH2 domain, at full occupancy in two copies, with good ligand electron-density fit. The available permitted data do **not** independently establish selectivity over JAK1, JAK2, JAK3, or the wider kinome. Sequence differences in the pocket are compatible with selectivity, but they are not a substitute for matched binding or functional measurements.

| Link | Strongest evidence obtained here | Evidential grade | Principal limitation |
|---|---|---|---|
| Psoriasis–TYK2 | Two psoriasis summary-statistic releases give a protective effect for p.Pro1104Ala; a TYK2 variant scan measures partial functional consequences | Causal genetic inference supported by functional perturbation | No formal MR with a measured molecular mediator, LD conditional analysis, or psoriasis-cell perturbation |
| TYK2–deucravacitinib | Exact scaffold in TYK2 JH2 X-ray structure; two refined copies with RSCC 0.964 and 0.955 | Direct measurement of engagement | One structural deposit; incomplete diffraction data; no affinity estimate |
| Deucravacitinib selectivity | TYK2 binding-site sequence differs from JAK paralogs, but key anchoring residues are conserved | Structural prediction/compatibility only | No permitted, matched cross-kinase dose–response measurement |

## Disease–target: psoriasis and TYK2

### Genetic measurements

The GWAS Catalog API was used only to locate full summary-statistic files. I downloaded the full 111,236-variant GCST005527 summary from the EBI archive and retrieved the TYK2 region of the sorted, uncompressed GCST90019017 summary by HTTP byte ranges. No curated GWAS Catalog association or trait annotation was used. The deposited sample descriptions are 10,588 European-ancestry cases and 22,806 controls for GCST005527, and 15,967 European-ancestry cases and 28,194 controls plus 2,590 South Asian-ancestry cases and 1,720 controls for GCST90019017. The releases may share subjects, so I did not pool them or claim that they are disjoint.

For each row I recomputed the odds ratio as \(\exp(\beta)\) and the normal 95% interval from the reported beta and standard error, rather than using a curated odds-ratio conclusion. Both releases locate rs34536443 at GRCh37 chromosome 19:10,463,118 and report the same genomic allele direction:

| Summary-statistic release | Effect/other allele | Beta (SE) | OR (95% CI) | Reported p |
|---|---:|---:|---:|---:|
| GCST005527 | C / G | −0.7363 (0.0988) | 0.479 (0.395–0.581) | 9.01 × 10⁻¹⁴ |
| GCST90019017 | C / G | −0.6594 (0.0491) | 0.517 (0.470–0.569) | 4.779 × 10⁻⁴¹ |

Thus the genomic C allele is associated with approximately half the psoriasis odds. This is very strong association, including genome-wide separation from the strongest other variants I examined. For example, the strongest other GCST90019017 variant in the extracted region had beta −0.1699 (p = 1.23 × 10⁻²²), compared with p = 4.78 × 10⁻⁴¹ at the coding variant. A much smaller effect for a nearby correlated variant does not by itself show conditional independence without individual-level genotypes and an LD matrix.

### What the allele does to the protein

On the reverse-strand TYK2 transcript, genomic G>C is coding C>G. GRCh37 rather than GRCh38 was needed here so that coordinates, alleles, and reference annotation agree. Restricting the VEP region query to the reference-to-alternate direction gave coding codons `Ccc/Gcc`, changing **p.Pro1104Ala** in both protein-coding transcripts checked, including ENST00000264818. UniProt annotates residues 897–1176 as TYK2 protein kinase 2 (JH1), placing P1104 in the catalytic-domain region rather than the JH2 domain bound by deucravacitinib. The protective C/Ala allele therefore changes a residue in the canonical catalytic kinase domain.

### Functional measurements for P1104A

MaveDB score sets `urn:mavedb:00001270-a-1`, `-a-6`, and `-a-9` contain modeled effects for about 23,700 TYK2 variants on the IFN-α response in engineered HEK293T cells. I analyzed the released per-variant scores and standard errors; these are modeled near-raw measurements, not literature statements. The IFN-α score is a contrast of log2 fold changes between stimulated and unstimulated variant effects, so a negative score means weaker induction. `urn:mavedb:00001271-a-1` reports an independent abundance estimate on a 0–1 midpoint scale. There were no synonymous variants in these released score tables, so synonymous normalization could not be performed. As controls/comparators I used nonsense variants across TYK2 and the other 19 missense substitutions at Pro1104.

| Condition | P1104A score (95% interval from reported SE) | Median nonsense score | Same-residue context |
|---|---:|---:|---|
| IFN-α, 1 U/mL | −0.088 (−0.377 to 0.201) | −0.228 | 9th least severe of 19 Pro1104 missense changes |
| IFN-α, 100 U/mL | −0.212 (−0.502 to 0.078) | −1.645 | 3rd least severe of 19 |
| IFN-α, 100 U/mL replicate | −0.235 (−0.433 to −0.038) | −1.660 | 3rd least severe of 19 |
| TYK2 abundance midpoint | −0.294 (−0.320 to −0.268) | −0.352 | 2nd least negative of 19 missense changes |

The high-stimulation point estimate corresponds to a retained response of about \(2^{-0.212}=0.86\) relative to the score convention, but one of the two high-dose intervals includes zero and the low-dose interval clearly does. Nonsense variants are far more damaging in the response assay, and P1104A is among the milder substitutions at its own residue. It is therefore a partial functional change, not a proven null. The separate abundance score is reproducibly negative and close in magnitude to the nonsense median on its scale. In a crude linear check across 22,513 missense variants, signaling and abundance correlated weakly (Spearman 0.204); P1104A's signaling residual after that adjustment was +0.313 (71st percentile). This does not prove an intrinsic catalytic defect separate from reduced protein abundance, and it cautions against assigning the psoriasis effect specifically to JH1 catalysis.

The direction is coherent: the protective psoriasis allele produces a substitution that measurably lowers TYK2 abundance and, more moderately and stimulation-dependently, IFN-α response. The measurements do not show that mutating P1104A in primary human immune cells changes a psoriasis phenotype. Nor does the variant scan measure how much TYK2 activity changes per inherited allele in vivo. A formal Mendelian-randomization estimate was therefore not possible from a measured TYK2 exposure; the population result and residue perturbation together provide strong causal-genetic inference under the usual assumption that this coding instrument affects psoriasis through TYK2, but they do not prove that assumption.

The missing work for a definitive causal result is an allele-specific molecular assay in primary skin or relevant immune cells, ideally a cis-pQTL or signaling QTL with the same haplotype, conditional analysis using an LD matrix and individual-level GWAS data, and negative-control traits to assess horizontal pleiotropy. A colocalization analysis with the cis feature would also test whether the psoriasis and molecular signals share a causal variant rather than merely arising in LD.

## Target–drug: TYK2 and deucravacitinib

### Chemical identity

PubChem name resolution maps deucravacitinib and BMS-986165 to CID 134821691. RDKit parsing of the PubChem 3D SDF gives connectivity InChIKey `BZZKEPGENYLQSC-UHFFFAOYSA-N` after removing isotopic labels; the exact PubChem isomeric record is `BZZKEPGENYLQSC-FIBGUPNXSA-N` because of three deuterium labels. RCSB ligand LB7 has the non-isotopic key `BZZKEPGENYLQSC-UHFFFAOYSA-N`. The first 14-key component, which encodes molecular connectivity, is identical. Thus the crystallized entity has the same heavy-atom graph as deucravacitinib, although the structural model does not encode the drug's deuterium isotopes.

### Direct structural measurement

An exact search for RCSB chemical component LB7 returns PDB entry **6NZP**. Its deposited title identifies a crystal structure of TYK2 pseudokinase (JH2) complexed with the LB7 compound. I parsed the coordinates directly and computed heavy-atom distances. The entry has two complete copies of LB7, both at occupancy 1.000. The wwPDB validation record reports:

- resolution 2.35 Å, R 0.189, and Rfree 0.238;
- real-space correlation coefficient (RSCC) 0.964 and 0.955 for the two ligand copies;
- real-space R (RSR) 0.070 and 0.080, and EDIAm 0.631 and 0.541.

Those two separate ligand copies have good density fit at full occupancy. This is direct experimental evidence that deucravacitinib's scaffold occupies TYK2 JH2; a docked pose would not carry those measurements. The diffraction dataset had only 60.98% reported completeness, and the fit statistics do not establish affinity or thermodynamic selectivity.

Geometric contact analysis found 21 protein residues with any heavy atom within 4.5 Å of LB7 in chain A. All are in the JH2 region (UniProt 589–875). Particularly close pairs include LB7 O1 to TYK2 Lys642 NZ (2.882 Å), Ligand N2 to Val690 backbone N (2.930 Å), ligand N5 to Glu688 backbone O (2.975 Å), ligand N6 to Arg738 NH2 (3.074 Å), and ligand O1 to Ser758 OG (3.147 Å). These are measured contact distances; without explicit protonation analysis I do not label each one as a hydrogen bond. The measured contacts and full ligand density establish direct engagement of the JH2 pocket.

### Selectivity: what the measurements do and do not show

I could not promote the single-target structure into evidence against binding to other kinases. Pairwise alignment of the UniProt JH2 domains gave identities of 53.7%, 46.2%, and 47.9% between TYK2 and JAK1, JAK2, and JAK3. Of the 21 LB7-contact positions, 13, 12, and 11 are identical in JAK1, JAK2, and JAK3, respectively (61.9%, 57.1%, and 52.4%). Several highly relevant contact atoms are conserved: TYK2 Lys642, Glu688, Ser758, and Asp759 align to identical residues in all three paralogs. Arg738 differs in JAK1 and JAK2 but is conserved in JAK3. Pocket divergence is therefore compatible with kinase-family selectivity, but conservation of the principal contacts is evidence that a JAK paralog might accommodate a related scaffold. Sequence similarity alone supplies neither the sign nor the magnitude of any binding difference.

The available TYK2 drug-mutagenesis score sets do not close this gap. Their treatments use BMS-986202 and NDI-034858 rather than deucravacitinib. PubChem resolves NDI-034858 to zasocitinib, a different TYK2 inhibitor (CID 137441492), despite some similarly named content; I excluded those stimulated drug scores from inferences about deucravacitinib. They show that this functional TYK2 pocket can be mutagenized in a controlled scan, but transferring those treatment effects to another molecule would be an analogy rather than a measurement. I also excluded PubChem BioAssay rows whose source metadata identified ChEMBL or BindingDB, because those are prohibited sources rather than independent raw measurements.

The missing selectivity experiment is a matched load: the same purified TYK2, JAK1, JAK2, and JAK3 constructs (and preferably a broad kinase panel) exposed to a common concentration series under equivalent ATP, cofactor, and assay conditions, with replicate binding curves or enzyme kinetics. A cellular panel would then distinguish pocket binding from pathway output, because a TYK2/JAK1 heterodimer makes cytokine endpoint potency alone insufficient to assign the inhibited kinase. Co-complexes with the paralog JH2 domains would show whether the steric and electrostatic complementarity is unique to TYK2. Until comparable measurements exist, selectivity is a **structural prediction**, while direct engagement of TYK2 is a **direct experimental measurement**.

## Reproducibility

The principal inputs, sizes, and SHA-256 checksums are in `/app/analysis/inputs_manifest.tsv`. Analysis code is saved beside the downloaded data:

- `remote_subset.py` extracts an exact genomic interval from a sorted archive by byte range.
- `analyze_gwas.py` recomputes the two TYK2 variant estimates and neighboring signals.
- `analyze_mave.py` and `analyze_p1104a_conditional.py` compare P1104A with nonsense, same-residue substitutions, and abundance.
- `identity_check.py`, `structural_analysis.py`, `parse_validation.py`, and `compare_jaks.py` perform graph identity, coordinate contacts, validation parsing, and paralog comparisons.

The numeric outputs used above are in `/app/analysis/results/gwas_tyk2.json`, `mave_p1104a.json`, `p1104a_conditional.json`, `identity.json`, `contacts.json`, `validation.json`, and `jak_pocket_sequence.json`. The scripts operate on the downloaded public records; no result was entered from a curated target, mechanism, or drug–target conclusion.
