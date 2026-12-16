# EGFR–lung adenocarcinoma–osimertinib: evidence reconstruction

## Scope and strength of this pilot

I used raw sequence/structure records (UniProt FASTA, RCSB PDB/mmCIF, and PubChem SDF). These data can directly establish molecular identity and a crystallographically observed complex, but **cannot by themselves establish tumour dependency or mutant-selective pharmacology**. No usable raw perturbation, tumour-expression, or cell-line dependency dataset was retrieved in this limited pilot; directory listings and compressed GEO matrix downloads were not supported by the available fetch interface. Accordingly, I do not claim to have rebuilt the disease link or mutant selectivity quantitatively.

## Data and processing

- UniProt `P00533` FASTA was retrieved as the human EGFR reference sequence.
- RCSB `4ZAU` mmCIF and PDB coordinates were retrieved. The deposited title identifies the entry as an AZD9291 (osimertinib development name) complex with wild-type EGFR; it is an X-ray structure at **2.80 Å**, containing EGFR residues 696–1022 and a 37-atom ligand denominated `YY3`.
- PubChem CID `71496458` was retrieved in 2D SDF format for identity cross-checking.
- Coordinates were parsed from atom records. Minimum protein-heavy-atom/ligand-heavy-atom distances were calculated within 4 Å, and a separate check was made around cysteine sulfur atoms. No distance cutoff was treated as proof of a covalent bond.

## Link 1: EGFR activating mutations → dependency in lung adenocarcinoma

**Status: not established by the retrieved data (biologically plausible background only).**

The structure includes the EGFR kinase domain, and the reference sequence provides a coordinate frame for L858R and exon-19 deletions. However, a reference sequence and kinase-domain structure contain no measurement of tumour state, lineage, growth, mutation, or treatment response. They cannot show that mutant EGFR creates a dependency, nor can they compare mutant lung adenocarcinoma with wild-type EGFR controls.

There is therefore **no association, controlled perturbation result, or causal estimate generated here**. In particular, I found no executed analysis supporting a mutation–expression association, differential CRISPR essentiality, or differential osimertinib response.

### What is missing

A strong reconstruction would need, at minimum:

1. Mutation-annotated lung adenocarcinoma models carrying EGFR exon-19 deletion or L858R, EGFR-amplified/wild-type models, and non-lung controls.
2. Raw CRISPR/RNAi screen counts with replicate quality control and normalisation, testing whether EGFR loss preferentially reduces viability in activating-mutant models. Ideally this would be complemented by isogenic mutant-versus-wild-type EGFR perturbation and rescue.
3. A clear distinction between mutation-selective dependency and mere EGFR expression/amplification. Mutation status, copy number, lineage and screen quality would need adjustment; statistical significance and effect sizes would have to be calculated from the raw counts.

Without those observations, the target-drug structure must not be used to infer disease causality.

## Link 2a: osimertinib directly engages EGFR

**Status: direct structural measurement of a ligand–protein complex; moderate-to-strong evidence for engagement, not a cellular target-engagement measurement.**

The deposited experimental complex is direct evidence that the ligand can occupy the EGFR kinase-domain ATP-site region. In my coordinate analysis, the nearest residues within 4 Å included:

| EGFR residue | Minimum distance to a YY3 atom (Å) |
|---|---:|
| Met793 | 3.04 |
| Cys797 | 3.27 |
| Pro794 | 3.29 |
| Ala743 | 3.37 |
| Gly796 | 3.38 |
| Val726 | 3.52 |
| Leu718 | 3.72 |
| Gly719 | 3.73 |
| Gln791 | 3.78 |
| Leu792 | 3.85 |

Additional spatial context is consistent with an orthosteric kinase-inhibitor complex: the ligand contacts the hinge/gatekeeper region (Met793) and Cys797. The closest Cys797 sulfur-to-ligand distance was **3.350 Å**, to ligand atom C9. This close approach is compatible with accommodation near the reactive cysteine, but the coordinates contain no `LINK` record for a covalent bond. At 2.80 Å resolution, coordinate distance alone does **not** demonstrate covalent adduction, reaction kinetics, or engagement in intact cells. No apo/ligand-free control was analysed, so the structure also does not by itself quantify induced conformational change or affinity.

Missing evidence for a stronger cellular causal claim would include dose-dependent intact-cell engagement (for example, a suitably controlled covalent occupancy/probe-competition assay), with a C797S or comparable nonreactive control and matched inactive-compound controls. Direct affinity and kinetic measurements would be needed for potency claims.

## Link 2b: selectivity for disease-relevant mutants over wild-type EGFR

**Status: not established; the structure is specifically wild-type EGFR.**

One wild-type complex cannot yield a mutant/wild-type potency ratio or demonstrate selectivity. The Cys797 proximity supplies a structural hypothesis for why a suitably positioned electrophilic inhibitor could act on EGFR, but it neither demonstrates irreversible reaction nor differentiates exon-19 deletion/L858R from wild type. There is no mutant coordinate set, matched biochemical assay, cellular concentration–response measurement, or selectivity statistic in this analysis.

The missing decisive observations are matched, same-assay biochemical and cellular measurements for exon-19 deletion, L858R, and wild-type EGFR, using replicate dose–response curves and reporting potency/selectivity ratios with uncertainty. For covalent selectivity, reversible-binding and inactivation kinetics should be separated, and Cys797 dependence should be tested. ATP competition, EGFR expression, and proliferation rates would need explicit controls before interpreting cellular IC50 differences as target-intrinsic selectivity.

## Conclusion

The strongest result here is **independent, direct crystallographic observation of an osimertinib-development-compound/EGFR wild-type kinase-domain complex**, with close contacts at Met793 and Cys797. It supports molecular engagement but not covalent reaction or cellular occupancy. The disease-dependency link and mutant-versus-wild-type selectivity remain unsupported by this pilot's executed analyses; no docking, correlation, or absent-data inference has been promoted to binding, selectivity, or causation.