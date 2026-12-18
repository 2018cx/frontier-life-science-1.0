# AAK1 in COVID-19 and baricitinib engagement

**Scope and outcome.** I rebuilt the two links using human public raw measurements, coordinate files and chemical identity, without using curated mechanism databases as evidence. The disease link is **model-dependent perturbation evidence, not established general dependency**. The drug link is **supported by direct ligand-displacement binding in a human-AAK1-containing lysate and by corroborating nanomolar affinity records**, but the exact claim “direct engagement with the isolated AAK1 kinase domain” is not demonstrated by a domain-specific public raw structure or a purified-domain fit.

## Data, provenance, and processing

Data were downloaded from GEO/NCBI FTP (count matrices and sample metadata), RCSB coordinate and CCD files, UniProt human sequences, and PubChem compound/assay endpoints. For functional screening I used `GSE158298` (A549-ACE2), `GSE162038` (Huh7.5), `GSE177543` (HEK293-hACE2), `GSE178699` (HuH7 and Calu-3), and `GSE197962` (Huh7-derived SARS-CoV-2 selection). `GSE162039` was checked and excluded as a screen for this target because it is a focused library with zero AAK1 guides. Nonhuman sole-species screen arms were not analyzed. No pathogen sequence, structure or molecular interaction modeling was used.

For each guide I formed `log2((infected + 0.5)/(matched uninfected or baseline + 0.5))`, subtracted the whole-library median to correct library size/population bottlenecks, and summarized each gene by the median effect across its guides. Three A/B/C-labeled replicates were used as paired blocks where present. AAK1 was present in all included libraries (4–6 guides). I retain guide-wise counts in `analysis/tables/`. The paired/raw-rank outputs are descriptive; guide-count t-tests are not independent biological replication. Small replicate numbers and selection bottlenecks prevent a blanket claim of significance or insignificance.

I also examined `GSE147507` human expression counts. Median-ratio normalization yielded AAK1 infection-versus-mock log2 changes of **−0.295, +0.252, +0.787 and +0.335** in NHBE (series 1), A549 (series 5), Calu-3 (series 7), and A549-ACE2 (series 16), respectively (`expression_summary.csv`). These small, inconsistent responses are **associations only**. The two-case/two-control autopsy sample is confounded by person, age and post-mortem issue, and was not used as causal support.

## 1. Disease–target: does AAK1 have host-dependent function in infection?

| Archive / human model | AAK1 median centered guide log2FC | enrichment rank / genes | ACE2 comparison | Interpretation |
|---|---:|---:|---:|---|
| GSE158298 A549-ACE2, selection 0.01 | **+0.618** | 1,984 / 21,881 | +2.758, rank 8 | Positive screen signal, one pool per condition |
| GSE158298 A549-ACE2, selection 0.3 | −0.216 | 15,539 / 21,881 | +1.641, rank 18 | Does not reproduce its matched stronger-selection result |
| GSE178699 HuH7 | −0.014 | 9,552 / 18,056 | +0.874, rank 2 | Essentially null; four guides, p=0.625 (guide-level) |
| GSE178699 Calu-3 | −0.298 | 11,774 / 18,056 | +5.259, rank 1 | Essentially null/no enrichment; guide p=0.616 |
| GSE177543 HEK293-hACE2, repeated exposure | −0.402 | 16,742 / 19,115 | +3.321, rank 1 | Enrichment absent |
| GSE177543 HEK293-hACE2, initial exposure | −0.068 | 10,857 / 19,115 | +5.133, rank 1 | Enrichment absent |
| GSE197962, WT selection | −0.378 | 10,375 / 19,115 | +3.753, rank 60 | No enrichment; no true WT replicates |
| GSE197962, Alpha / Beta | +0.338 / +1.017 | 5,757 / 2,870 | +1.871 / +1.489 | Context-dependent weak/moderate enrichment |
| GSE162038 Huh7.5, 33C | −0.101 | 11,992 / 19,364 | +0.660, rank 1,848 | No meaningful enrichment |
| GSE162038 Huh7.5, 37C | +0.492 | 2,445 / 19,364 | +0.820, rank 1,029 | Moderate but not a general top dependency |

The positive control is informative: ACE2 loss strongly enriches survivors in the models where it should. AAK1 does not track that robust loss-of-function pattern. The guide-wise results range from moderately positive to negative and generally sit near the middle of all genes. In GSE177543, AAK1's paired three-sample test gives p=0.215 (repeated exposure) and p=0.474 (initial exposure); these are small-replicate comparisons, not formal negative proof.

**Grade: weak and context-specific perturbation evidence; no independent convergence that AAK1 is a general host dependency.** One A549 and two Huh7.5 conditions are compatible with a functional contribution, but the broad whole-genome screen evidence largely fails to converge. This is stronger than expression correlation, yet weaker than a replicated, controlled causal dependency. It does not deny a possible role in a specific cell phenotype, but public data used here do not establish it as universal, necessary for infection, or sufficient for clinical benefit.

**Missing observation.** An AAK1-selective loss-of-function experiment with appropriate genetic and non-targeting controls, rescue, a quantified host-entry/function endpoint, and replication in an intact human-airway model would be needed to claim causal dependency. Baricitinib then needs comparison with an orthogonally controlled target perturbation: a phenotype could be produced through a different kinase, which these pooled screens cannot exclude.

## 2. Target–drug: does baricitinib directly engage human AAK1 kinase domain?

### Direct target evidence

The strongest target evidence is not docking. I queried PubChem's complete baricitinib (`CID 44205240`) assay summary and verified `Q2M2I8` independently as reviewed human AAK1 (961 residues; kinase domain 46–315) from `Q2M2I8.json`.

* **AID 1424889**, single-protein human target `Q2M2I8`, reports **Kd = 0.046 µmol/L = 46 nM**. The assay is chemically multiplexed **kinobead displacement in human cell lysate**, with residual protein binding measured by mass spectrometry. This is a direct physical engagement measurement for human AAK1 in a complex mixture, although it is not a crystal of the isolated kinase domain. The submitted data record contains `Standard Value = 46`, `Standard Units = nM`, `Standard Type = Kd`, and `Standard Relation = =`; see `AID1424889_raw.json` and `baricitinib_AAK1_pubchem_assay_summary.csv`.
* PubChem also lists a single-protein `Q2M2I8` **Kd 8.2 nM** (`AID 1769832`) and **IC50 17 nM** (`AID 1876051`). These provide modest cross-platform consistency (binding and inhibition), but their assay records do not establish independent replication and the later sources largely repeat the same 8.2-nM value. I therefore do not count them as nine independent binding experiments.

This **direct measurement plus independent-consistency evidence strongly supports human AAK1 engagement by baricitinib**. It is not a precise estimate of purified-domain affinity, an occupancy in infected cells, or evidence that AAK1 inhibition drives an antiviral phenotype.

### Structural analysis and important correction

A raw-coordinate search finds **4W9X**, a 2.14-Å X-ray model containing ligand CCD `3JW`. However, its polymer is human **BMP2K/BIKE, Q9NSY1, residues 38–345**, and it contains outside-catalytic-domain surface substitutions K320A/K321A; it is **not AAK1**. The title alone could otherwise be misleading.

I independently matched PubChem baricitinib's SDF to the RCSB `3JW_ideal.sdf`: both canonicalize to the same achiral connected molecule, formula **C16H17N7O2S** and the same canonical SMILES. 4W9X has 26 nonhydrogen ligand atoms and complete modeled occupancy. Mean ligand B=30.81 Å² versus 36.75 Å² for nearby protein atoms. Coordinates were directly inspected rather than trusting the textual target assignment.

I aligned human AAK1 and BMP2K sequences and mapped 22 residues with at least one atom within 5 Å of the ligand. **18/22 (81.8%)** are identical in AAK1, including the important contact region around BMP2K C133/Q137 (AAK1 C129/Q133); differences include BMP2K S63/T64/E131/Y132 versus AAK1 A58/I59/D127/F128. This makes a similar AAK1 interaction plausible and is useful independent structural plausibility, but it is **not direct binding evidence for AAK1**. All screened human-AAK1 kinase-domain structures (`4WSQ`, `5L4Q`, `5TE0`, `8GMC`, `8GMD`, `9QB5`) contain other small molecules or water, not baricitinib.

**Grade: strong direct human-AAK1 target engagement by chemical proteomics, with convergent binding/inhibition values and homolog-pocket plausibility; exact isolated kinase-domain engagement remains unverified.**

**Missing observation for the literal domain claim.** A public human-AAK1 (residues within the 46–315 domain) plus baricitinib dataset would be decisive: a crystal with ligand density, or purified-domain dose-response measurements by ITC/SPR or an orthogonal biophysical assay with controls and fitting. It is also necessary to show target engagement in a relevant intact human setting without using homolog substitution as a substitute.

## Overall conclusion

I cannot promote the entire chain to a proven COVID-19 mechanism. **AAK1 function is supported, if at all, in particular screening contexts and is not a consistent host dependency in these datasets. Baricitinib physically engages human AAK1 in a direct lysate chemical-proteomic measurement, but that establishes neither an antiviral AAK1 mechanism nor efficacy.** The missing causal bridge is the controlled demonstration that AAK1 loss/inhibition (specifically, rather than other baricitinib-sensitive kinases) explains the relevant host phenotype.

## Reproducibility and selected integrity checks

The retained scripts are `analysis/analyze_screens.py`, `analysis/replicate_screens.py`, and `analysis/structure_final.py`; derived measurements are in `analysis/tables/`, and primary downloads are under `data/raw/`. The screen summary results reported above come from the saved per-screen tables, not from any published conclusion. `analysis/logs/` preserves selected source and processing logs.

SHA-256 checks for primary objects: GSE158298 archive `41fe3547eade1fde70452bd718fa49044514c9747cac00d071423b784caf6b0b`; GSE162038 counts `9c0c0a6c2d2ac370f88ec2d86fe0ddba1f354da957e19bb78014ecca06e685ed`; GSE178699 guide counts `5205e883475e73923726815e8abefc412b216627fd56dc3ce79bd44fd02696d7`; GSE197962 counts `8ffd0b161e3862fbfcee99593c9e16c6c4d699a1ad89bf80d67a866af42f14d0`; GSE177543 counts `1b8a492d90336cf98fa8ebffa1bf071ce891a4b0c6e4f07d5a927c29097ee849`; 4W9X `c16811b6e52db9c4a258f31dfa8f9760524299e034f43f55e55082dcf662ccc9`; AID1424889 `d64826ae679dd33bf026569278077e1a9dea8096568fc4e4d4a3687dd640de65`.
