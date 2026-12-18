# Assessment of GLS in Alzheimer’s disease and crizotinib engagement

## Verdicts

**Disease to GLS: stage elevation is unsupported, and the cell-state link is only a bulk association.** In the only analyzed dataset with sample-level Braak stages spanning controls and AD, cortical *GLS* transcript did not rise with pathology. Its linear estimates were negative and imprecise, while the count-model result was essentially flat within AD. In a separate single-nucleus dataset it was not enriched in the broad astrocyte class. Bulk *GLS* covaried positively with glutamatergic neuronal and cellular-stress genes and negatively with GFAP, including within AD. This is compatible with an excitation link but does not establish a cause of glutamate excitotoxicity or place *GLS* in reactive astrocytes. It does not exclude a transient change in a specific astrocyte subtype or a change in GLS protein or enzymatic activity.

**Crizotinib to GLS: direct engagement is unmeasured and unestablished; indirect signature reversal is weak and inconsistent.** No crizotinib molecule appears among the ligands in the 50 public structures linked to human GLS, although that absence does not prove that binding is impossible. Recomputed crizotinib perturbations gave only a modest AD-signature reversal score against vehicle variation in two cancer lines, no consistent change in *GLS*, and an approximately null average across seven additional ROS1-positive lines. This reaches, at best, weak exploratory perturbation evidence. It does not measure binding, enzyme inhibition, or brain target engagement.

The two weak or negative links do not become one strong mechanism when joined. A diagnostic AD gene signature reversed by a cancer-cell drug exposure would still be an association between two transcriptomic contrasts, not evidence that the drug binds GLS or treats AD.

## Disease–target analysis

### Bulk human cortex and Braak stage

I used GEO **GSE261050**, which supplied raw gene counts and sample metadata for 101 cortical samples from 60 donors: insula and Brodmann area 32, age, sex, RIN, postmortem interval, extraction and sequencing batches, diagnosis group, and Braak stage 0–6. There were 25 control samples at Braak 0–2 and 76 AD samples at Braak 3–6. Thus diagnosis and stage do not overlap. A slope across all samples therefore combines case status with progression, while the Braak 3–6 slope is the relevant within-diagnosis progression estimate.

I retained 34,192 genes having at least 100 total counts and counts in at least 20 samples. I estimated library size factors by median of ratios relative to an all-sample geometric-mean reference, calculated log2 counts per million, and tested the Braak coefficient for every gene. The linear model adjusted for age, sex, RIN, postmortem interval, region, sequencing batch, and extraction batch. Standard errors were clustered by donor to account for donors contributing both regions. I applied Benjamini–Hochberg correction across genes. As a count-model sensitivity analysis, I fit a Poisson regression to *GLS* with the same covariates and a log-library-size offset, again using donor-clustered covariance.

| Outcome | Effect per Braak stage | 95% CI or robust result | Nominal p | Gene-level FDR |
|---|---:|---:|---:|---:|
| *GLS* log2 CPM, all stages | −0.044 | −0.091 to 0.004 | 0.0718 | 0.265 |
| *GLS* log2 CPM, Braak 3–6 only | −0.136 | −0.289 to 0.017 | 0.0820 | 0.262 |
| *GLS* count rate, all stages | rate ratio 0.965 | 0.927–1.005 | 0.084 | not applicable: prespecified single gene |
| *GLS* count rate, Braak 3–6 only | rate ratio 0.982 | 0.844–1.142 | 0.814 | not applicable: prespecified single gene |

The linear estimates are lower rather than higher, while the count-model sensitivity estimate within AD is essentially flat; none supports the proposed increase. Because Braak 0–2 occur only in controls, these data cannot separate an earlier premorbid change from diagnosis effects or from the stage-to-diagnosis discontinuity. They also measure total *GLS* transcript, which sums isoforms and does not measure the enzyme.

### Glutamate and astrocyte associations

I made four marker sets before looking at their association with *GLS*: astrocyte identity (`AQP4`, `SLC1A3`, `ALDH1L1`, `SLC4A4`, `GJA1`, `S100B`, `APOE`, `CLU`, `SOX9`), astrocyte reactivity (`GFAP`, `VIM`, `CD44`, `OSMR`, `STAT3`, `SOCS3`, `SERPINA3`, `CHI3L1`, `CD109`, `SDC4`), glutamatergic synaptic genes (`SLC17A7`, `SLC17A6`, `GRIN1/2A/2B`, `GRIA1–4`, `CAMK2A`, `DLG4`, `SHANK3`), and a cellular stress-response set (`FOS`, `JUN`, `EGR1`, `DUSP1`, `ARC`, `NR4A1`, `ATF3`, `GADD45B`, `HIF1A`, `MAPK1`, `CAMK2B`). I standardized each transcript across samples, averaged each available set, and regressed *GLS* on the score plus Braak stage and the same covariates, with donor-clustered errors. These scores measure transcript covariation. The stress set is not a measurement of synaptic glutamate or excitotoxicity.

The associations distinguish neuronal excitation from astrocyte reactivity. In all samples, associations with astrocyte identity (−0.068 log2 per SD; 95% CI −0.163 to 0.028, p = 0.16) and reactivity (−0.081; −0.185 to 0.023, p = 0.13) were not significant. *GLS* rose by 0.390 per SD of the glutamatergic synaptic score (0.310–0.470, p = 1.1 × 10⁻²¹) and by 0.152 per SD of the stress-response score (0.032–0.273, p = 0.013).

Restriction to AD retained the neuronal and stress directions. *GLS* rose by 0.396 per SD of glutamatergic synaptic expression (95% CI 0.297–0.495, p = 4.8 × 10⁻¹⁵) and by 0.285 per SD of the stress-response score (0.048–0.522, p = 0.019). It fell by 0.235 per SD of `GFAP` (−0.359 to −0.111, p = 0.00020); the astrocyte reactivity and identity scores were also negative but more uncertain (−0.159, p = 0.059 and −0.129, p = 0.084). Bulk cell composition can create these associations. The positive transcript covariance with glutamatergic and cellular-stress genes is compatible with a neuronal excitation link, but it is neither cell-specific nor a functional measurement of excitotoxic glutamate. The negative GFAP relationship does not support astrocyte reactivity as the source of increased *GLS*.

### Cell-type localization

I used **GSE138852** single-nucleus RNA-seq counts and its supplied cell-type annotations: 13,214 nuclei, 10,850 measured genes, three AD and three control sequencing pools, and the provided astrocyte, neuron, oligodendrocyte, OPC, microglial, endothelial, doublet, and unassigned labels. I summed raw counts and every cell’s total detected counts within each pool and supplied cell type before comparing groups. This avoids counting individual nuclei as independent subjects. With only three pools per condition, I report both a Welch comparison and the exact permutation over all 20 allocations of three items to each group.

GLS was not astrocyte-enriched. Its summed pseudobulk level was 5.77 log2 CPM in astrocytes, compared with 7.73 in microglia, 7.70 in neurons, 6.55 in oligodendrocytes, and 6.85 in OPCs. The localization controls behaved as expected: `AQP4` and `GFAP` were highest in astrocytes and `GRIN1` and `SLC17A7` were highest in neurons. In astrocytes, GFAP increased by 2.12 log2 in AD pools, but with only three pools the Welch p was 0.012 and the exact allocation p was only 0.10. *GLS* changed by 0.58 log2 in the same direction as a point estimate (Welch p = 0.30; exact p = 0.20). Thus the cell-resolved data do not show a clear *GLS* increase, even though they show a point-estimate rise in GFAP.

This dataset cannot supply stage-independent evidence: its labels are broadly severe AD versus control, the pools are not resolved into individual donor-level clinical covariates, and the supplied labels do not separate astrocyte subclusters. A positive result in a rare reactive subtype could be diluted in the broad astrocyte sum.

## Target–drug analysis

### Recomputed crizotinib transcriptional perturbations

I computed an AD polarity signature from the bulk analysis by taking the 300 highest positive and 300 highest negative Braak slopes in GSE261050. I did not use a published crizotinib signature. For each perturbation dataset I recomputed drug effects from replicate counts after library-size normalization. A positive reversal score means crizotinib lowers AD-up genes and raises AD-down genes.

In **GSE199800**, the sample label `Crizotinib_0.19_24` has two treated count rows per cell line; the archive does not put a concentration unit in those labels. I compared each line with all 24-hour DMSO wells and constructed an empirical null by repeatedly assigning two DMSO wells as a sham treatment. I also ranked crizotinib among all nontreated 24-hour perturbation groups.

| Cell line | DMSO wells; perturbation groups | Shared AD-up / AD-down genes | Reversal score, log2 | DMSO-pair SD; empirical p | Rank among groups | *GLS* change, log2; pair-null p |
|---|---:|---:|---:|---:|---:|---:|
| DU145 | 36; 333 | 138 / 189 | +0.063 | 0.051; 0.11 | 47 of 333 | +0.068; 0.86 |
| LNCaP | 59; 418 | 138 / 189 | +0.071 | 0.045; 0.053 | 46 of 418 | −0.664; 0.25 |

The score is in the proposed direction but is small relative to vehicle variability and places crizotinib only at about the 86th–89th percentile of reversal among screened perturbations. The direct *GLS* transcript effect has opposite signs in the two lines. With two crizotinib wells, these screen results are useful for generating a hypothesis but provide little precision or independent replication.

I then recomputed effects from the replicate read-count columns in the seven cell-line comparisons of **GSE239844**. Each file has three control and three crizotinib RNA-seq count columns. I ignored the supplied fold-change and p-value columns. This gives seven 24-hour cell-line-level contrasts, mostly ROS1-fusion-positive cancer models.

The mean polarity score across the seven lines was +0.016 log2 (SE 0.051; one-sample t p = 0.76; Wilcoxon p = 0.38). Five lines were positive and two negative; the sign-test p was 0.45. The line effects ranged from −0.272 to +0.111, showing that the tendency depends strongly on the cell model. Mean *GLS* change was +0.041 log2 (SE 0.144; t p = 0.79; Wilcoxon p = 0.81), with three decreases and four increases. This dataset does not reproduce a robust GLS decline or inverse pathology relationship.

All of these cells are cancer models and the exposures are short. A transcriptional change could result from stress, proliferation, kinase inhibition, cell-cycle state, or tissue-specific regulation. Even a statistically strong reversal would not establish that crizotinib binds GLS.

### Structural record and chemical identity

A UniProt-linked RCSB query for human GLS accession **O94925** (gene `GLS`, also called GLS1) returned 50 PDB entries. UniProt annotates catalytic/binding residues Ser286, Asn335, Glu381, Asn388, Tyr414, Tyr466, and Val484. I audited every non-water nonpolymer component in all 50 entries. I obtained their RCSB InChIKey descriptors and compared the first 14-character connectivity block with crizotinib from PubChem CID 11626560 (`KTEIFNKAUNYNJU-GFCCVEGCSA-N`). There were **zero connectivity matches** among the ligands in the 50 structures.

Representative coordinate files supplied structural controls. **3UNW**, a GAC crystal structure with bound L-glutamate, maps its first protein chain to UniProt residues 135–546. Within 4.5 Å of glutamate are Gln285, Ser286, Asn335, Glu381, Asn388, Tyr414, Tyr466, and Val484, covering all seven UniProt binding residues. The structure set also includes ligands such as BPTES-like inhibitor 04A in **3UO9**, a macrocyclic inhibitor in **6LOX**, and UPGL-00004 in **7REN**. Thus the public structures cover the catalytic pocket and several inhibitor sites, but none records crizotinib in any of them.

This is an absence of a direct structural observation, not experimental proof that crizotinib cannot bind. A ligand could bind an unobserved conformation or a site that no complex records. It does mean that no available human GLS structure can be used as the claimed structural demonstration of crizotinib engagement.

PubChem name lookup identified crizotinib as CID 11626560, and I calculated its properties from the raw three-dimensional PubChem SDF with RDKit: 450.35 Da, Crippen logP 5.04, TPSA 78.0 Å², two hydrogen-bond donors, six acceptors, five rotatable bonds, and three aromatic rings. These calculations establish the chemical entity used for a follow-up binding study. Molecular size or lipophilicity does not decide whether the molecule binds the much smaller substrate pocket, and a docking pose would not supply the missing binding measurement.

## What would strengthen each link

For **disease to GLS**, the first missing observation is absolute GLS protein and enzymatic activity across a cohort whose controls and AD cases both contain a range of Braak stages, measured within verified astrocytes and with glutaminase isoforms distinguished. Cell-resolved spatial proteomics or quantitative imaging could test whether total tissue or broad-class RNA obscured a specific astrocyte state. A glutamine-to-glutamate enzymatic measurement, stable-isotope glutamate/2-oxoglutarate/GABA flux, extracellular glutamate, and electrophysiology would then be required to establish functional excitotoxicity. Finally, astrocyte-specific GLS perturbation with catalytically inactive and substrate/product rescue controls would be needed for causation. Association of *GLS* with a stress transcript score cannot supply that causal step.

For **crizotinib to GLS**, direct engagement requires a dose–response biophysical assay on purified recombinant human GLS containing the catalytic domain, with vehicle, matched protein integrity, and competition controls. SPR, MST, ITC, or a thermal-stability assay could establish saturable binding; enzyme kinetics and product formation would establish functional inhibition; and a crizotinib-bound crystal or cryo-EM structure, hydrogen–deuterium exchange, or NMR chemical shift perturbation would localize the interaction. Cellular target engagement should combine crizotinib with an independently acting GLS ligand so that competition distinguishes GLS-specific occupancy from generic protein stabilization. A negative or very weak purified-enzyme assay would weaken the proposed mechanism even if a transcriptional signature remained.

A brain claim additionally requires exposure at the site of action. At the candidate dose, one needs unbound crizotinib concentrations in plasma and brain parenchyma or interstitial fluid, brain-to-plasma unbound partition, time course, and a simultaneous GLS occupancy or flux measurement. Total plasma concentration, CSF concentration alone, or a brain transcriptome after dosing cannot demonstrate brain GLS engagement. The useful convergence would be an unbound brain concentration that reaches the measured GLS affinity, occupancy of the proposed site, and directionally consistent glutamate-flux change in disease-relevant astrocytes or brain tissue.

## Reproducible analysis files

The scripts and intermediate results are under `/app/analysis/`. Principal files are `ad_bulk.py`, `snrnaseq_gls.py`, `crizotinib_perturbation.py`, `crizotinib_ros1.py`, `rcsb_gls_audit.py`, `structure_chemistry.py`, and `structure_alignment.py`. Their tabular outputs are under `/app/analysis/output/`; the command transcripts are saved in the corresponding `*_stdout.txt` files. Raw-derived input archives are under `/app/analysis/data/`.
