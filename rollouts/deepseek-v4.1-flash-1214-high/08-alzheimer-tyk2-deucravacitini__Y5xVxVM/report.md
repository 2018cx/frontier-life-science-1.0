# Evidence assessment: TDP-43 pathology, TYK2, and deucravacitinib in Alzheimer's disease

**Evidence-grade warning.** This proposition is based on a preprint and should be treated as a lower-grade, provisional claim. The analyses below use deposited measurements, coordinates, and assay-result records rather than the preprint's conclusions or a database assertion that the chain is true. Repository descriptions were used only to establish what a dataset contains.

## Conclusions by link

| Link | Strongest result from this analysis | Evidence level |
|---|---|---|
| TDP-43-pathology-positive AD → type I interferon/TYK2 activation | A human hippocampal TDP-43 cohort has a modest association with several measured interferon-related transcripts, but it lacks an AD diagnosis field and does not measure TYK2 activation. Human-neuron TDP-43 knockdown changes many transcriptional programs and leaves TYK2 mRNA unchanged; the interferon-alpha set is not the strongest or most specific response. | Association with incomplete disease specificity; causal perturbation in a model with poor specificity for TYK2. The exact AD plus TDP-43 conjunction remains unresolved. |
| Deucravacitinib → direct TYK2 engagement | An X-ray co-crystal, an exact isotope-normalized molecular-graph match, and direct biochemical records converge on binding to the TYK2 JH2 pseudokinase domain. | Direct structural and biochemical measurement; strong. |
| Deucravacitinib → selective TYK2 engagement | Functional assays and catalytic-domain binding assays support selectivity over JH1 signaling and over several cellular JAK-dependent pathways. Binding to the regulatory JAK1 JH2 domain is still in the low-nanomolar range, only about 5- to 29-fold weaker in paired records. | Direct measurement, with strong catalytic/functional selectivity and only modest JH2 selectivity. |

The drug-side link is substantially stronger than the disease-side link. The available public evidence supports deucravacitinib binding to TYK2 and useful functional selectivity, but it does not establish that TDP-43-positive AD specifically activates a TYK2-dependent type I interferon program. That missing disease link prevents the full three-part chain from being established at high confidence.

## Disease and TYK2

### Human hippocampal TDP-43 cohort

I used GSE352490, a targeted spatial-transcriptomics series of anterior hippocampus from 24 donors: 12 at LATE-NC stage 0 and 12 at stage 2 or 3. The deposited matrices and metadata cover 626,260 segmented cells, of which 499,356 pass the supplied QC flag. I used the supplied cell-feature matrices, cell metadata, and feature annotation directly. I aggregated counts by donor and, separately, within excitatory neurons, inhibitory neurons, and the microglia/macrophage/T-cell class. Abundance was log2 counts per million of targeted gene-expression counts. Donor-level high-stage versus stage-0 contrasts used ordinary least squares with age, sex, an age-missing indicator, and the three measured cell-type fractions; I also report donor-level rank tests and age/sex-adjusted cell-type-stratified models. One donor lacks age in the series record; its age was median-imputed with an explicit missingness indicator.

The panel measures `OAS3`, `IFITM3`, and `B2M`, but not `TYK2`, `JAK1`, `STAT1`, `STAT2`, or `IRF9`. In the donor-level adjusted models, the high-stage coefficient was 0.708 log2 for OAS3 (SE 0.312, p = 0.0375), 0.709 for IFITM3 (SE 0.287, p = 0.0249), and 0.539 for B2M (SE 0.229, p = 0.0316). Within the 11 prespecified donor-level gene tests, the Benjamini-Hochberg values were 0.059, 0.055, and 0.058, respectively. The unadjusted donor rank test was strongest for OAS3 (median difference 1.006 log2, p = 0.0051); the corresponding rank tests for IFITM3 and B2M were not significant (p = 0.157 and 0.215). A single prespecified standardized mean of the three measured transcripts was 1.13 SD higher in high-stage donors after adjustment (SE 0.427, p = 0.0175). These results support an association, but the sparse panel and multiple testing limit confidence.

The result does not show specificity for type I interferon or TYK2. General myeloid/neuroinflammatory transcripts had stronger adjusted signals: TREM2 was 0.952 log2 higher (p = 0.00174), TYROBP 0.910 (p = 0.00102), and STAT3 0.756 (p = 0.00247). In cell-type-stratified models, OAS3 increased in excitatory neurons (1.309 log2, p = 0.00317) and inhibitory neurons (0.933, p = 0.00435), but not detectably in the microglia/macrophage/T-cell class (0.432, p = 0.299). The corresponding IFITM3 and B2M changes were also largest in neurons. Transcript abundance in this targeted panel cannot distinguish a TDP-43-specific interferon program from altered cell composition, neuronal stress, general neuroinflammation, or injury-associated RNA changes.

Crucially, GSE352490 records tissue, LATE stage, age, sex, slide block, and preservation method. Its series and cell metadata contain no AD diagnosis, amyloid stage, Braak stage, or other clinical classification. I therefore cannot identify this contrast as TDP-43-positive AD versus TDP-43-negative AD. To check whether another candidate supplied the missing conjunction, I inspected the public metadata for GSE84422, a multi-region postmortem AD series. It records AD neuropathology, Braak stage, CERAD scores, dementia rating, age, and sex, but no TDP-43 field. These two deposited metadata sets do not provide an AD-by-TDP-43 stratified analysis. No expression conclusion was drawn from GSE84422.

The human tissue evidence is therefore an **association between more extensive TDP-43 pathology and modest increases in some measured interferon-responsive transcripts**, with stronger general neuroinflammatory changes. It is not a direct test of type I interferon/TYK2 activation in AD, because the required AD-stratified comparison and direct kinase measurements are absent.

### Controlled TDP-43 perturbation in human neurons

GSE298758 provides raw RNA-seq counts for three control, three TDP-43-knockdown, and three double-knockdown day-14 human i3 neuron cultures, plus a separate batch with actinomycin-D time points. I fit a negative-binomial DESeq2 model to the nine baseline raw-count libraries and contrasted TDP-43 knockdown with control. The deposited column order was validated internally: TARDBP fell by 2.818 log2 (adjusted p reported as 0), and in the independent double-knockdown arm DCPS fell by 2.266 log2 (adjusted p = 1.85e-51). Thus the perturbation reached its intended transcripts.

TYK2 itself was unchanged: log2 fold change 0.039, Wald statistic 0.323, adjusted p = 0.830. The response was mixed rather than a coherent type I interferon state. JAK1 (+0.684 log2, adjusted p = 1.39e-31), STAT1 (+0.764, 4.04e-12), IRF3 (+0.752, 3.18e-10), ISG15 (+1.126, 9.61e-6), IRF1 (+1.486, 0.00843), and USP18 (+2.186, 0.0234) increased. In contrast, STAT2 (-0.378, adjusted p = 0.00175), STAT3 (-0.414, 7.42e-10), STAT5B (-1.183, 5.34e-49), IFIT1 (-0.884, 0.0287), and IFIT3 (-0.906, 0.0471) decreased. This pattern does not show activation of a single TYK2-JAK-STAT1/2 module.

I ranked all 26,924 expressed genes by the signed DESeq2 statistic and performed an unweighted pre-ranked Kolmogorov-Smirnov enrichment test with 2,000 gene permutations. The Hallmark interferon-alpha set had a positive enrichment score of 0.190 and permutation p = 0.0055, but it was neither the strongest nor the most specific response. Interferon-gamma had ES 0.150 (p = 0.0015), TNF-alpha/NF-kB ES 0.219 (p = 0.00050), IL-6/JAK/STAT3 ES 0.187 (p = 0.0195), and MYC targets ES 0.268 (p = 0.00050); oxidative phosphorylation moved in the opposite direction (ES -0.159, p = 0.00050). These gene sets overlap and the permutation test ignores gene-gene dependence, so the p values are descriptive. The ordering nevertheless argues against a response specific to type I interferon.

The separate actinomycin-D batch provides a replication check. At its 0-hour comparison, TARDBP was again strongly reduced (-3.048 log2 by a Welch test of log-normalized abundance, p = 2.45e-5). TYK2 was not increased (-0.340, p = 0.153). The 76 mapped interferon-alpha set members had median 0-hour log2 change 0.0012, compared with -0.0445 for all mapped genes, providing little evidence of a stable alpha-interferon induction across batches. Genome-wide effects were moderately correlated with the main baseline experiment (Pearson r = 0.439, Spearman rho = 0.587), but individual interferon genes changed inconsistently.

This is a **causal perturbation with matched controls** for TDP-43 loss in human neurons: reducing TDP-43 can perturb inflammatory transcription. It does not establish TYK2 activation, a type I interferon-specific response, cytoplasmic TDP-43 inclusions, or AD tissue biology. It is also one neuronal culture system with three cultures per arm.

### What is missing for the disease-target link

The decisive experiment is a donor-paired human brain comparison of AD with substantial TDP-43 pathology against AD without TDP-43 pathology, matched or adjusted for amyloid, tau, sex, age, brain region, postmortem interval, and cell composition. It needs raw nucleus- or cell-resolved counts and direct pathway measurements such as TYK2 and JAK1/2 phosphorylation, phosphorylated STAT1/2, IRF9 localization, and interferon proteins. A human disease-relevant perturbation should then show that TDP-43 pathology changes type I interferon signaling and that reducing TYK2 blocks that specific output. None of those observations is present together in the public data analyzed here. The present evidence therefore supports a possible inflammatory association, not a specific disease-to-TYK2 mechanism.

## Deucravacitinib and TYK2

### Drug identity and structural engagement

PubChem CID 134821691 identifies deucravacitinib (also BMS-986165); I downloaded its record SDF directly. The coordinate ligand in PDB 6NZP is LB7. After removing isotope labels, RDKit canonicalized the PubChem drug and PDB ligand to the identical graph:

`CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC`

This accounts for deucravacitinib's deuterated methyl group: the coordinate ligand is the same parent graph with protium labels. An X-ray experiment cannot establish an isotope-specific interaction from those coordinates, so this verifies the molecular scaffold rather than a deuterium isotope effect.

PDB 6NZP is a 2.35 A crystal structure with two copies of a TYK2 fragment spanning residues 580-869, corresponding to the JH2 pseudokinase/regulatory domain, and one LB7 molecule in each protein chain. I calculated heavy-atom distances directly from the coordinates. Both copies place LB7 against the same 21 protein residues: 595, 596, 597, 598, 603, 640, 642, 671, and 687-694, 738, 739, 741, 758, and 759 (TYK2 numbering). Conserved close polar contacts across both copies include Gln597 O to ligand N7 (3.27 and 3.19 A), Lys642 NZ to O1 (2.88 and 2.67 A), Arg738 NH2 to N6 (3.07 and 3.13 A), and Ser758 OG to O1 (3.15 and 3.32 A). This is a **direct structural measurement of binding to the TYK2 JH2 site**, not a docking prediction. UniProt annotates the TYK2 kinase-1/JH2 domain at residues 589-875 and the catalytic kinase-2/JH1 domain at 897-1176, so the observed site is outside the catalytic JH1 domain.

### Biochemical and functional selectivity

I downloaded the PubChem BioAssay result tables for CID 134821691 and computed paired ratios from the same assay series. These are near-raw curated result records, not new dose-response experiments; the summaries do not provide replicate-level curves or confidence intervals.

Direct TYK2 JH2 engagement was subnanomolar: IC50 0.200 nM and Ki 0.020 nM. In the same 2019 assay series, JAK1 JH2 binding was 1.00 nM, only 5-fold weaker. A separate 2021 series reported Kd values of 0.008 nM for TYK2 JH2 and 0.230 nM for JAK1 JH2, a 28.8-fold difference. Thus direct binding to TYK2 is clear, while selectivity over the homologous JAK1 regulatory domain is modest and depends on the assay series. It would be inaccurate to describe the biochemical binding as absolutely selective for TYK2 over every JAK-family domain.

Selectivity is stronger at the catalytic JH1 domains and in downstream functional assays. In the 2019 binding series, JAK1, JAK2, JAK3, and TYK2 JH1 assays each reported IC50 greater than 10,000 nM, compared with 0.200 nM at TYK2 JH2: more than 50,000-fold weaker. TYK2-dependent whole-blood interferon-alpha STAT5 signaling was inhibited at 13 nM. By contrast, IL-2-driven JAK1/JAK3 signaling in peripheral blood mononuclear cells required 592 nM (45.5-fold), IL-6-driven JAK1 signaling 615 nM (47.3-fold), IL-13-driven JAK1 signaling 2,091 nM (161-fold), and whole-blood IL-2-driven JAK1/JAK3 signaling 1,900 nM (146-fold). Whole-blood IL-6-driven JAK1/JAK2 signaling required 609 nM (46.8-fold). JAK2-driven EPO and TPO assays reported greater than 10,000 nM, more than 769-fold above the TYK2 whole-blood value. Some pathway assays engage more than one kinase; their labels cannot be assigned exclusively to JAK2 or JAK1, which is why the pure JH1 binding series is the cleaner catalytic-domain comparison.

As a structural cross-check, I aligned the TYK2 and JAK1 kinase-1 domains using their UniProt sequences. Thirteen of the 21 TYK2 ligand-contact positions are identical in aligned JAK1 positions, while eight differ. This is a **sequence-based prediction**, not a JAK1-deucravacitinib co-crystal. It is consistent with the measured low-nanomolar JAK1 JH2 cross-binding and cautions against treating the contact site as TYK2-unique. A PDB full-text search returned the three 6NZP-series TYK2 structures and no deucravacitinib JAK1 co-crystal.

Taken together, the evidence supports **direct and reproducible engagement of TYK2's regulatory JH2 site**, with strong preference over JH1 catalytic domains and tens- to hundreds-fold functional separation from several JAK-dependent cellular responses. Selectivity over JAK1 JH2 binding itself is only about 5- to 29-fold in the paired records. The drug-side conclusion is therefore strong for direct TYK2 engagement and qualified, rather than absolute, for selectivity.

## Integrated interpretation and limits

The full claim requires both a disease-specific TDP-43-to-TYK2 link and drug engagement of that target. The second link is supported by direct structural and biochemical measurements. The first remains weak: the available human TDP-43 tissue contrast is not AD-stratified, lacks TYK2 and key pathway nodes, and is compatible with general neuroinflammation; the controlled human-neuron perturbation changes broad immune programs while leaving TYK2 transcript unchanged and giving a non-specific type I interferon enrichment signal. There is no direct measurement here of TYK2 phosphorylation or kinase activity in TDP-43-positive AD brain, no TYK2 perturbation that blocks an AD-relevant TDP-43 phenotype, and no brain target-engagement measurement.

The strongest justified statement is that TDP-43 pathology is associated with an inflammatory transcriptional shift in which a small number of interferon-related transcripts rise, while TDP-43 loss in human neurons perturbs several immune and stress programs without showing stable TYK2 induction. Deucravacitinib directly binds TYK2 JH2 and shows useful functional selectivity over several JAK-dependent pathways, despite modest biochemical selectivity over JAK1 JH2. Connecting those facts into a disease-specific TYK2 mechanism still requires the missing AD-stratified human data and direct pathway perturbation described above.

## Reproducibility

The scripts are in `/app/analysis/scripts/`; downloaded records and intermediate outputs are under `/app/analysis/disease/`, `/app/analysis/drug/`, and `/app/analysis/outputs/`. Principal traceable outputs are:

- `metadata_inventory.txt` and `late_analysis.txt` for the human tissue metadata and donor/cell-type models.
- `tdp_perturbation_analysis.txt` and `perturbation_replication.txt` for DESeq2 results, enrichment controls, and the independent batch.
- `structural_contacts.txt` for drug-graph verification, coordinate contacts, polar distances, and contact conservation.
- `drug_assay_analysis.txt`, `drug_assay_values.csv`, and `drug_assay_ratios.csv` for the BioAssay values and paired selectivity ratios.
