# Rebuilding the PRMT5–pemrametostat chain in ER-positive, RB-deficient breast cancer

## Decision

The **target–drug link is direct and strong**. Structural and biochemical measurements independently show that pemrametostat occupies the human PRMT5 catalytic cleft and inhibits PRMT5 at nanomolar concentrations.

The **disease–target link is incomplete**. Perturbation data show that PRMT5 is a real dependency in breast-cancer models, including an ER-positive MCF7 screen. They do not show selectivity for ER-positive, RB-deficient breast cancer. Among the models for which ER expression and high-confidence RB loss could both be measured, there were no ER-positive, RB-deficient models to test. ER expression itself showed no association with PRMT5 dependency, and RB loss without ER expression did not produce a stronger PRMT5 dependency.

| Link | What the data reach | Conclusion |
|---|---|---|
| PRMT5 perturbation in breast models | Perturbation with an empirical screen-wide null and cross-platform replication | PRMT5 loss reduces fitness in many models, but the effect is broadly distributed |
| Selective dependency in ER-positive, RB-deficient models | Association analysis plus an incomplete genotype table | Not established; the decisive joint genotype group is absent, and measured proxies show no enrichment |
| Pemrametostat binding to human PRMT5 | Direct structural measurement, with deposited ligand-density and geometry statistics | Strong: the drug is resolved in the PRMT5 catalytic cleft |
| Enzymatic inhibition | Direct biochemical measurements in independent assay formats | Strong: consistent nanomolar inhibition |

The public evidence therefore supports **PRMT5 as an engaged, inhibitable target in breast cancer**, but it does not establish **ER-positive, RB-loss-selective dependency**.

## Disease–target analysis

### Measurements and genotype definitions

I started from the Sanger Cell Model Passports model list, which contained 82 breast models. I obtained median TPM and read counts for *ESR1*, *PGR*, *RB1*, *ERBB2*, and *PRMT5* from the Cell Model Passports RNA-seq API. An ER-positive model was operationally defined as *ESR1* TPM ≥5. This cutoff lies in the gap between the main ESR1-high and ESR1-low distributions; *PGR* was retained as an orthogonal transcript check. Among 46 scored models with measured ESR1, 10 met this definition, and 9 of those 10 also had PGR ≥0.1, compared with 1 of 36 below the cutoff. Results were also checked at ESR1 cutoffs of 0.5, 1, 2, 5, and 10 TPM.

High-confidence RB loss required either:

1. RB1 total copy number 0; or
2. a nonsense, frameshift, splice, stop, start, or loss-of-function RB1 variant with VAF ≥0.6 together with total copy number ≤1.

Three models met this definition:

- **HCC1937:** RB1 essential splice variant, VAF 0.98, total copy number 1; ESR1 3.09 TPM and PGR 0.
- **MDA-MB-468:** RB1 total copy number 0; ESR1 1.42 TPM and PGR 0.
- **DU-4475:** RB1 total copy number 0; ESR1 0.11 TPM and PGR 0.

Thus even relaxing the ER cutoff from 5 to 1 TPM does not identify a supported ER-positive RB-null model: the two RB-null models above 1 TPM lack PGR expression. Models without mutation or copy-number coverage were not silently called RB-intact in the interpretation.

### Quantitative perturbation results

PRMT5 dependency was measured in two ways.

First, I extracted the PRMT5 column from a Zenodo redistribution of the DepMap Public 25Q2 CRISPR Chronos matrix (1,208 models and a preselected 5,000-gene subset, rounded to three decimals) and joined it to the breast-model table by Broad model ID. Forty-six models had both an ESR1 measurement and a score. Negative scores indicate depletion.

In these 46 models:

| Model group | n | PRMT5 median score |
|---|---:|---:|
| ESR1-low, no high-confidence RB loss | 33 | −1.250 |
| ESR1-low, high-confidence RB loss | 3 | −1.210 |
| ESR1-high, no high-confidence RB loss | 10 | −1.001 |
| ESR1-high, high-confidence RB loss | 0 | — |

Within the ESR1-low models, RB-loss scores were not more negative than RB-intact scores (median −1.210 versus −1.250; two-sided Mann–Whitney p = 0.49). Spearman correlation between continuous ESR1 TPM and the PRMT5 score was 0.100 (p = 0.51), with positive values meaning less dependency at higher ESR1. Moving the ER cutoff from 0.5 through 10 TPM produced no significant ER-group difference (p = 0.62–0.81).

As a cross-platform check, I analyzed the Sanger Project Score Bayesian fitness factors for the same breast models. Forty-two had ESR1 measurements. The platform agreed with the DepMap scores across models (Spearman ρ = 0.72). Here again, ESR1-high and ESR1-low models did not separate (median −5.46 versus −7.50 at the 5-TPM cutoff; p = 0.99), continuous ESR1 correlation was 0.072 (p = 0.65), and the three RB-null, ESR1-low models were not more dependent than the RB-intact, ESR1-low group (median −6.14 versus −8.10; p = 0.29). The very different score scales do not affect within-platform comparisons.

Across the DepMap table, 34 of 49 breast models scored at or below −1, including 27 of 36 ESR1-low/no-high-confidence-RB-loss models. Thus the primary observation is broad PRMT5 dependency rather than a sharp ER or RB association.

### Raw MCF7 guide counts

To retain guide-level evidence, I recovered one MCF7 screen directly from the Sanger raw-count archive (5 PRMT5 guides, endpoint and plasmid-library counts). For each guide I calculated

`log2((endpoint count + 1) / (plasmid count + 1))`

and subtracted the median across all 90,709 guides in that screen. The five normalized guide changes were −0.48, −0.08, −2.08, −2.13, and −1.32 log2 units. Their median gene-level value was −1.32, placing PRMT5 at the 5.4th percentile among 18,009 genes (977 genes at least as depleted). This file did not label separate non-targeting guides, so the screen-wide guide distribution served as the empirical null. The guide heterogeneity means this is not a uniformly strong effect, but it independently shows PRMT5 depletion in an ER-positive model.

This perturbation evidence supports dependence of some breast models on PRMT5. It does not address whether RB loss creates that dependence: MCF7 is RB-proficient, and the screens contain no ER-high RB-loss model.

## Target–drug analysis

### Chemical identity

PubChem compound CID **90241742** identifies pemrametostat. Its supplied SDF has formula C24H32N6O3, formula weight 452.5, and stereochemical InChIKey:

`JLCCNYVTIWRPIZ-NRFANRHFSA-N`

The PDB chemical component A1BLM in structure 9MGL has the same graph, stereochemistry, and InChIKey after reconstructing the molecule from its deposited three-dimensional coordinates and PDB chemical-component bonds. This checks the actual crystallographic ligand rather than relying on its label.

### Direct structural engagement

PDB **9MGL** is an X-ray structure at 2.25 Å containing human PRMT5 (UniProt O14744), human MEP50 (Q9BQA1), the cofactor product analog MTA, and pemrametostat. The asymmetric unit has one pemrametostat instance. All 33 non-hydrogen atoms are modeled at occupancy 1.00. The deposited validation record gives a ligand real-space correlation coefficient (RSCC) of 0.895, real-space R factor 0.111, MOGUL bond RMSZ 0.30, and angle RMSZ 0.96. These statistics show that the modeled ligand has substantial density support and ordinary geometry at this resolution, although the refinement has a moderate Rfree of 0.268.

Pemrametostat lies in the PRMT5 methyltransferase cleft:

- Seventeen PRMT5 residues have heavy atoms within 4 Å of pemrametostat: Phe300, Tyr304, Gln309, Leu312, Leu319, Val326, Phe327, Lys333, Glu435, Gly438, Ser439, Glu444, Val503, Phe577, Ser578, Trp579, and Phe580.
- No MEP50 residue is within 4 Å.
- Glu444, an annotated PRMT5 proton donor/acceptor, has a 2.42 Å ligand O–side-chain carboxyl contact. Pemrametostat is also 3.35 Å from active-site Glu435.
- The nearest ligand-to-MTA heavy-atom distance is 3.91 Å. The drug occupies a distinct but adjacent pocket and shares contacts with PRMT5 at Glu435 with the MTA site.

These measurements are direct evidence of binding to a catalytic-site pocket of human PRMT5 in the crystallized PRMT5–MEP50–MTA state. They do not establish affinity in every cellular PRMT5 complex state or by themselves prove thermodynamic binding strength.

### Enzymatic inhibition

I parsed the PubChem BioAssay summary for CID 90241742 and retained active, confirmatory measurements with accession O14744 (human PRMT5), an explicit PRMT5 enzyme assay, and no cell or animal terms. Duplicate rows emitted separately for PRMT5 and MEP50 in a complex were removed by assay and sample identifier. This left 24 distinct direct biochemical measurement records:

- **16 IC50 records:** median 23.85 nM; interquartile range 6.2–60.25 nM; range 5.9–100 nM.
- **8 Ki records:** median 6.3 nM; interquartile range 3.08–13.93 nM; range 3–43 nM.

The spread reflects different enzyme constructs, reporter substrates, and assay formats, including patent examples. Every retained direct measurement was active and nanomolar. The original assay suite contributing most IC50 and Ki values has a 6.2 nM IC50 median and 6.3 nM Ki median. Two deposited cellular pharmacodynamic records also measure decreased symmetric dimethylarginine after pemrametostat treatment in ER-positive breast lines: EC50 2.0 nM in MCF7 and 2.0 nM in ZR-75-1.

The accessible PubChem records contain summary IC50/Ki results rather than concentration–response point tables. I therefore summarize and compare the deposited measurements but cannot independently refit curves. The co-crystal supplies direct binding evidence; these assay records supply direct functional inhibition. No docking result is needed or used to infer binding.

## What remains uncertain

The decisive disease-target experiment is missing. It should compare ER-positive breast cells with and without a verified RB loss in the same background, perturb or inhibit PRMT5, and measure viability, cell-cycle phenotype, PRMT5 activity, and RB-pathway output. Parallel controls should include RB-intact ER-positive cells, RB-null ER-low cells, and non-targeting or inactive-perturbation arms. This would separate ER status, RB status, and their interaction, including the ER-by-RB interaction that the current model table cannot estimate.

The genomic RB definition does not measure RB protein, phosphorylation, or E2F activity. A functional RB assay would catch methylation, post-translational inactivation, or incomplete penetrance missed by mutation and copy number. Public tumor measurements with matched ER and functional RB-stability assays would also be needed to test the clinical subtype directly.

For pemrametostat, the existing co-crystal is enough to establish direct pocket binding in its crystallized state. Independent affinity measurements across apo, SAM/MTA, and cellular partner states would establish state dependence and allow a quantitative binding model. Concentration-level enzyme and cell data would allow independent curve fitting and formal confidence intervals. The present evidence already reaches direct structural binding and direct biochemical inhibition.

## Reproducibility

Working code and intermediate results are under `/app/analysis/`. Principal scripts are `fetch_expression.py`, `analyze_dependency.py`, `analyze_sanger_bayesian.py`, `mcf7_raw_score.py`, `contacts.py`, `fit_ligand.py`, and `analyze_drug_assays.py`. Primary accessions and records used are Sanger Cell Model Passports expression/mutation/copy-number data and Project Score counts, DepMap Public 25Q2 Chronos data through Zenodo record 22759375, UniProt O14744, PubChem CID 90241742 and its BioAssay records, and PDB 9MGL with its deposited validation record.
