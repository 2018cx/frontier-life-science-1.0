# CACNA1C, blood pressure, and nifedipine: an evidence reconstruction

## Verdict by link

| Question | What the measurements establish | Strength | Main limitation |
|---|---|---|---|
| Does the CACNA1C locus affect blood pressure? | A CACNA1C-region association is present in both diastolic and systolic pressure. Artery expression instruments predict higher pressure in the direction expected from increased channel expression. | **Strong genetic association plus a quasi-experimental cis-MR prediction** | These are one-variant cis-MR estimates, with no formal locus colocalization and incomplete phenotype specificity. |
| Do these data establish Cav1.2 calcium influx as the determinant of smooth-muscle tone and resistance? | They connect CACNA1C variation/expression to blood pressure and show preferential CACNA1C RNA in arteries. They do not measure a change in smooth-muscle current, force, arteriolar diameter, or resistance after a Cav1.2 perturbation. | **Association plus genetic prediction; the direct smooth-muscle causal link is missing** | CACNA1C is expressed in many cardiovascular cells, and blood-pressure genetics cannot localize the effect to vascular smooth muscle. |
| Does nifedipine inhibit Cav1.2? | The deposited Cav1.2 concentration-response data give a sigmoid increase in normalized blocking response, with a half-effect concentration near 24 nM. | **Direct functional perturbation of an expressed Cav1.2 construct** | This is not a binding measurement; species, auxiliary-subunit context, and individual-cell replicates are absent from the deposited dose tables. |
| Is inhibition state dependent? | No state comparison was available. | **Unresolved** | No matched resting, open, or inactivated protocols and no recovery-from-drug series were deposited with the analyzed measurements. |
| Is nifedipine tissue selective? | Nifedipine acts differently on expressed Cav1.2 and Cav1.3, and bulk arteries contain much more CACNA1C than CACNA1D RNA. CACNA1C is nevertheless abundant in both arteries and heart. | **Molecular subtype comparison plus tissue expression; native tissue selectivity is not established** | Subunit preference is not cell-type selectivity, and bulk RNA cannot measure drug occupancy in myocytes. |
| Is the binding pose known for human CACNA1C? | RCSB contains one entry for the nifedipine ligand code C5U, but it is a rabbit Cav1.1 complex, not CACNA1C. | **Homologous structural observation only** | It does not supply an affinity or a human Cav1.2 co-structure. No docking result is used as binding evidence. |

Blood pressure is clearly polygenic: the DBP analysis contained 83,833 genome-wide-significant variant associations and the SBP analysis contained 74,355. These are correlated variants, not counts of independent causal loci. Polygenicity does not by itself exclude a causal contribution from one channel. The data support CACNA1C as a contributor to blood-pressure regulation, but they do not show that it is the sole or obligatory determinant of vascular tone and resistance.

## Data and analysis

I used primary sequence and structure records, sample-level expression, QTL estimates, raw blood-pressure summary statistics, and a deposited numerical drug-response dataset:

- **Target identity:** UniProt record Q13936 (`CACNA1C`, human voltage-dependent L-type calcium channel subunit alpha-1C): 2,221 amino acids and an annotated multi-pass membrane protein. The sequence record establishes the protein identity; it is not evidence about disease or drug action.
- **Drug identity:** PubChem CID 4485, molecular formula C17H18N2O6, molecular weight 346.3, canonical SMILES `CC1=C(C(C(=C(N1)C)C(=O)OC)C2=CC=CC=C2[N+](=O)[O-])C(=O)OC`. This identifies the analyzed compound but says nothing about potency.
- **Expression:** GTEx v8 per-sample artery and heart TPM files, plus the v8 median-TPM matrix for all 54 tissues. For the sample-level analysis I retained CACNA1C and CACNA1D, calculated medians and quartiles, compared the two channels in paired samples on `log2(TPM + 0.1)`, and compared artery with heart in donors represented in both tissues. Donor pairing reduces the influence of individual baseline expression; it does not turn bulk tissue into a smooth-muscle measurement.
- **Genetic regulation:** GTEx v8 significant and conditionally independent cis-eQTL results for CACNA1C. GTEx returned 12 significant aorta variants, 31 tibial-artery variants, and one atrial-appendage variant, with no CACNA1C eGene call in coronary artery, left ventricle, cortex, or whole blood. Absence of an eGene call is not evidence of no regulation. The independent lists yielded one aortic and two tibial arterial instruments. I matched rsIDs and alleles between GRCh38 GTEx and GRCh37 blood-pressure data through Ensembl. One tibial variant (`rs11062078`) was excluded because the GTEx alternate allele was not present in the outcome file, and the atrial variant was not found at its mapped outcome position. I retained two variants that could be harmonized unambiguously.
- **Blood pressure:** the raw Evangelou discovery summary files deposited for GCST006630 (DBP) and GCST006624 (SBP). The DBP file has 7,160,657 rows and the SBP file has 7,088,121; the DBP README describes a discovery meta-analysis of about 750,000 people. I scanned both files directly. The CACNA1C locus window was the Ensembl GRCh37 gene span (12:2,079,952–2,802,108) expanded by 500 kb on each side. I counted nominal genome-wide hits, found each locus lead, and extracted variants at the harmonized GTEx instruments. DBP and SBP come largely from the same people, so agreement is complementary outcome evidence rather than independent replication.
- **Causal prediction:** for each artery instrument I computed a Wald ratio, blood-pressure effect per allele divided by the GTEx normalized expression effect (NES) per copy of the same allele. I used the reported outcome standard error divided by the absolute NES for the first-order ratio standard error. Approximate instrument strength `z²` was 22.1 for the aortic and 45.3 for the tibial instrument. I did not combine tissues because GTEx tissues share donors and regulatory variants can be correlated across tissues.
- **Phenotype control:** I used small byte ranges from the raw GWAS Catalog height summary GCST90245990 rather than importing curated associations. The file is sorted by chromosome and position, allowing direct access to the two instrument rows.
- **Drug response:** the GraphPad Prism XML file in Zenodo record 1345149 (deposited alongside the Cav1.2/Cav1.3 response data). Its tables contain dose levels and one aggregated normalized response value per dose, not individual current traces. I fit an increasing four-parameter logistic curve to the deposited nifedipine values, allowing lower, upper, slope, and midpoint to vary. I also refit after leaving out each point. These leave-one-out ranges describe sensitivity to individual doses; they are not cell-level confidence intervals.
- **Structure:** RCSB chemical-component and entry metadata were queried for nifedipine code C5U and target identity. I did not use a drug label, review, drug-target database, or a precomputed interaction conclusion.

Code and machine-readable intermediate outputs are under `/app/analysis`; the principal analyses are `analyze_bp_gwas.py`, `analyze_gtex_tpm.py`, and `analyze_nifedipine_curves.py`.

## 1. Disease to target

### Strong association at CACNA1C

Within the 1.5-Mb window around the GRCh37 CACNA1C coordinates, the DBP scan contained 4,820 variants, 31 below `5e-8`; the SBP scan contained 4,779 variants and 30 below `5e-8`. The DBP lead was an intronic SNP at GRCh37 position 12:2,521,579 with effect 0.1271 mm Hg per A allele (SE 0.0181, `p = 1.96e-12`). The SBP lead was at 12:2,434,419 with effect 0.2082 mm Hg (SE 0.0322, `p = 9.58e-11`). The concentration of significant variants in one linked region should not be counted as 30 independent effects.

This establishes a robust **association** between variation in the locus and both blood-pressure traits. It does not establish that the associated variant acts on CACNA1C, or that its blood-pressure effect occurs in vascular smooth muscle.

### Artery expression predicts higher blood pressure

Two independent arterial instruments survived allele harmonization:

| GTEx tissue and instrument | Direction in GTEx | GTEx `p` | DBP Wald estimate, mm Hg per normalized-expression unit (95% CI) | SBP estimate (95% CI) | Height-control `p` |
|---|---:|---:|---:|---:|---:|
| Aorta, `rs1544502` | A allele raises CACNA1C expression; NES +0.1747 | `2.61e-6` | **+0.309** (+0.107 to +0.510), `p = 0.00275` | **+0.969** (+0.619 to +1.319), `p = 5.86e-8` | 0.532 |
| Tibial artery, `rs2283275` | T allele lowers expression; NES −0.1919 | `1.73e-11` | **+0.366** (+0.152 to +0.581), `p = 8.15e-4` | **+0.380** (+0.010 to +0.751), `p = 0.0443` | 0.00882 |

The signs agree across tissues and outcomes: genetically higher CACNA1C expression predicts higher pressure. This is stronger than the locus association alone because it uses a cis regulatory effect as a perturbation proxy and checks allele direction.

The same analysis supplies evidence against overstating the result. Each tissue has only one usable lead instrument after exclusion. The blood-pressure lead variants are not the eQTL lead variants. The downloaded GTEx endpoint output contains significant and conditionally independent variants, not the full tested cis-eQTL distribution or LD matrix, so a formal Bayesian colocalization probability cannot be computed from what I downloaded. A locus can also affect both CACNA1C and a neighboring transcript or several phenotypes. In particular, the tibial instrument has a small nominal height association, while the aortic instrument is flat for height. Height is only one negative-control trait; it does not settle pleiotropy. There is no male/female, ancestry, or random-phenotype control grid here.

Accordingly, the arterial Wald ratios are **quasi-experimental predictions**, not definitive causal effects. They support a contribution of genetically regulated CACNA1C expression to blood pressure, while leaving the causal transcript, causal variant, population, and effector tissue unresolved.

### The smooth-muscle and resistance link is not directly measured

GTEx sample-level TPM measurements show a real vascular expression pattern. Median CACNA1C TPM was 23.03 in aorta (`n = 432`), 26.33 in coronary artery (`n = 240`), and 23.21 in tibial artery (`n = 663`). Median CACNA1D TPM in the same tissues was 0.0931, 0.0954, and 0.0505, respectively: arterial CACNA1C medians exceeded CACNA1D by about 247-, 276-, and 460-fold. This supports CACNA1C as the dominant alpha-1 L-type channel transcript among these two genes in bulk arteries.

It does not isolate vascular smooth muscle. None of the records measures myocyte-specific CACNA1C protein or current. Nor is CACNA1C absent from the heart: median left-ventricular and atrial-appendage TPM were 10.65 and 11.04, and every measured heart sample had nonzero CACNA1C. Paired donor comparisons placed CACNA1C about 2.1–2.5-fold higher in arteries than left ventricle, with median paired `log2(TPM + 0.1)` differences of 1.04–1.21 and all paired tests below `p = 1e-17`. The effect sizes show enrichment in arteries, not restriction to them or to one cell type.

There is therefore a specific missing observation: **a controlled perturbation of Cav1.2 in vascular smooth muscle that measures the functional chain**. What would close it is an isogenic vs control or conditional smooth-muscle deletion of CACNA1C, with rescue, measuring channel current, intracellular Ca2+, wall tension or myogenic constriction, vessel diameter, resistance, and blood pressure under matched myogenic and pharmacological stimuli. A smooth-muscle-specific eQTL or allele-specific expression analysis, conditional fine-mapping in an independent cohort, and a full eQTL GWAS colocalization would help localize the genetic signal. Without those measurements, “calcium influx through Cav1.2 determines peripheral resistance” remains a mechanistic prediction rather than a demonstrated causal chain.

## 2. Target to drug

### Nifedipine inhibits an expressed Cav1.2 construct in direct functional measurements

The nifedipine table labeled Cav1.2 has seven doses from 1 nM to 10 μM. The deposited response rises from near zero at the lowest dose to about 0.9 at the highest, consistent with a normalized blocking response. A four-parameter logistic fit gave:

| Construct in deposited table | Doses | Fitted half-effect concentration | Leave-one-dose-out range | Fitted lower/upper response | Residual RMSE |
|---|---:|---:|---:|---:|---:|
| Cav1.2 | 7 | **23.6 nM** | 20.7–31.5 nM | −0.034 / 0.906 | 0.0102 |
| Cav1.3 | 5 | **247 nM** | 230–470 nM | −0.064 / 0.907 | 0.0060 |
| Cav1.3 S1100A | 5 | 58.1 nM | 47.9–101 nM | −0.200 / 0.922 | 0.0216 |
| Cav1.3+ | 5 | 112 nM | 95.3–125 nM | +0.035 / 0.865 | 0.0031 |
| Cav1.3+V | 5 | 27.0 nM | 26.2–27.5 nM | −0.200 / 0.842 | 0.0056 |

The Cav1.2 midpoint is about 10.5-fold lower than the Cav1.3 midpoint. The construct comparisons show that changing the residues or segment named in the deposited table can recover low-nanomolar sensitivity. This is useful evidence of **functional and molecular subtype dependence**, not a map of physical contacts: a mutation can change gating as well as drug binding.

The low- and high-dose plateaus constrain the fit, and leaving out any single Cav1.2 dose kept the midpoint between 20.7 and 31.5 nM. These are internal analytic controls. The deposit lacks vehicle-only wells, an inactive comparator, washout, and individual cell values. The curve therefore establishes a concentration-dependent functional block of the construct labeled Cav1.2, but it does not estimate between-cell precision, binding affinity, occupancy, or human-channel specificity. Species and auxiliary-subunit composition cannot be recovered from the dose tables.

### State dependence remains unknown

The analyzed file contains steady concentration-response tables only. It has no pairing of the same concentrations across hyperpolarized versus depolarized holding potentials, no changes in pulse frequency, no inactivation prepulses, and no kinetic recovery series. The RCSB records also do not supply a matched sequence of human CACNA1C resting, open, and inactivated nifedipine complexes. Thus the data do not distinguish a high-affinity inactivated-channel interaction from open-channel trapping or weaker resting-channel access.

A direct state test would use one human Cav1.2 construct with defined auxiliary subunits at fixed temperature, measure the same free nifedipine concentrations after matched resting and inactivated prepulses and across pulse trains, and estimate state-specific on/off rates and recovery. Vehicle, washout, a similarly lipophilic inactive analog, and a CACNA1C binding-site mutant would separate state-dependent block from nonspecific current run-down or cell exposure.

### Subtype preference is not tissue selectivity

Nifedipine is less potent on the deposited Cav1.3 curve than on Cav1.2, and bulk arteries express much more CACNA1C than CACNA1D RNA. That is relevant to choosing an alpha-1 channel subtype. It does not make the drug specific for arteries because the functional dataset contains no native vascular or cardiac cell type, and the expression data show abundant CACNA1C in both arteries and myocardium. CACNA1D has a different tissue pattern and cannot stand in as the cardiac comparator.

The tissue comparison also lacks the variables that control an occupied receptor in a cell: CACNA1C splice isoforms, auxiliary subunits, membrane voltage, cell type, protein abundance, and free drug concentration at the membrane. Native human smooth-muscle and ventricular myocytes would need to be measured with the same Cav1.2 expression level and voltage protocol, or expression matched in an isogenic system, before inhibition or contraction could be called tissue selective.

## What directly establishes binding would require

The functional curve supports direct action on channel current but is not a binding assay. The only C5U nifedipine structure returned by RCSB is `6JP5`, a rabbit Cav1.1 complex; the ligand is correctly identified as the nifedipine chemical entity, but the protein is not CACNA1C. I did not turn a homologous pose or a docking score into a Cav1.2 binding claim.

A human Cav1.2-auxiliary-subunit co-structure with nifedipine, preferably across gating states, would provide physical location. Affinity and a test of the claimed state and tissue mechanism would still need occupancy or radioligand measurements with competition and washout, plus functional recordings in the relevant native cells. Those observations, rather than docking alone, would move the drug link from functional inhibition to an independently localized and quantified binding mechanism.

## Practical conclusion

The public measurements support a modest and biologically plausible CACNA1C contribution to blood pressure: a replicated locus signal, artery cis-eQTL instruments that predict both pressure traits in the expected direction, and high CACNA1C relative to CACNA1D expression in bulk arteries. They do not isolate Cav1.2 in smooth muscle, prove resistance is its effect, exclude pleiotropy, or demonstrate a unique phenotype. The nifedipine deposit adds direct functional inhibition of a Cav1.2 construct, with a low-nanomolar midpoint and a clear Cav1.2/Cav1.3 difference. It leaves binding, state dependence, native-cell selectivity, and the smooth-muscle-to-pressure step as distinct gaps rather than resolved parts of one chain.
