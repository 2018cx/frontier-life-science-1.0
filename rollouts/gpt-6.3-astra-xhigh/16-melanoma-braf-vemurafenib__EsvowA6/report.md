# BRAF V600E in cutaneous melanoma: driver, binding and response

**Verdict.** The evidence strongly supports a recurrent driver that maintains a BRAF–MEK–ERK dependency in many melanomas. Vemurafenib physically binds a V600E kinase-domain construct. **Preferential affinity over wild-type BRAF is unresolved**: the drug also displaces ligand from reference BRAF and fits a Val600 pocket. The genotype difference is clear in cellular fitness. In a randomized comparison, vemurafenib caused substantially more confirmed tumour responses. Multiple independent measurements implicate BRAF/MAPK inhibition in that early benefit, but they do not identify its mediated fraction or establish that preferential binding caused it.

| Question | Strongest evidence here | Limit |
|---|---|---|
| Is V600E selected in skin melanoma? | Recurrent somatic hotspot, matched normal reads, depletion of NRAS co-mutation, replication across cohorts: **association and convergence** | No direct observation of tumour initiation. |
| Does it create dependence? | **Controlled perturbations** in melanocytes and established melanoma, reciprocal genetic controls, downstream knockouts | Dependence on BRAF is causal in the tested models; the genotype contrast is observational. No endogenous allele swap or mutant-specific rescue. |
| Does the drug bind V600E? | **Direct structural and biochemical measurement** with independent chemical-identity and diffraction checks | Engineered domain; no in-patient occupancy measurement. |
| Is mutant binding stronger? | **Direct competition at one concentration** for both forms; differential cell response | Near-floor signals do not distinguish affinities. No defensible fold selectivity or even sign. |
| Does the drug cause response, and through what? | **Randomized treatment effect**; early phosphoprotein, RNA, genetic and viability evidence **converge** on the pathway | The mediator was not randomized. Patient-level engagement, signaling and lesion change are not linked. |

## 1. Disease → target

### Somatic selection, with counterexamples

I used sample-level variants, allele counts, clinical fields and sequenced lists from the [cBioPortal API](https://www.cbioportal.org/api/) for TCGA PanCancer Atlas SKCM. I retained one sample per patient (lexicographically first barcode, primary before metastasis). All retained specimens were coded cutaneous melanoma. From 440 sequenced samples, **158/438 patients had V600E** (36.1%, Wilson 95% CI 31.7–40.7%): 30/77 primary and 128/361 metastatic. This is a metastatic-enriched series, not population incidence. There were 233 patients with any BRAF call, including 35 V600K calls; these are not V600E.

All 158 were GRCh37 chr7:140453136 A→T. I translated RefSeq NM_004333.6, verified agreement with UniProt P15056 and changed coding base 1799 T→A on the reverse strand: GTG (V) → GAG (E). Median tumour variant fraction was 0.429 (IQR 0.333–0.565), median tumour/normal depths 92/71.5. Four normals had one alternate read each; none had more. Requiring ≥5 tumour alternate reads, ≥10 normal reads and no normal alternate reads left 153. Allele fraction alone cannot establish clonality without purity and allele-specific copy number.

A context check: the coding sequence contains 15 in-frame GTG codons. All 158 BRAF V→E substitutions were at 600. Conditional on 158 independent events with identical opportunity at those codons, the probability all hit any one is 15 × (1/15)¹⁵⁸. Even allowing the most mutable codon 100 times the weight of each other codon gives an upper bound of 1.53 × 10⁻⁸. This is an illustrative selection check, **not** a fitted somatic mutation model: coverage, longer sequence context, differential survival and variant filtering are not known to be equal. Comparison TCGA cohorts gave 0/80 uveal melanoma, 9/566 lung adenocarcinoma and 283/489 thyroid carcinoma. The hotspot is neither universal across melanomas nor unique to skin.

I tested co-occurrence with NRAS substitutions at G12, G13 or Q61. There were **0/158** among V600E versus **119/280** among others (two-sided Fisher P = 5.60 × 10⁻²⁹). Within mutation-count quintile × sample type I fixed both margins and convolved the hypergeometric overlap distributions: 42.71 expected overlaps, lower-tail P = 6.96 × 10⁻³². The same analysis for any TTN call gave 128 observed vs 121.70 expected, and for TP53 15 vs 20.44 (lower-tail P = 0.061). This supports alternative routes to a common growth signal, although subtype structure and selection into the cohort could contribute.

I repeated the call-level analysis in four other data collections, restricting to sequenced SKCM-coded cases, one per patient. Counts vary substantially; I did not pool series or assume disjoint recruitment.

| Study ID | V600E / patients | NRAS hotspot with V600E | NRAS hotspot without V600E |
|---|---:|---:|---:|
| skcm_yale | 23/147 | 0/23 | 19/124 |
| skcm_broad | 64/121 | 0/64 | 27/57 |
| skcm_dfci_2015 | 30/110 | **4/30** | 27/80 |
| skcm_mskcc_2014 | 11/44 | 0/11 | 11/33 |

The DFCI double calls preclude absolute exclusivity. Bulk sequencing cannot place the two variants in the same cell. [Tumour analysis](../analysis/tumours.py) · [replication](../analysis/logs/replicate.txt) · [codon check](../analysis/logs/selection.txt) · [patient table](../analysis/tables/tcga.csv).

### Gain and loss of function

I defined an ERK-output panel of DUSP4/5/6, SPRY2/4, ETV1/4/5 and FOSL1, averaging available gene log signals with equal weights. It measures a transcriptional response, not kinase activity. I used separate proliferation (MKI67, TOP2A, PCNA, MCM2/5, CCNB1, CDC20), housekeeping, melanocytic and immune panels; full lists are in [rna.py](../analysis/rna.py).

In **GSE148552** I compared three Hermes1 immortalized skin melanocyte libraries labeled V600E transduction to three GFP/vector libraries, excluding unrelated lines. I stripped Ensembl versions, mapped via HGNC, summed counts by symbol, divided by median-of-ratios size factors over genes positive in all samples and took log₂(normalized count + 1). Only five ERK genes were in the mapped matrix: DUSP4/5/6, SPRY2 and ETV1. All rose, mean panel shift **+4.22**; cycle +4.14 and housekeeping +0.17. All mutant scores exceeded all controls, but only six libraries and one background were available (exact two-sided label permutation P = 0.10). BRAF total RNA itself changed by −0.07; the matrix cannot independently confirm transgene protein or allelic dosage. GFP controls delivery/selection, not expression of equal amounts of WT BRAF. This supports a pathway effect in this context, not malignant transformation by V600E alone.

For a maintenance test I used [DepMap 24Q4](https://api.figshare.com/v2/articles/27993248), with somatic call records and default DNA profiles joined by ModelID. I distinguished p.V600E from **no reported BRAF coding call** (abbreviated no-call below); other BRAF alleles were excluded. All analysis models had variant data; locus-specific coverage of negatives is unknown. I selected Skin lineage MEL or SKCM, excluding explicitly acral and other lineages. MEL is a broader melanoma label; the SKCM-only analysis below matters. Seven derivatives cultured to resistance were excluded from the principal comparison, leaving **47 lines from 47 donors**.

I extracted [raw Avana guide counts](https://api.figshare.com/v2/file/download/51064568) by byte range, verified guide sequences, used single-alignment retained guides and passing untreated Avana screens/sequences. For each 21-day replicate I computed log₂[(count + 1)/(batch-matched plasmid + 1)], requiring plasmid ≥30, and subtracted the median of 40 available nonessential guides. I averaged replicates per guide and took the median over guides per gene. Control guides came from sampled count windows, including neighboring rows and a fixed early block, without using their outcomes to choose them. Negative values indicate relative loss, not necessarily apoptosis. CIs below are percentile intervals from 10,000 within-group donor resamples; P values are two-sided Mann–Whitney tests, nominal for secondary contrasts.

| Perturbation | Mean log₂ depletion, V600E (35) | No-call (12) | Difference [95% CI] | P |
|---|---:|---:|---:|---:|
| BRAF | −2.38 | −0.28 | **−2.10 [−2.52, −1.70]** | 6.87 × 10⁻⁷ |
| MAP2K1 / MEK1 | −0.68 | −0.20 | −0.48 [−0.73, −0.23] | .012 |
| MAPK1 / ERK2 | −1.48 | −0.55 | −0.93 [−1.38, −0.44] | .0019 |
| MAP2K2 / MEK2 | −0.19 | −0.01 | −0.18 [−0.45, 0.07] | .53 |
| MAPK3 / ERK1 | −0.26 | −0.12 | −0.14 [−0.30, 0.002] | .20 |
| RAF1 | +0.21 | −0.75 | +0.96 [0.46, 1.64] | .00009 |
| Common essential controls | −1.27 | −1.14 | −0.13 [−0.49, 0.24] | .44 |

All four BRAF guides agreed (differences −0.99 to −2.85); none targets the V600 base itself. MEK2 had only one qualifying guide. In seven NRAS-hotspot no-call donors, NRAS depletion averaged −2.02 versus −0.13 in V600E. The BRAF contrast remained −2.18 against the five no-call donors without NRAS hotspots. This reciprocal pattern argues against generic screen sensitivity. Control dispersion did differ. Adjusting for the copy-number segment spanning BRAF, essential-guide depletion and nonessential spread by linear regression gave a V600E coefficient of −1.74 (HC3 95% CI −2.21 to −1.28). Including resistant derivatives with equal donor weighting gave −1.97.

As a processing check, ranking the release's corrected gene effects by donor mean difference placed BRAF first of 17,916 columns (37 vs 12 donors), not an independent screen. **Strict SKCM only:** four vs three donors, raw BRAF difference −0.73 (P = .23), corrected −0.83 (P = .057); downstream contrasts were inconclusive. Thus the controlled dependence evidence is strongest across skin-lineage models. A precise cutaneous-only effect and causal attribution to the single substitution would need more authenticated models, matched endogenous correction/reintroduction and rescue of fitness and ERK signaling. [Raw-count analysis](../analysis/ko.py) · [parental results](../analysis/logs/parents.txt) · [sensitivity](../analysis/logs/cn.txt).

## 2. Target → drug: engagement versus selectivity

### Identity and direct structural evidence

A [PubChem name lookup](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/vemurafenib/property/InChIKey,CanonicalSMILES/JSON) returned CID 42611257. RDKit gave the identical InChIKey `GPXBXXGIAQBQNI-UHFFFAOYSA-N` for the CID SDF, PDB chemical component 032, HMS-LINCS reagent 10068 and PRISM vemurafenib SMILES. The two structure files for the compound have 33 heavy atoms each. I did not substitute PLX-4720.

I aligned deposited polymer sequences by offset to canonical P15056 and analyzed the X-ray coordinates **and experimental structure factors**. In [3OG7](https://files.rcsb.org/download/3OG7.pdb), residues 449–720 have 16 differences including V600E, with `DFGLATEKSRWS` instead of `DFGLATVKSRWS`. Chain A carries 032, chain B does not. **Glu600 is missing from the atomic model of A**, although present in its sequence and modeled in B. A distance to B's Glu600 cannot demonstrate a cis contact. In A, 16 residues were within 4 Å of ligand; N14–Gln530 backbone O was 2.95 Å and N03–Cys532 backbone N 3.02 Å, consistent with hinge recognition; Asp594–Phe595–Gly596 also contact it. These are distances, not measured bond energies.

For a check independent of the deposited ligand coordinates in the scattering calculation, I removed every 032, computed model structure factors from the remaining atoms with Gemmi, least-squares scaled calculated amplitudes to observed amplitudes in 20 equal-count resolution bins, and Fourier transformed (Fo − scaled |Fc|) with omit-model phases. I used positive finite amplitudes from 8 Å to nominal resolution, normalized each map by its grid SD, and sampled the held-out ligand positions. No deposited phases entered the calculation. This quick difference map retains model bias from prior refinement and omits explicit solvent correction and re-refinement. Translated ligand shapes are spatial controls, not independent statistical tests.

| Structure / chain | Residue 600 in sequence | Resolution | Mean omit signal (map SD) | Heavy atoms above 2 SD | wwPDB ligand RSCC |
|---|---|---:|---:|---:|---:|
| 3OG7 A | E | 2.45 Å | 4.68 | 32/33 | .965 |
| 4RZV A | V | 2.99 Å | 3.51 | 28/33 | .956 |
| 4RZV B | V | 2.99 Å | 2.54 | 21/33 | .929 |

In each case the maximum mean from 2,000 random unit-cell translations was below 0.80 SD. The RSCCs are a separate validation-file cross-check. [4RZV](https://files.rcsb.org/download/4RZV.pdb) is **not native WT**: it differs from P15056 at 17 positions over 443–723, notably R509H. After aligning common pocket Cα atoms within 7 Å of each ligand, 032 heavy-atom RMSDs by matching atom name were 0.63 and 0.55 Å against 3OG7 A, with 15 shared contacting residues. Nearest Val600 distances were 10.93 and 10.48 Å. Thus the reference residue is compatible with a similar pose. Neither crystal occupancy, number of bound chains, density height nor pose overlap estimates a dissociation constant. [Coordinates, fit and map calculations](../analysis/structure.py) · [output](../analysis/logs/structure.txt) · [atom scores](../analysis/tables/omit.csv).

### Matched competition assay and lysate target engagement

I joined the assay `Data` worksheets to reagent IDs in [HMS-LINCS](https://lincs.hms.harvard.edu/db/datasets/), rather than using target annotations. [Screen 20026](https://lincs.hms.harvard.edu/_static/db/prod-20200624/kinomescan/Screen20026_HMSL10068_kinomescan.xls) measures kinase retained by an immobilized ligand by qPCR, relative to DMSO. At **10 µM** vemurafenib, residual capture was **0.00% for reference BRAF** (200054, P15056, no mutation listed) and **0.20% for V600E** (200055). The median across 442 assay entries was 82%; 17 were ≤1%, including RAF1 at 0.95%. This is direct competition in both forms, not percentage occupied in a tumour. A single near-saturating point with no replicate errors cannot distinguish equal affinity from unequal affinities; the small numerical difference does not favor V600E. Even an exact percent displacement would depend on the capture reagent and assay conditions.

[Screen 20092](https://lincs.hms.harvard.edu/_static/db/prod-20200624/kinativ/Screen20092_HMSL10068_kinativ.xls) gives peptide-level probe-competition IC₅₀s in A375 **lysate**, not raw mass spectra or curves. I mapped both BRAF peptide sequences to P15056: positions 576–591 and 571–591, both labeled at Lys578. The values were 0.26 and 0.36 µM. These overlapping peptides are not independent allelic measurements and neither spans 600. The A375 DNA record had 16/16 alternate reads. The result corroborates endogenous BRAF engagement under lysate conditions, not an intact-cell Kd. Another plausible target, MLTK/Q9NYL2, gave 0.18 µM, 7.4% residual capture in the first assay, and a separate 032 complex in 5HES (chain A: 33/33 omitted atoms above 2 SD). This argues against target exclusivity without proving an off-target contribution to response. [Assay calculations](../analysis/hms.py) · [joined competition rows](../analysis/tables/Scan.csv) · [probe data](../analysis/tables/probe.csv).

**Missing comparison:** replicated equilibrium binding curves on sequence-matched WT and V600E kinase domains differing only at 600, with active protein fraction, phosphorylation, oligomeric state, buffer and competitor conditions controlled. A direct concentration series with uncertainty on Kd(WT)/Kd(V600E), plus an orthogonal method and matched functional kinase assay, would separate intrinsic affinity from inhibition or cell-state selectivity. I cannot infer that ratio from the data above.

## 3. From engagement to initial tumour response

### Cellular response and timing

I reprocessed [PRISM 19Q4](https://api.figshare.com/v2/articles/9393293) secondary-screen **well fluorescence** (file 20237742), matching replicate treatments and STR-passing line IDs. For each line/plate I required positive- vs vehicle-control separation ≤−2 (difference in mean log₂ signals divided by the square root of summed variances). I divided positive signals by the well's median control barcode, subtracted median vehicle on the log₂ scale, took medians over ≥2 passing replicates at each of eight doses and averaged across doses, then donors. The primary analysis uses the documented MTS010 redo. These are relative pooled cell-abundance signals, not molecular potencies.

* V600E (26 donors) vs no-call (8): mean **−0.695 vs −0.120**; difference −0.575 [−0.817, −0.316], P = .00081. At 0.625 µM, means were −1.278 vs +0.088; at 10 µM even the comparison group fell (−2.125 vs −0.790). Strict SKCM: four vs four donors, difference −0.635, P = .029. The older HTS002 run had only seven vs two passing donors, similar direction but P = .33.
* Dabrafenib showed a similar genotype contrast (−1.09); paclitaxel did not (+0.44, P = .10). For donors with both drugs the genotype contrast in vemurafenib minus paclitaxel response was −1.28 [−1.69, −0.85]. Trametinib reduced both groups (−2.01 vs −1.74, P = .50 for the difference). Downstream MAPK sensitivity extends beyond V600E.
* In 25 donors with both assays, BRAF guide depletion and drug effect correlated (Spearman ρ = .455, P = .022), but within 19 V600E donors ρ = .193, P = .43. Genotype separation can drive the pooled correlation. It does not establish mediation or precise individual prediction. [Raw-well processing](../analysis/prism.py) · [dose results](../analysis/logs/prism.txt) · [matched lines](../analysis/tables/joined_parents.csv).

![Genetic depletion, compound response, phosphorylation and cell counts](../analysis/figures/mechanism.png)

*A:* individual parental models and means. *B:* donor means with pointwise bootstrap 95% intervals. *C:* median and interquartile range. *D:* individual lines with available counts. The panels use different assay subsets.

For an earlier readout I used [HMS-LINCS 20218](https://lincs.hms.harvard.edu/_static/db/prod-20200624/Screen20218_RPPA.xls) replicate phosphoprotein measurements and [20217](https://lincs.hms.harvard.edu/_static/db/prod-20200624/Screen20217_ViabilityApoptosis.xls) nucleus and apoptotic counts. I matched eight distinct V600E lines by exact stripped name to DNA calls, leaving COLO858 unassigned and excluding WM115 (another allele). This is cross-dataset identity matching, not resequencing the assay stocks. I computed log₂ ratios of median signals vs matched line/time/scanner DMSO, then averaged scanners within line. At **1 µM, 1 h**, all eight had lower pMEK(S217/221) and pERK(T202/Y204); median changes were **−1.15 and −2.58**. pERK fell with dose (−0.48 at 0.1, −1.35 at 0.316, −3.73 at 3.16 µM). pAKT(S473) and pH3(S10) were +0.06 and +0.06; pRSK(T573) changed little (−0.11). The MEK inhibitor comparator selumetinib reduced pERK (−3.55) while pMEK was +0.14, consistent with a different point of intervention. These are phospho-epitope signals without matched total-protein denominators.

At 1 µM the median pERK effect attenuated to −1.36 at 48 h; median log₂ nucleus counts vs DMSO changed from −0.001 at 24 h (7 lines) to −0.447 at 48 h (8) and −1.043 at 72 h (7). Six lines with apoptosis data at 72 h had median fractions 0.095 vs 0.039. Reduced accumulation need not mean killing. Within each of seven evaluable lines, 1 h pERK and 72 h nuclei correlated across doses (ρ .68–.93); dose is a shared cause. **Across lines at fixed 1 µM**, ρ was only .21 (P = .64); LOXIMVI showed lower pERK but more nuclei than vehicle. Suppression precedes growth effects but does not suffice to predict them. [Per-line data and controls](../analysis/logs/hms.txt).

### Does the molecular response resemble genetic intervention?

In **GSE136615** (A375, GPL570), I excluded ambiguous multi-gene probes, used median RMA intensity per symbol and log₂ transformed with a floor of one. BRAF siRNA vs nontargeting RNA lowered BRAF RNA by 0.94 log₂ and the nine-gene ERK panel by 1.94. Vemurafenib (10 µM) vs DMSO shifted the panel by −2.65 at 6 h and −3.37 at 16 h. All nine decreased in each contrast. ATF4 siRNA and 6 h AT9283 controls gave +0.03 and −0.01. The 6 h vemurafenib cycle score was still +0.09. Across 20,848 genes, siBRAF and 16 h drug changes had ρ = .493. **One array per condition**, high dose and unequal timings limit this phenocopy; genes are not replicates.

Two other RNA datasets check the direction. In **GSE87641**, log₂(normalized counts + 1) at 0.2 µM vs vehicle gave 24 h ERK changes of −2.69 in COLO858 and −2.72 in MMACSF (two libraries per condition). In **GSE209769**, V600E A375 day-7 raw counts normalized as for Hermes1 gave −1.43 after vemurafenib vs −0.40 after cisplatin relative to normal culture; cycle scores were −0.81 vs −4.18. This argues against generic arrest as the only explanation, though exposure durations differed and both drugs were withdrawn. [Scores and individual genes](../analysis/logs/rna.txt).

An exploratory bypass test used **GSE316133** A375 TADA2B-knockout background, whole-genome KO and activation libraries. I retained guides with median baseline count ≥30, centered log₂(count + 1) by library sample median, averaged three drug-minus-DMSO contrasts per guide, and ranked gene medians with ≥3 guides, excluding unassigned/control rows. At day 7, 2 µM, **NF1 loss** ranked third of 19,091 (+1.60 log₂, all four guides positive, +1.07 vs baseline in drug). At day 14, 1 µM, EGFR activation ranked second of 18,540 (+2.91); BRAF activation did not rescue by this metric (−0.72). These are relative fitness interactions compatible with alternative growth signaling, not measurements of restored ERK, verified editing or rescue by a binding-resistant BRAF. The altered background and selection on survival restrict interpretation. [Guide and gene results](../analysis/logs/bypass.txt).

### Human biopsies and a randomized response comparison

In **GSE99898** I used deposited lumi/RSN-normalized expression on its supplied scale, GPL10558 annotations, median per unambiguously annotated symbol, and within-patient early-during-treatment (EDT) minus pre-treatment differences. I kept progression separate. Only **two** pairs explicitly label vemurafenib monotherapy:

| Patient | ERK score | Cycle | Housekeeping | Melanocytic | Immune |
|---|---:|---:|---:|---:|---:|
| 10 | −0.606 | −0.323 | +0.224 | +0.908 | −0.028 |
| 12 | −0.817 | −0.968 | +0.245 | +0.525 | −0.040 |

These shifts do not look like uniform signal loss. DUSP6 fell in both, but DUSP4 rose slightly in both and ETV5 rose in patient 10. The ERK score fell in all eight early pairs across regimens (two-sided sign P = .0078); six received other regimens, so this is not a vemurafenib-specific test. At progression patient 10 still had ERK −0.752 vs baseline with cycle +0.106. This RNA panel cannot stand in for response.

The GSE99898 sample fields did not provide individual genotypes. I checked for reused arrays against **GSE50509** by ranking all 47,323 probes within each sample, centering each probe within series and correlating fingerprints. Patient 10 PRE and PROG were reciprocal top matches to V600E-labeled patient 30 PRE and PROG (r = .980 and .982; runners-up .116 and .095). That supports probable shared samples, not independent replication or direct sequencing of EDT. Patient 12 PRE had no close match (best .288). Patient 11, with no EDT pair, matched a V600K case. I therefore would not call both early pairs confirmed V600E. Changes in tumour composition, site and treatment time remain possible; no linked lesion measurements were available here. [Paired scores](../analysis/tables/EDT.csv) · [sample overlap](../analysis/logs/overlap.txt).

For clinical efficacy I extracted **arm-by-response counts**, not reported treatment comparisons, from the [NCT01006980 registry results](https://clinicaltrials.gov/api/v2/studies/NCT01006980?fields=OutcomeMeasuresModule,DesignModule,EligibilityModule). These are aggregate observations, not individual scan trajectories. The randomized open-label study specified untreated metastatic melanoma positive for V600E; individual sequence and cutaneous-origin confirmation are unavailable from this table. The early-cutoff endpoint includes participants randomized by September 22, 2010, allowing at least 14 weeks to December 30 for two assessments. Untreated or unassessed participants were classified as nonresponders. This is confirmed best complete or partial RECIST 1.1 response by cutoff, **not** first-scan shrinkage, a uniform 14-week risk, or the full 675 enrolled.

| Assigned treatment | Confirmed CR/PR | Nonresponse | Response proportion |
|---|---:|---:|---:|
| Vemurafenib | 106 | 113 | 106/219 = 48.4% |
| Dacarbazine | 12 | 208 | 12/220 = 5.45% |

From these four counts I get **+42.95 percentage points** (Newcombe 95% CI +35.37 to +49.93), risk ratio **8.87** (log-method 95% CI 5.03–15.64), two-sided Fisher P = 2.36 × 10⁻²⁶. Randomization supports a causal effect of assignment on this endpoint, subject to open-label assessment and ascertainment. The comparison cannot test a genotype–treatment interaction without a randomized WT stratum, and many treated patients did not respond. [Counts](../analysis/tables/trial.csv) · [calculation and eligibility](../analysis/logs/tumours.txt).

### What closes, and what remains open

The strongest explanation supported here is that many V600E melanomas require BRAF-driven MAPK signaling; vemurafenib occupies the kinase pocket, suppresses that signal early, and reduces cell accumulation. Genetic and chemical interventions, time ordering and human pharmacodynamic changes support this account. They do not require mutant-exclusive binding. Dependence, signaling context and engagement of other kinases could each contribute to functional selectivity.

No analyzed patient record combines quantified BRAF occupancy, free drug exposure, early pMEK/pERK, tumour cellularity and subsequent lesion-level response. The [NCT00405587 outcome file](https://clinicaltrials.gov/api/v2/studies/NCT00405587?fields=OutcomeMeasuresModule) lists baseline/day-15 phospho-ERK, cyclin D1 and Ki-67 as **NOT_POSTED**. A useful causal test would preserve signaling with a drug-resistant, catalytically matched BRAF allele and independently restore downstream MEK/ERK activity, measuring rescue of both pathway and fitness under drug with matched controls. Paired pretreatment and early biopsies in sequence-confirmed patients, including nonresponders and a comparison arm, linked to exposure, occupancy and serial imaging would test the clinical bridge. Even such a mediator analysis would require assumptions about confounding. The randomized benefit is established much more directly than its molecular mediation.

## Audit trail

[Input manifest](../analysis/inputs.tsv) gives archive URLs, byte sizes and SHA-256 values; [guide ranges](../analysis/guide_ranges.tsv) records the raw Avana file ID, byte intervals and digests. [Full-file check](../analysis/logs/fullcheck.txt) found identical BRAF/NRAS calls from the interval extraction and complete somatic file. [Replay script](../analysis/reproduce.py) runs the analyses under Python 3.12 with [these package versions](../analysis/requirements.txt); `python /app/analysis/reproduce.py --fetch` also retrieves inputs and reconstructs extracted tables. GEO accessions above identify matrix or count archives, not literature citations. The [analysis directory](../analysis/) contains the calculations, numeric logs and per-sample intermediates. All numerical inferences are conditional on the available records and stated filters.
