# HRH1 in allergic rhinitis and chlorphenamine engagement

## Scope and bottom line

The named disease used here is **allergic rhinitis**, not an arbitrary inflammatory phenotype in a cell line. The supplied human nasal RNA counts support HRH1 being *expressed in nasal mucosa*, but they do not demonstrate histamine release, receptor activation on nasal sensory neurons/endothelium, or causation of sneezing, rhinorrhoea and nasal itch. Those three links therefore remain **association only** in the data I could analyze, not demonstration of the proposed causal chain.

The separate target–drug link is much stronger: a chemical-identity-matched human-HRH1 calcium assay reports a 56 nM antagonist AC50 and a separate radioligand-displacement filtration assay reports 33 nM. Another human CHO/HRH1 pyrilamine-displacement experiment reports an IC50 of 66 nM. The same assay series does not show agonism up to 30 uM. This is **direct receptor-pathway measurement with independent convergence**, although the public deposit summarises fitted values rather than providing individual wells or raw fits. **Clinical relevance of those constants is not established by public exposure data found here.**

## Search rules and what was actually analyzed

I used numerical files and sample metadata from GEO, BioStudies, RCSB and PubChem's downloadable BioAssay deposits, avoiding label/literature/curated-mechanism conclusions. PubChem compound and assay deposits are used as raw/near-raw numerical records, with the deposited study provenance identified only for distinguishing assay arms; no curated mechanism/affinity lookup outside the compound-specific raw result tables was used. Dataset descriptions were used only to locate and map experiments; they were not substituted for observations. All numerical statements below come from scripts and logs under `/app/analysis/`.

| Resource used | Unit of data | Processing and quality check |
|---|---|---|
| GEO GSE261239 | 46 paired human nasal scrapings, 11 allergic and 12 non-allergic participants; each person's saline and birch-pollen sample | STAR/GENCODE29 raw counts. Mapped sample-ID pairs from GEO metadata. Divided by total-count factors (within group), log2(count/scale+0.5). Within-person paired t tests, BH adjustment across genomewide genes at each time; then pre-specified gene effect comparisons. n=3/3/2/3 allergic pairs at 15/30/60/120 min and n=3/3/3/3 controls. |
| PubChem AID 1961764/5/6 | 170-/168-/1,250-compound numerical result exports; protein mapped to human P35367 | CID2725 row in each complete CSV export. Checked exact canonical chemical identity against raw SDF. Exported all censored values; did not treat the PubChem `Active`/`Unspecified` labels as a vehicle control. |
| PubChem AID 351895 and 86586 | Replicate independent binding records | Read chlorphenamine rows and units from complete numerical CSV records; checked chemical identity. Species are kept separate. |
| BioStudies S-BSST757 | 54 human plasma rows at nominal t0, t1, t2 | Extracted chlorphenamine-parent columns. Processing text describes UPLC triple-quadrupole measurement, triplicate extraction, deuterated standards and calibration interpolation. The file has no absolute unit, individual dose, or numeric t1/t2 and therefore cannot support nM exposure. |
| GEO GSE261706 one lane | Raw 10x barcode/feature/count matrix | GZIP integrity and exact bytes verified, raw >=1 UMI count by marker; no fully annotated clusters. Two AR donors/two controls and two lanes per donor exist; only one lane used for the restricted exploratory localization. CD45/CD15/CD31 enrichment cannot be used to estimate vessel abundance. |
| GEO GSE147333 and GSE211726 | FPKM/RPKM table from cells labelled shNT versus shHRH1, histamine stimulated | Inspected HRH1 itself in both batches and output all replicate values. Negative result concerning knockdown; no untreated cells in either design. |
| PDB 3RZE | Deposited coordinates at 3.1 Angstrom; doxepin ligand 5EH | BioPython atom distances (<=4.5 A) and UniProt **sequence only**. Not a chlorphenamine complex. No docking or derived binding claim. |
| ClinicalTrials.gov records | Trial metadata | Used as a source-discovery and a **negative data-availability** check only, never as a trial-efficacy result. |

Raw sources: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261239` ; `https://pubchem.ncbi.nlm.nih.gov/bioassay/1961765` (also /1961764, /1961766, /351895, /86586); `https://www.ebi.ac.uk/biostudies/studies/S-BSST757`; `https://www.rcsb.org/structure/3RZE`. Core saved commands/outputs are in `analysis/logs/nasal_bulk.log`, `analysis/outputs/hrh1_assays.csv`, `analysis/logs/pk_summary.log` and `analysis/logs/endothelial_validation.log`.

## Link 1A: histamine -> HRH1 -> nasal sensory-neuron symptoms

**Strength: association and compatibility only; neither neuronal perturbation nor symptom causation established.**

The nasal transcriptomic count matrix has nonzero HRH1 RNA in **22/22 allergic and 24/24 non-allergic nasal scrapings**. Across the 46, its median CPM is 17.15 in allergic and 9.63 in non-allergic samples (raw median counts 64 and 30). These whole-mucosa values do not assign receptor RNA to neurons or protein to the cell surface. There is no evidence here for a special disease-associated induction: HRH1 paired log2 change, allergic participants, was -0.081 (n=3), +0.555 (n=3), +0.930 (n=2), +0.609 (n=3) at 15/30/60/120 min. Adjusted P was 0.942/0.693/0.768/0.743, respectively. In non-allergic participants, between-group delta comparisons had P=0.704/0.201/0.399/0.178.

The nasal-mucosa matrix detects SCN9A RNA in 26/46 samples and TRPV1 in 41/46, but NTRK1 is detected in only 2/46. These marker signals and receptor overlap in whole-tissue RNA cannot demonstrate co-expression within one sensory neuron, C-fibre subtype or nasal afferent nerve ending. Indeed, the allergen/saline design is itself not a histamine challenge, contains no symptom scores or secretions, and does not isolate HRH1 from other inflammatory mediators. A nasal allergic response could be driven by multiple mediators in this assay. The absence of a significant transcript change should not be misread as absence of receptor activation: GPCR signalling need not alter its own RNA.

A cell-level, **exploratory one-lane check** of nasal CD45/CD15/CD31-depleted tissue (GSE261706 sample GSM8149310, AR1 lane1) reads 33,538 features in 10,606 barcodes. The raw count filter requires >=1 HRH1 UMI. HRH1 occurs in 373/10,606 cells (3.52%; total 544 UMIs). A simple >=2 of PECAM1/VWF/KDR/EMCN endothelial rule calls only 6 cells, zero HRH1-positive. HRH1 meets at least one of PECAM1 or VWF in 5 or 6 barcodes respectively; in this depleted sample only 64 and 63 cells express those markers at all. There are 116 TUBB3-or-UCHL1-positive barcodes, 12 with HRH1 and zero of these with TRPV1; 16/373 HRH1-positive cells contain TRPV1 but none of 12 generic neuronal-marker double-positive barcodes. Epithelial-marker-enriched cells account for 330 of 373 HRH1-positive cells (HRH1 in 330/4,331 >=2 EPCAM/KRT18/KRT8), but epithelial detection is not receptor action in nerves or blood vessels. Zero detection is not zero expression; these are just raw sparse-count rules, not a fully annotated clustering or protein measurement. This evidence is **mostly against successfully localizing the mechanism in this lane**, not proof of absence.


**Against / limitation:** I found no raw nasal-neuronal calcium/electrophysiology measurements paired to histamine, no HRH1-selective rescue experiment, and no per-person sneeze/itch score linked to histamine or a selective antagonist. The sparse exploratory scRNA-seq lane has no positive neuronal co-localization that resolves this. A separate validated 10x-style raw matrix in GSE256435, one BJ-iPSC sensory-neuron day-46 sample, has 13,753 barcodes x 60,676 genes. It contains HRH1 >=1 UMI in 610 cells (4.44%, Wilson 95% interval 4.10–4.79), TRPV1 in 46 (0.334%, 0.251–0.446), and **both in only 5 cells** (10.9% of TRPV1-positive cells, 95% interval 4.7–23.0). UCHL1/PRPH/TUBB3 generic neuronal markers are present in 12,851/13,753 cells; that's an identity-level quality check but not proof of every cell's sensory lineage. With five coexpressing barcodes and strong count sparsity, this is **direct low-level RNA co-detection, not functional histamine response**. It demonstrates plausible machinery in a surrogate model, not nasal-neuronal causation or calcium firing. No functional sample arm is deposited, so it cannot substitute for a nasal-neuron study or establish activation merely from HRH1 RNA.

**Needed to establish causal neuronal mechanism:** use isolated human nasal/trigeminal afferents with identity-marked sensory neurons, match vehicle against histamine dose curves, use HRH1 knockout followed by receptor rescue (or two independent blockers/knockdown), and measure calcium/firing. Then a randomized, double-blind selective HRH1 challenge in allergen-challenged people with sneeze count and itch scores, with a safer direct nasal-blocking strategy if ethically appropriate. Demonstration that direct histamine nasal provocation equals allergen symptoms, and is abolished locally by a selective HRH1 intervention, would link the receptor to symptoms.

## Link 1B: histamine -> HRH1 on vascular endothelium -> rhinorrhoea/leakage

**Strength for nasal vascular mechanism: weak association; receptor-specific functional evidence is missing.**

I found two apparently useful human endothelial datasets: GSE147333 has two `shNT` and two `shH1R` labelled samples under histamine (9 h), and GSE211726 has three of each under histamine (10 uM, 1 h). Neither has paired untreated endothelial cells, so the original histamine response cannot be separated by design. More importantly, the intended intervention **fails its own level-one check**. In GSE147333, HRH1 FPKM is 17.45/16.21 in shNT and 18.56/19.39 in shH1R, a *1.127-fold increase*, not depletion. In GSE211726, HRH1 RPKM is 29.36/26.70/27.86 (NT) versus 25.70/26.59/26.61 (KD), ratio 0.940, only -0.089 log2; adjusted P=0.579. Therefore the dramatic differences in other transcripts cannot be attributed specifically to HRH1 depletion on level-two validation. I exclude them as positive causal evidence, not reinterpret them as supporting PRGF/signalling conclusions.

The paired human nasal data showed no significant HRH1 induction at a time point after multiple-testing correction (all time points above). That does not prove absence of protein activation or local leakage.

**Against / limitation:** No nasal-endothelial protein, HRH1 knockdown with demonstrated knockdown, permeability measurement, histamine rescue or vessel-secretion readout was found. In the one-lane nasal control check, >=2 endothelial markers retained only six cells and none had HRH1 UMI; this is not absence of endothelial HRH1 protein because the protocol depleted CD31-positive cells. No positive endothelial RNA localization was obtained here. HUVEC would not be a nasal endothelial sample even if shRNA worked. No nasal secretion volume, plasma extravasation or submucosal-gland mechanism was measured.

**Needed for causal tissue assignment:** use primary human microvascular nasal endothelial monolayers (and perivascular cells separately), quantify HRH1 protein/surface expression, test histamine with vehicle controls, and show concentration-related transendothelial electrical resistance or tracer flux changes that are genetically rescued/abolished by HRH1 intervention. Include antagonist alone and an alternative-receptor null control. Then link that to experimentally quantified nasal secretion/serous content in allergen-challenged humans. Without that, the vague title “histamine acting on vascular endothelium” is a plausibility statement, not a causal result.

## Link 1C: allergic rhinitis -> local histamine trigger

**Strength: not measured here.** The nasal count matrices cannot quantify histamine concentration nor show release on sensory or endothelial cells. HDC expression would not be a proxy for extracellular histamine; I intentionally did not use it as such. Raw mast-cell mediator measurements in paired nasal fluid before/after allergen challenge, ideally linked to the exact symptoms/receptor blockade, are the missing observations.

## Link 2: chlorphenamine -> HRH1 engagement and antagonism

#### A concise strength statement
Human radioligand and functional results converge on nanomolar drug activity, but a fitted IC50/AC50 is not a Kd. Functional antagonism is a perturbation-type observation with the assay controls that have been deposited; unmatched compound rows are not a matched vehicle control. There is no physical intracellular occupancy, target-protecting chemical probe, or drug–HRH1 crystal complex here.

### Direct measurements and independent convergence

CID 2725's canonical SDF SMILES exactly matches the SMILES attached to the numerical test result in each reported assay. It is the racemate as represented, with an undefined stereocentre; these values cannot be assigned to one enantiomer.

| Assay | Biological endpoint | Deposited result | Level allowed |
|---|---|---:|---|
| PubChem AID 1961766 | Human HRH1 radioligand displacement by filtration | AC50 **33 nM** | Direct ligand-displacement measurement (not necessarily a Ki; tracer/purity correction absent). |
| PubChem AID 351895 | Human HRH1 in CHO cells, [3H]pyrilamine displacement | IC50 **66 nM** | Direct binding in separate experimental series. |
| PubChem AID 1961765 | Human HRH1 antagonism, cell-based fluorescent-imaging plate reader | AC50 **56 nM** | Direct functional antagonism (not a binding constant). |
| PubChem AID 1961764 | Human HRH1 agonism, same cell method | AC50 **>30,000 nM** | At least a strong distinction from agonism; long flat/censored record. |
| PubChem AID 86586 | Guinea-pig cortex [3H]mepyramine displacement | IC50 **8.8 nM** | Convergence from a different species/system; not a human affinity and not clinical exposure. |

Binding 33 nM and functional antagonism 56 nM are within 1.7-fold; the independent human radioligand IC50 at 66 nM is similarly close (2.0-fold vs binding). This convergence is meaningful despite incompletely described fit models. The functional and radioligand series contain 168 and 1,250 compounds, respectively, with many `Unspecified` outcomes/censored values. I did not count other compounds as vehicle controls: **no uncompressed per-well concentration curves, replicate values, vehicle blanks, nonspecific radioligand binding or confidence intervals are present in the deposits**. The `activity` marks use an administrative <=10 uM rule. A structural docking score was not generated because it would be weaker than these displacement results.

**Measurement caveats:** HRH1 selectivity versus other biogenic-amine receptors is not measured by these few assays, and I do not infer it from symptom relief or drug history. The 2023 dataset deposit is traceable to ChEMBL IDs CHEMBL5291807–5291809 as original record provenance but was accessed through PubChem's raw JSON/CSV rather than by querying a mechanism/target summary at its source. Its `Comment` says “homologous protein target assigned” although Target/Name/P35367 says human HRH1. This metadata conflict and absent raw protocol mean I describe the exact reported endpoint, not certify it as a native-tissue human measurement. The radioligand name for AID 1961766 is absent from the deposit. Common nonspecific binding by basic/lipophilic compounds cannot be ruled out from these data alone, though two human displacement results and functional antagonism make an artifact-only explanation considerably less satisfying.

### What the crystallographic coordinates can and cannot add

The human HRH1 structure PDB 3RZE, at 3.1 A resolution, has **doxepin** (5EH, chemical name `(3E)-3-(dibenzo[b,e]oxepin-11(6H)-ylidene)-N,N-dimethylpropan-1-amine`), not chlorphenamine. Computing the 4.5 A coordinate contact list yields receptor residues D107, Y108, S111, T112, I115, W158, T194, N198, F199, F424, W428, Y431, F432, F435, I454 and Y458. This demonstrates a depression/ligand environment in the deposited doxepin complex and adds no direct contact for chlorphenamine. Doxepin ligand B-factors vary considerably (for example 29.88 to 135.70 at listed atoms), so a precise drug-contact map would be over-interpreted. It is a **structural control only**, not a direct-measurement corroboration of chlorphenamine occupancy, pose, affinity or receptor selectivity. No docking-based promotion of this result is made.

### Clinical concentrations: the unresolved portion

The searched public files do not establish that the usual rhinitis exposure reaches 33–66 nM free drug at nasal sensory neurons or endothelial cells. The S-BSST757 human LC–MS/MS workbook includes chlorphenamine plasma at t0/t1/t2 in 54 rows: 46 known pre-dose zeros; other post-dose values included 44 and 45 positive at two times; 36 rows had rises over their own known pre-dose baseline at both post-dose times. This shows a **detected post-dose signal that is not contaminated throughout predose**, not a calibrated nanomolar exposure. Numeric columns contain values spanning 0–350.4762 and cannot be interpreted as ng/mL or nM: the workbook has no absolute unit, t1/t2 numeric clock times, exact cig/subject dose or numeric calibration output. It says “as normal prescription”. Consequently numeric medians of these unknown units are inappropriate for an exposure comparison; no Cmax or free concentration is inferred.

ClinicalTrials.gov queries did not disclose a raw single-agent Tmax/Cmax dataset for therapeutic rhinitis: NCT01008397 (12 mg tannate, planned five blood draws) was withdrawn with actual enrolment zero and no results. NCT04790487 (nasal spray) was also withdrawn; NCT02722083 ended without public result data; combination or active-versus-active designs would confound drug-only causal efficacy and were not promoted to evidence. Their existence cannot provide a clinical exposure range.

**Therefore the requested answer on clinical relevance is uncertain, not positive by inferential momentum.** The reported 33–66 nM concentrations refer to assay buffer, not unbound nasal tissue. Plasma Cmax isn't local free concentration, and whole-plasma concentration doesn't equal free concentration. Needed is LC–MS/MS plasma *and capillary microdialysis or nasal-tissue unbound concentration*, with calibrated standard, known racemate/stereochemistry and exact time after a standard single-agent dose, plus experimentally measured nasal unbound exposure over symptom relief. Connect that directly to human-HRH1 Kd/Ki with the same radioligand and receptor state. In that experiment, the clinically observed unbound concentration must span the receptor's occupancy range and block a histamine response at that exposure. Meanwhile the chain supports **direct in-vitro binding and functional antagonism; clinical exposure/occupancy remains unquantified**.

As a pharmacodynamic nuance, HRH1 is a constitutively active GPCR in principle; an allosteric/inverse-agonist AC50 need not equal competitive Ki. The measured calcium antagonist could incorporate signalling desensitization and the fluorescent signal is not receptor binding. I call it functional antagonism, and binding only the radioligand displacement.

## Controls, weak results, and synthesis

- **Saline baseline controls** are real paired human controls in GSE261239; the non-allergic challenge arm helps control generic effects of birch provocation. The biological replicate per time point is small and discrete across doses, so no treatment-genotype interaction survives correction.
- **shNT controls fail to rescue endothelial interpretation** because HRH1 itself is not knocked down in the table; non-targeting control and deposited values are included in `analysis/outputs/endothelial_validation.tsv`. Very large differential counts at other genes are not proof of perturbation.
- **No detectable agonism at tested range** (antagonism 56 nM versus agonism >30 uM) supports the direction of the drug's assay action, but assay differences do not automatically establish inverse agonism.
- **Independent binding orthogonal to functional readout** establishes direct displacement as far as deposited data permit. Structure alone would not establish binding, was not docked, and no affinity is inferred from it.
- **Negative PK calibration** is explicit rather than inferring nM from instrument-area-type values or guessing therapeutic dose. Literature, label-sourced pharmacology and source-provided summaries were not used as conclusions.
- The public RNA data do not address disease onset timing or local histamine; no histamine receptor genotype/N-of-one challenge/medelian-randomization conclusion is substituted for those missing observations.

## Conclusion

For the **target–drug** link, good direct radioligand and cell-based human-HRH1 pharmacology and cross-system convergence show that chlorphenamine binds HRH1 (reported 33/66 nM in radioligand settings) and functionally antagonizes it (56 nM) without corresponding agonism (>30 uM). This is *direct pharmacological measurement* at a *controlled perturbation* level, but not a measured occupancy determination and not a demonstration of a clinically effective nasal exposure.

For the **disease–target** link, only nasal HRH1 transcript presence and weak temporal associations are supported here; **sensory sneeze/itch** and **endothelial rhinorrhoea** causation have not been independently established from these public observations. The needed selective HRH1 perturbations in nasal sensory neurons and endothelial barrier, tied to symptom outcomes and direct mediator concentrations, are identified above. The data do not license the full proposed causal chain yet even though the pharmacology link is convincing in vitro.

## Reproducibility

- `analysis/scripts/nasal_bulk.py`, `analysis/outputs/feature_results.tsv`, `analysis/outputs/paired_*.tsv`
- `analysis/scripts/endothelial_validation.py`, `analysis/logs/endothelial_validation.log`
- `analysis/scripts/nasal_one_lane.py`, `analysis/logs/nasal_one_lane.log`, `analysis/outputs/nasal_AR1_summary.csv`; `analysis/scripts/sensory_singlecell.py`, `analysis/logs/sensory_singlecell.log`
- `analysis/scripts/pk_summary.py`, `analysis/logs/pk_summary.log`, original workbook `data/pk/HULAFE_PK_8h.xlsx`
- `analysis/outputs/hrh1_assays.csv`, raw PubChem CSV/JSON files in `data/pubchem/`; `analysis/scripts/structure_contacts.py` and `analysis/outputs/structure_contacts.txt`
- `analysis/scripts/fetch_sensory_chunks.py` documents data retrieval, not a precomputed analysis; `analysis/outputs/evidence_strength.csv` grades each link
- `analysis/ANALYSIS_NOTES.md` identifies failed sparse downloads and other unvalidated exploratory files that were not used.
