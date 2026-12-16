# HIF-2A dependence and belzutifan engagement: evidence audit

## Scope and access limitation

This report distinguishes measurements from predictions and does not treat a related compound as belzutifan. The two permitted XLSX workbooks could not be retrieved in this environment: the fetch action returned **“URL outside supported formats.”** Consequently, no observation-level growth values, group sizes, or experimental metadata were available for analysis. I therefore cannot identify any supported ccRCC model or estimate a growth effect. This is an access limitation, not evidence against HIF-2A dependence.

## Data and methods actually used

* `raw.d2`: PDB **6E3U**, fetched from `https://files.rcsb.org/download/6E3U.pdb`; inspection of `TITLE`, `COMPND`, `SOURCE`, `HETNAM`, `FORMUL`, and `SITE` records.
* `raw.d8`: PDB **5TBM**, fetched from `https://files.rcsb.org/download/5TBM.pdb`; inspection of construct metadata, sequence annotations, ligand identity, resolution, and binding-site records. A coordinate-contact calculation was attempted, but the ligand filter inadvertently matched only `HET` rather than `HETATM` records and returned zero ligand atoms; therefore **no contact distances are reported**.
* Other coordinate guesses were not used as evidence: 7U29 is SARS-CoV-2 Mpro/nirmatrelvir, 5L1L and 6E3V are DNA-polymerase structures, and 5SZS returned 404.

No precomputed findings, papers, landing pages, or answer databases were consulted.

## 1. Disease to target: unresolved from the acquired data

**Supported ccRCC models: none can be named from the accessible observations. Evidence grade: ungraded (no usable functional measurements), not “association” or “negative.”**

The workbooks were the designated sources for perturbation measurements, but their contents were unavailable. Thus there is no traceable estimate of:

\[
\Delta=\operatorname{mean}(\text{HIF-2A perturbation})-
\operatorname{mean}(\text{matched control})
\]

or of a relative growth ratio, uncertainty interval, or replicate-level significance. No non-targeting control, rescue, inactive-compound control, or HIF-1A-specificity comparison could be inspected. Reporting a model name or effect size would therefore be unsupported.

**Minimum missing observation:** perturbed ccRCC-cell growth values with EPAS1/HIF-2A knockdown, knockout, or selective inhibition; matched non-targeting/vehicle controls; biological replicates; and a model-by-model effect estimate. Target re-expression/rescue and evidence that perturbation actually reduces HIF-2A would strengthen this to causal evidence. Independently reproduced effects across multiple ccRCC models and perturbation methods would constitute independent convergence; results in one model should not be generalized to all ccRCC.

## 2. Target to drug: direct engagement of belzutifan is not established here

### Relevant direct measurement, but for a different ligand

PDB **5TBM** is an X-ray structure at **1.85 Å** titled “PT2385 bound to HIF2A-B*:ARNT-B* complex.” It contains **human EPAS1/HIF-2A chain A**, mapped to UniProt **Q99814**, and human ARNT chain B. Its Ligand **79A** is explicitly named **3-{[(1S)-2,2-difluoro-1-hydroxy-7-(methylsulfonyl)-2,3-dihydro-1H-inden-4-yl]oxy}-5-fluorobenzonitrile**, formula **C17H12F3NO4S**, i.e. the deposited PT2385 complex—not belzutifan. The deposited PAS-B site includes F244, S246, H248, M252, A277, F280, Y281, M289, S292, H293, L296, V302, S304, Y307, M309, T321, I337, C339, and N341.

This is **direct structural measurement for PT2385 binding to an engineered human HIF-2A/ARNT fragment**, with construct caveats: HIF-2A R247E, ARNT E348R, expression tags, and conflicts at the construct termini. It is not a whole-cell target-engagement assay and cannot simply be relabelled as belzutifan engagement.

### Controls against overinterpretation

PDB **6E3U** is not a belzutifan structure. It is a **2.85 Å mouse HIF-2 complex with agonist M1001**; its HNJ ligand has formula **C17H17N3O2S**. Its chain B is mouse EPAS1 and chain A is mouse ARNT. It therefore provides neither human-belzutifan engagement nor a suitable basis for transferring ligand identity.

**Verdict for human HIF-2A–belzutifan: unestablished by the records successfully retrieved. Evidence grade: no direct belzutifan measurement; the related-compound structure is supportive context only, not convergence for belzutifan.** Even a computational docking prediction for belzutifan would remain a prediction.

**Minimum missing observation:** an experimental human EPAS1/HIF-2A PAS-B complex with belzutifan itself, ideally an atomic-resolution co-structure, or a purified-protein binding assay using identity-verified belzutifan with vehicle and inactive/related-ligand controls. Cellular engagement would additionally require a direct occupancy assay in intact cells with an appropriate negative control. Neither PT2385 coordinates nor pharmacological response alone substitutes for those observations.

## Overall conclusion

The accessible public records do not permit either requested claim to be established as stated. The disease link has no analyzable observations because workbook access failed; the drug link has strong direct structural evidence only for the related ligand PT2385, not belzutifan. The appropriate conclusions are **“not evaluable from acquired data”** and **“not directly demonstrated here,”** respectively—not biological refutations.