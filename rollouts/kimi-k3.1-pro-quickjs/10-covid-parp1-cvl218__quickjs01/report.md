# PARP1—COVID-19—CVL218: evidence reconstruction

## Executive conclusion

**The full chain is not established by the data analysed here.** The disease–target link remains **unassessed**, not negative: attempts to retrieve raw count files from the public GEO accession GSE147507 failed. For the target–drug link, I verified the chemical identity records returned for CVL218 and analysed a human PARP1 catalytic-domain crystal structure, but that structure contains **rucaparib, not CVL218**. It therefore does not demonstrate CVL218 binding or inhibition. No docking score is promoted to binding evidence.

CVL218 is an **early clinical-stage candidate**; this analysis provides no evidence of clinical efficacy or target engagement in patients.

## Data and processing

All fetched raw text and executed JavaScript are retained under `/app/analysis`; the data identifiers below refer to the saved fetch results.

| Data ID | Source and processing | Result |
|---|---|---|
| `raw.d1` | PubChem name-based SDF retrieval; parsed the returned records and chemical-property fields | CID **71488522**, free base: formula **C17H15FN2O2**, molecular weight **298.31**, exact mass **298.11175589**, canonical/connectivity SMILES `CNCC1=CC=C(C=C1)C2=CC3=CC(=CC(=C3O2)C(=O)N)F`, InChIKey **ROBJKLPZIPNAMV-UHFFFAOYSA-N**. The V2000 record contains 22 heavy atoms. A separate CID **117734810** hydrochloride record has InChIKey **GPFWTAVHQKERKY-UHFFFAOYSA-N**. |
| `raw.d5` | UniProt human PARP1 FASTA; joined sequence lines and counted residues | UniProt **P09874**, human PARP1, **1,014 residues**. This confirms the human protein construct/reference sequence, not activation in disease. |
| `raw.d6` | Parsed PDB **4RV6** mmCIF entity, experiment, refinement, and coordinate headers | Title identifies human PARP1 catalytic domain with **rucaparib**. Entity metadata specify catalytic PARP domain **residues 662–1011**; ligand entity is rucaparib (`RPB`), with 24-coordinate-atom ligand entries in each of two ligand chains. X-ray diffraction, resolution **3.19 Å**, R-work **0.1811**, R-free **0.2123**. |
| `raw.d9` | Fetched but identified from its own title as an off-scope pathogen structure | Excluded; no pathogen sequence or structural analysis was performed. |

Two attempted GEO count-file URLs returned HTTP 404. Consequently, no expression matrix, sample metadata, differential-expression statistic, single-cell measurement, proteomic measurement, or severity association was available for computation. The failed retrievals are not evidence against the disease hypothesis.

## Link 1: PARP1/PARylation in COVID-19

**Evidence strength: not established from the executed analysis.**

The FASTA supports only the existence and sequence identity of human PARP1. The crystal structure supports the presence of a druggable-looking catalytic-domain binding site for *another* inhibitor, but says nothing about PARP1 abundance, activity, PARylation, cell-death signalling, innate immunity, inflammation, or COVID-19 severity. There was no human infection transcriptomic/proteomic result and no PAR-specific measurement in the retrieved evidence.

Missing observations needed to strengthen this link are:

1. matched human infection and uninfected-control molecular measurements, with cell composition and clinical severity accounted for;
2. a direct PARylation/PAR-turnover measurement, because PARP1 transcript or protein abundance would not by itself establish catalytic activation;
3. pathway and cell-death readouts linked to that activity;
4. controlled PARP1 loss-of-function versus inhibitor perturbation, rescue and inactive-compound controls to distinguish PARP1-specific causality from association or generic inflammatory/cytotoxic effects.

Thus I assign neither “association” nor “causality” here: the underlying observations were not successfully obtained.

## Link 2: direct CVL218 binding to human PARP1 and catalytic inhibition

**Chemical identity: directly verified at the record level. Direct CVL218 binding: not established. Catalytic inhibition: not measured. Independent convergence: absent.**

The two PubChem records distinguish the free base from its hydrochloride. Future structural or biophysical comparisons must preserve this distinction and use the appropriate InChIKey rather than silently mixing records. The SDF retrieval establishes identity only; it supplies no affinity, selectivity, intracellular engagement, or enzymatic IC50.

The 4RV6 coordinates are a useful **human-target/structural control**: they directly demonstrate a rucaparib–human-PARP1 catalytic-domain complex and provide residue and coordinate data that could support pose/hypothesis assessment. They are **not CVL218 engagement data**, and rucaparib cannot serve as a positive control for the proposition that CVL218 binds. No CVL218-bound coordinate model, ligand electron density, measured binding constant, enzymatic dose–response measurement, or counter-screen was obtained.

The missing decisive observations are an unambiguous CVL218-bound human PARP1 structure with ligand-density validation, or orthogonal direct-binding measurements on purified human catalytic domain. Interpretable catalytic inhibition additionally requires biochemical PARylation inhibition across concentration, appropriate inactive-compound and assay-interference controls, and selectivity/engagement measurements that distinguish catalytic inhibition from generic assay artefacts. None of these was available to my computation.

## Overall assessment

The strongest directly measured result is **rucaparib binding in a human PARP1 catalytic-domain crystal structure**, which is structurally relevant background but does not support attribution to CVL218. The only CVL218-specific result is unambiguous chemical-record resolution. There is no valid basis in this run to upgrade either disease association to causality or chemical plausibility to binding/inhibition. The requested chain therefore remains **unproven**, with the disease link data-limited and the drug link limited to identity plus non-CVL218 structural context.