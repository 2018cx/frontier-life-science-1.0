# TTR in ATTR cardiomyopathy and tafamidis engagement

## Scope and reproducibility

I used only primary public data records and ran the analyses locally on 17 December 2026.  The coordinate files, scripts and captured outputs are in [`/app/analysis/`](../analysis/).  The main retrieval/processing commands were:

```sh
curl https://files.rcsb.org/download/{1F41,1DVQ,3TCT,6E6Z,6E72,6E74,8E7D,8TDN,8TDO,9D21,9BDM,9BDR,9NNN}-assembly1.cif
python /app/analysis/structural_metrics.py
python /app/analysis/ligand_contacts.py
python /app/analysis/source_capture.py
python /app/analysis/clinvar_extract.py
python /app/analysis/ctgov_extract.py
```

RCSB entries were read through the RCSB data API and coordinate files.  The human TTR sequence was downloaded from UniProt REST (`P02766.fasta`), and ligand identity was checked independently against PubChem REST (CID 11001318).  I did not use a paper, its abstract, PubMed/Europe PMC, Open Targets, DrugBank, DGIdb, STRING, KEGG/Reactome, ChEMBL mechanism/activity records, BindingDB, Wikipedia or a chat-generated answer.

The machine-readable sources are [RCSB entry 8E7D](https://data.rcsb.org/rest/v1/core/entry/8E7D), [9D21](https://data.rcsb.org/rest/v1/core/entry/9D21), [8TDN](https://data.rcsb.org/rest/v1/core/entry/8TDN), [8TDO](https://data.rcsb.org/rest/v1/core/entry/8TDO), [3TCT](https://data.rcsb.org/rest/v1/core/entry/3TCT), [6E6Z](https://data.rcsb.org/rest/v1/core/entry/6E6Z), [6E72](https://data.rcsb.org/rest/v1/core/entry/6E72) and [6E74](https://data.rcsb.org/rest/v1/core/entry/6E74); the associated coordinate files are linked by each entry's download record.  Sequence, ligand and trial data came from [UniProt P02766 FASTA](https://rest.uniprot.org/uniprotkb/P02766.fasta), [PubChem tafamidis properties](https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/tafamidis/property/CanonicalSMILES,InChIKey/JSON), and the [ClinicalTrials.gov NCT00409175 API](https://clinicaltrials.gov/api/v2/studies/NCT00409175), [NCT01994889 API](https://clinicaltrials.gov/api/v2/studies/NCT01994889) and [NCT00630864 API](https://clinicaltrials.gov/api/v2/studies/NCT00630864).

## Link 1: disease -> TTR

### Direct observations from deposits

The data contain an electron-microscopy reconstruction from a human heart containing wild-type TTR fibril (8E7D, 3.31 Å), and independent heart-derived fibril reconstructions from TTR-variant cases: T60A (9D21, 3.4 Å) and I84S (8TDN/8TDO, 3.1 Å).  The RCSB metadata identify the experimental method and the source as heart tissue; the conclusion below comes from my coordinate/sequence inspection rather than the entry title.

I compared each modeled chain with the mature P02766 sequence.  In 8E7D, all observed residues agree with the WT sequence (the reconstruction has unresolved segments, but no observed substitutions).  In 9D21, the modeled residue at mature position 60 is A instead of WT T.  In 8TDN/8TDO, the modeled residue at mature position 84 is S instead of WT I.  Thus the variant residue is physically present in fibrils extracted from diseased hearts.  The two I84S maps provide an especially useful convergence/control: the same case has a WT-morphology fibril (8TDN) and a variant-type fibril (8TDO), and both coordinate models carry the I84S sequence change.  Additional heart-derived V122-related fibril coordinates are in 9BDM/9BDR.  These are direct composition/structure measurements, not a docking prediction.

ClinVar REST records were used only to check variant identity aliases and population-frequency fields (for example, T60A is the mature-protein alias of c.238A>G/p.Thr80Ala; the returned gnomAD values are about 0.00000–0.00001).  I did not use ClinVar's aggregate clinical label as the causal evidence.

### What this establishes

* **TTR is present in myocardial amyloid:** direct measurement in a WT heart fibril map (association of the protein with the lesion; strong compositional evidence).
* **Pathogenic-variant cases converge on the same protein:** direct measurement of T60A and I84S within heart fibril structures, plus independent reconstructions/cases (independent convergence).
* The result is consistent with variant and WT ATTR disease involving TTR fibrils, but it does **not** by itself observe tetramer dissociation before deposition.  A fibril is an end state; the maps do not provide a time series, soluble-tetramer concentration, dissociation rate, or a myocardial TTR-loss/rescue perturbation.  They also do not contain donor ages or an age-stratified non-amyloid cardiac control, so the specific “wild-type ageing causes” part is not directly tested here.

Therefore this link is **direct disease-material association plus independent structural convergence**, but not a causal perturbation experiment.  The specific claim that pathogenic variants (and normal ageing) *cause* tetramer dissociation and deposition remains one step stronger than these public measurements.  To reach causal level would require, for example, controlled WT/variant TTR expression or knockdown/rescue in a cardiac model with quantitative tetramer-dissociation and deposition endpoints, or longitudinal human data measuring tetramer state before myocardial amyloid appears.  The WT heart map alone also cannot establish an ageing mechanism or age dependence.

## Link 2: tafamidis -> TTR binding and quaternary-state stabilization

### Direct structural binding measurement

PubChem gives tafamidis InChIKey `TXEIIPDJKFWEEC-UHFFFAOYSA-N`.  The RCSB chemical component `3MI` present in the structures has the same InChIKey and the same canonical connectivity (2-(3,5-dichlorophenyl)-1,3-benzoxazole-6-carboxylic acid), establishing ligand identity without relying on a target database.

High-resolution X-ray structures resolve this ligand in TTR tetramers:

| PDB | sample | resolution | assembly read from RCSB | ligand copies |
|---|---|---:|---|---:|
| 3TCT | WT TTR + 3MI | 1.30 Å | tetramer, 4 protein chains | 4 |
| 6E6Z | WT TTR + 3MI | 1.75 Å | tetramer, 4 protein chains | 4 |
| 6E72 | Val30Met TTR + 3MI | 1.45 Å | tetrameric crystal assembly | 4 |
| 6E74 | Leu55Pro TTR + 3MI | 1.60 Å | tetrameric crystal assembly | 4 |

I computed all heavy-atom distances from each ligand to every protein chain.  In 3TCT, one ligand has 3.23 Å as its closest protein contact and contacts six residues on one subunit and seven on the symmetry-related partner; the corresponding 6E6Z minimum is 3.13 Å (six and seven residues).  The same channel geometry is present in the V30M and L55P structures.  This is **direct structural evidence of binding at the tetramer interface**, not a docking score.  RCSB assembly records independently report four protein copies, four non-polymer ligand copies and buried tetramer surfaces of 3194.6 Å² (3TCT) and 3309.8 Å² (6E6Z).  As a structural control, apo WT TTR (1F41) is also a tetramer; superposition of chain A gives 0.406 Å Cα RMSD between 1F41 and 3TCT.

### Functional stabilization with a control arm

I extracted the posted group-level results from ClinicalTrials.gov API JSON (files [`NCT00409175.json`](../analysis/NCT00409175.json), [`NCT01994889.json`](../analysis/NCT01994889.json), [`NCT00630864.json`](../analysis/NCT00630864.json)); the assay definition is included verbatim in the captured output.  The assay measures a fraction of initial (FOI): immunoturbidimetric TTR tetramer concentration after denaturation divided by before denaturation, with stabilization defined from the on-treatment versus baseline FOI.

* **NCT00409175 (familial amyloidosis, randomized, quadruple-masked placebo):** at week 8, 98.4% (63 tafamidis-evaluable) versus 6.7% (60 placebo), a 91.7 percentage-point difference.  At months 6, 12 and 18 the reported differences are 94.8 (100.0% vs 5.2%), 95.9 (97.9% vs 2.0%) and 97.9 (97.9% vs 0.0%) percentage points, respectively.
* **NCT01994889 (TTR cardiomyopathy, randomized, quadruple-masked placebo):** at month 1, 86.1% (245 tafamidis) versus 3.5% (170 placebo), an 82.6 percentage-point difference.
* **NCT00630864 (non-V30M variants, open-label):** 94.7% of 19 evaluable participants at week 6; 100.0% of 18 at month 6 and 100.0% of 17 at month 12.  This study has no placebo arm, so it is supportive but weaker than the randomized comparison.

These are **direct human tetramer-state measurements with a placebo control** in two studies, converging with the ligand-resolved tetramer structures.  They strongly support target engagement and stabilization of the disease-relevant quaternary state.  The assay is a denaturation/FOI surrogate rather than a single-molecule dissociation-rate measurement, and the posted results are group summaries rather than raw per-participant traces.

### Limits of the target-drug link

The public data assembled here do not include an independent SPR/ITC binding constant, a tafamidis-free/tafamidis-paired kinetic dissociation curve for each variant, or a site-directed resistance mutation showing loss of both ligand binding and stabilization.  Thus “tafamidis binds TTR” is **directly measured by crystallography**, and “tafamidis stabilizes tetramer in people” is **directly measured by a controlled FOI assay**; the causal molecular statement that this particular binding event changes the dissociation rate is supported by independent structural and functional convergence, not by a complete binding-kinetics perturbation series.

## Overall conclusion

The chain is well supported at two different evidential levels.  Heart-derived fibril coordinates directly identify TTR in WT and multiple variant ATTR deposits, with independent structural convergence, but they do not alone prove the preceding tetramer-dissociation/ageing causal mechanism.  Tafamidis is directly resolved in the TTR inter-subunit channel in WT and variant tetramers, and placebo-controlled human FOI measurements show a large and sustained increase in the stabilized-tetramer endpoint.  The target-drug link is therefore stronger than the disease-mechanism link: direct binding plus controlled target-engagement/stabilization, while the missing causal experiment is a quantitative dissociation/deposition perturbation with appropriate WT, variant and rescue controls.

## Data and output index

* [`structural_metrics.txt`](../analysis/structural_metrics.txt): chain sequences, ligand contacts, inter-chain contacts and apo/bound RMSD.
* [`ligand_contacts.txt`](../analysis/ligand_contacts.txt): per-residue heavy-atom contacts for every 3MI copy.
* [`source_capture.txt`](../analysis/source_capture.txt) and [`rcsb_metadata.json`](../analysis/rcsb_metadata.json): RCSB metadata and assembly measurements.
* [`clinvar_extract.txt`](../analysis/clinvar_extract.txt): variant aliases/frequency fields.
* [`ctgov_extract.txt`](../analysis/ctgov_extract.txt): ClinicalTrials.gov endpoint descriptions, denominators and group values.
