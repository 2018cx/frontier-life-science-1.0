# HRH1 in allergic rhinitis and chlorphenamine engagement: status of the evidence build

Date: 2026-12-14 (UTC). Workspace: `/app`.

## Outcome first

**Neither link could be rebuilt from raw data in this session, because no public data could be downloaded.** Outbound HTTPS failed for every repository required (RCSB PDB, PDBe, UniProt, PubChem, NCBI GEO/E-utilities, Google Cloud storage for GTEx and FinnGen, PyPI, GitHub). The proxy at `192.168.64.1:17897` answers every `CONNECT` with 200 and then never completes a TLS handshake (`http=000 connect=200 tls=0`, see `/app/analysis/logs/network_diagnostics.txt`). Probing continued from 22:44 to 23:04 UTC with no change; plain HTTP through the same proxy is rejected with `400 Bad Request` from the proxy itself (`/app/analysis/logs/netprobe.log` holds the earlier probe loop).

The only analysis that was executed is a computation on a ligand structure I drew myself (Section 3). No structure, sequence, expression matrix, perturbation count, summary statistic or assay record was obtained, so no statement below about HRH1 biology or chlorphenamine pharmacology is backed by a number produced in this session. I have not filled the gap with values recalled from labels, reviews or ChEMBL, because that would break the rule that every number must come from an executed command.

| Link | Highest evidence level reached in this session | Verdict |
|---|---|---|
| 1. Histamine → H1 receptor on nasal sensory neurons and nasal endothelium → sneeze, rhinorrhoea, itch | None (no data) | **Not established here.** Remains a hypothesis for the purposes of this report. |
| 2. Chlorphenamine functionally antagonises HRH1 at clinical exposure, with direct engagement | None (no receptor, assay or exposure data); only ligand structure descriptors computed | **Not established here.** |

## 1. What was attempted

| Intended source | Intended raw data | Result |
|---|---|---|
| RCSB PDB (`files.rcsb.org`), PDBe | H1 receptor crystal structure with a bound inverse agonist, for docking chlorphenamine into the orthosteric site | TLS handshake never completed (0 bytes) |
| UniProt REST | HRH1 (reviewed entry) sequence, to check the amine-binding aspartate in TM3 and to identify the species variants | Timed out |
| PubChem PUG REST | Chlorphenamine identity record and SDF, to verify the structure used in Section 3 | Timed out |
| NCBI E-utilities, GEO FTP | Count matrices from human trigeminal ganglion and nasal mucosa single-cell RNA-seq to measure HRH1 in sensory neurons and endothelial cells | Timed out |
| Google Cloud storage (GTEx, FinnGen) | GTEx gene TPM for HRH1 across tissues; FinnGen allergic rhinitis summary statistics at the HRH1 locus | Timed out |
| PyPI | Packages for docking and molecular dynamics (OpenMM, a docking engine) | Timed out; not installable |

No file was written to `/app/data/raw/`. Diagnostics are in `/app/analysis/logs/`.

## 2. Link 1 (disease → target): what is missing

To call this link supported at the level of **direct measurement plus perturbation with controls**, the following observations would each have to be produced from raw data. None was.

1. **Receptor presence on the proposed cell types.** HRH1 transcript counts in human trigeminal ganglion neurons (especially the peptidergic, nociceptive subset that innervates the nasal mucosa) and in endothelial cells of human nasal mucosa, from public single-cell count matrices, with a positive control gene expressed in the same cells and HRH1 compared against the other histamine receptors. Without this, "H1 receptor on nasal sensory neurons and vascular endothelium" is only an assumption about where the drug acts.
2. **Histamine presence at the site.** Mediator measurements in nasal secretions or lavage after allergen challenge versus diluent challenge, showing histamine release in the same subjects who sneeze and itch.
3. **Perturbation with controls.** In humans: allergen challenge after H1 blockade versus placebo versus a drug acting on a different pathway, with sneeze counts, rhinorrhoea weight and itch scores recorded; in animals: sensory-neuron-specific Hrh1 deletion or Hrh1 deletion in endothelium versus littermate controls, with the histamine- or allergen-evoked response measured. A selective loss of the response in one compartment would attribute the mechanism to that compartment.
4. **Convergence.** Genetic or multi-omic support (for example, an allergic rhinitis association at the HRH1 locus in FinnGen or another biobank). This is expected to be weak for a target whose effect is pharmacological rather than inherited, and it would not by itself raise the link above association.

Nothing in this session contradicts the hypothesis either. The link is simply untested here, and its strength is **unknown, not weak**.

## 3. Link 2 (target → drug): the one computation performed

 Script: `/app/analysis/scripts/01_ligand_props.py`; output: `/app/analysis/logs/01_ligand_props.log`.

Chlorphenamine was drawn from its systematic name (2-[p-chloro-[2-(dimethylamino)ethyl]benzyl]pyridine) as the SMILES `CN(C)CCc1ccc(Cl)cc1C(c2ccccn2)` and described with RDKit 2024.09.6:

| Property | Value |
|---|---|
| Molecular formula | C16H19ClN2 |
| Heavy atoms | 19 |
| Molecular weight | 274.795 |
| Crippen logP | 3.43 |
| Topological polar surface area | 16.13 Å² |
| H-bond donors / acceptors | 0 / 2 |
| Rotatable bonds | 5 |
| Basic centres present in the structure | one tertiary aliphatic amine and one pyridine nitrogen |

Two cautions about this table. First, the structure has **not** been checked against the PubChem record, because PubChem was unreachable; it is correct to the best of my reading of the name, and the first SMILES I wrote was in fact wrong (it gave C22H22Cl2N2) and was corrected before this output. Second, a formula and a logP say nothing about receptor binding. The presence of a protonatable tertiary amine is the feature shared by many aminergic GPCR ligands, but whether this molecule sits in the HRH1 orthosteric pocket, and with what affinity, requires a measured affinity or a computed pose inside an experimental receptor structure. Neither was possible.

To establish this link, the missing observations are:

1. **Direct engagement:** a radioligand competition or binding measurement for chlorphenamine at human HRH1 in a membrane or purified-receptor assay with a saturating positive control, or a co-structure / cryo-EM or a well-validated docking pose in the experimental H1 receptor structure showing the protonated amine on the conserved TM3 aspartate. Docking would count only as **prediction**.
2. **Functional antagonism:** a concentration–response experiment in which chlorphenamine shifts a histamine dose–response curve to the right (competitive, surmountable) or reduces the maximal response, in a cell line expressing HRH1, alongside vehicle and a receptor-free control.
3. **Clinical exposure:** an unbound plasma concentration–time profile after a therapeutic oral dose, to compare with the unbound affinity constant (target coverage). This is the comparison that decides "at clinically relevant exposures", and it needs both a measured affinity and a measured exposure.
4. **Independent convergence:** reversal of a histamine-induced transcriptional or contractile signature by chlorphenamine in a public perturbation dataset, with matched controls.

## 4. Controls used

- Network controls: a plain-HTTP request to the proxy (rejected at the proxy, confirming the failure is upstream of any specific repository), and repeat probes over 20 minutes.
- Structure control: molecular formula computed from the drawn structure and checked against the heavy-atom count; the erroneous first structure was discarded on this basis.

No positive or negative biological control could be run, because no biological data was loaded.

## 5. Conclusion and what remains uncertain

Both links are **untested in this report**. The hypotheses are plausible and widely described, but under the rules of this task that background carries no weight, and I have not used it as evidence. Everything of substance remains uncertain: whether HRH1 is expressed in human nasal-innervating sensory neurons and nasal endothelium, whether blocking it there causes the relief of symptoms, whether chlorphenamine binds human HRH1, with what affinity and mode, and whether unbound clinical concentrations cover that affinity.

The analysis can be rerun without changes to the plan once outbound HTTPS works: pull the H1 receptor structure and the PubChem record, pull trigeminal ganglion and nasal mucosa count matrices and quantify HRH1 by cell type, pull GTEx and FinnGen for the convergence check, dock chlorphenamine as a labelled prediction, and report each link at the level the data actually supports.
