# Evidence reconstruction for gastric H+/K+-ATPase and omeprazole

## Result

The public data analyzed here establish that **ATP4A and ATP4B form the ATP-driven H+/K+ transport machinery concentrated in human gastric parietal cells**. A wild-type enzyme structure contains a phospho-analog at its catalytic aspartate, magnesium, and bound cations. The three receptors named in the question are expressed in the same parietal-cell class. This is direct evidence for the molecular apparatus and for signaling convergence on one cell type. It makes the terminal-step claim a strong mechanistic prediction, but these records do not contain the controlled blockade experiment needed to measure how much acid falls after each agonist.

I did **not** establish direct omeprazole engagement. The available coordinate and chemistry records show that a small-molecule inhibitor occupies a pocket next to the cysteine corresponding to human ATP4A Cys815, and that omeprazole has a sulfoxide sulfur. The bound inhibitor in the structure is not omeprazole. No omeprazole–gastric-pump complex was found, and no admissible direct inhibition experiment was analyzed. Thus the target-drug link is a chemically plausible prediction, supported by independent convergence on the same site and cells, but it remains below direct measurement and below a perturbation with a specificity control.

| Proposed link | What the analysis directly supports | Evidence strength | What is still missing |
|---|---|---|---|
| PUD/GERD → gastric pump | ATP4A/B are the gastric parietal-cell ATPase complex and are almost absent from esophageal cells in the cell-type data. This establishes a plausible terminal source of acid relevant to acid injury. | Strong for molecular identity and localization; disease causality was not tested here. | Disease cohorts with pump perturbation and acid/output outcomes, or genetic/pharmacologic perturbation controlling for inflammation and other ulcer causes. |
| Blocking pump lowers acid despite histamine, gastrin, or acetylcholine input | HRH2, CCKBR, and CHRM3 occur in the same parietal-cell class as ATP4A/B; the pump catalyzes the downstream cation transport. | Mechanistic prediction backed by direct structural and cellular measurements; not a measured causal effect in the analyzed data. | A controlled experiment recording acid output after each agonist with pump blockade and an inactive or nonbinding specificity control. |
| Omeprazole reaches ATP4A Cys815 | Omeprazole's acidic activation and the architecture of the ATPase drug pocket make this a coherent prediction. A different inhibitor contacts the homologous cysteine, and the human and structured enzymes are nearly identical. | Prediction / independent mechanistic convergence. | Direct binding or adduct measurement for omeprazole itself. |
| Omeprazole directly inhibits and suppresses acid by this mechanism | Compatible with the structure and cell localization, but not measured in this analysis. | Unestablished at the direct or causal level. | A direct assay using authentic omeprazole under an acid gradient, plus site, specificity, and function controls described below. |

## Data used and processing

I used primary sequence, structure, chemistry, bulk-expression, and single-cell-expression records obtained on 2026-12-17.

- UniProt records P20648 (ATP4A) and P51164 (ATP4B) supplied the human sequences and topological annotations. ATP4A is 1,035 residues with ten annotated transmembrane helices. ATP4B is a 291-residue single-pass subunit with a large extracellular domain. The topology is consistent with a membrane transporter and a stabilizing/organizing beta subunit.
- RCSB PDB entry 5YLV supplied coordinates for a porcine gastric pump. Its alpha chain is 98.4% identical to human ATP4A over an alignment of 987 residues: 971 identities. I constructed this alignment with BLOSUM62 and inspected residue-level correspondence rather than assuming that equal residue numbers mean identical residues. The change matters here: PDB Cys813 maps to **human Cys815**, while PDB Asp385 maps to human Asp387. The deposited alpha and beta chains make 98 residue pairs within 4.5 Å, directly demonstrating an assembled two-chain complex.
- The 5YLV coordinates contain ligand 8WX, identified by the entry title as SCH28080, together with Mg, a beryllium fluoride phospho-analog, and three Rb ions. I calculated heavy-atom distances directly from the coordinates. The phospho-analog is 1.702 Å from the catalytic Asp385 OD2 atom, and Mg is 2.492 Å from the same atom. These place the structure in a catalytic transport configuration rather than merely showing a membrane protein fold.
- The PubChem raw 2D SDF for CID 4594 confirmed the identity and representation used for omeprazole. RDKit read it as an intact parent molecule with formula C17H19N3O3S, molecular weight 345.424, one structure-defined H-bond donor, five acceptors, and TPSA 77.10 Å². Its single sulfur is bonded by a double bond to oxygen and single bonds to two carbons: it is the sulfoxide shown in the record. These descriptors characterize the supplied molecule; they do not measure acid activation or binding.
- GTEx v8 median gene-expression records supplied 54 human tissues per gene. The HPA single-cell table supplied population-level normalized nCPM measurements, eight cell types per row across 155 cell types. These are processed expression measurements rather than fresh counts, so I use them for localization and co-expression, not as evidence of a drug effect.
- I downloaded GEO series GSE3240 (human GERD corpus mucosa before and during esomeprazole) and GSE1808 (rat gastric mucosa after omeprazole) to look for a disease or treatment effect. GSE3240's platform contains neither ATP4A nor ATP4B. GSE1808's platform does not provide reliable gene-symbol annotation for its cDNA reporters. I therefore excluded both from target-effect estimates rather than assign ambiguous reporters by name or homology.

The scripts and derived tables are in `/app/analysis/`. The principal outputs are `gtex_summary.txt`, `HPA_pump_rank.out`, `HPA_selected_celltypes.out`, `structure_summary.out`, `5YLV_contact_table.tsv`, `5YLV_AB_contacts.out`, `drug_structure_summary.out`, and `pdbe_omeprazole_search.txt`.

## Link 1: disease / target

### The pump is the parietal-cell terminal transporter

Two independent human expression measurements converge on the same conclusion:

- In GTEx, the stomach is the highest of 54 tissues for both subunits. ATP4A has a stomach median of 1,206.25 TPM versus 9.8269 in the next tissue (adrenal gland), a 122.75-fold separation. ATP4B has 1,162.26 TPM in stomach versus 0.777575 in the next tissue (thyroid), a 1,494.7-fold separation.
- In HPA single-cell data, parietal cells rank first among 155 cell type labels for both genes: 4,347.7 nCPM for ATP4A and 7,217.3 for ATP4B. The next highest values are gastric chief cells, 125.0 and 144.0 nCPM. As an off-target epithelial control, esophageal apical cells have 0.3 and 0.0 nCPM; esophageal basal cells have 0.0 for both.

The coordinate data provide the functional half of this link. The deposited alpha and beta chains are in physical contact, the wild-type pump is captured with the phosphate-like BeF group at the conserved catalytic aspartate, and Mg and three Rb ions occupy the catalytic and cation-binding regions. This directly measures the machinery for phosphate transfer and coupled cation binding. Together with ATP4A/B's parietal-cell localization and the absence of comparable esophageal expression, it supports the mechanistic statement that a signal reaching the parietal cell ultimately has to drive this H+/K+-transporting ATPase to move protons into the lumen.

The same HPA parietal-cell measurement contains the three incoming receptor transcripts: HRH2 = 164.6 nCPM, CCKBR = 85.0 nCPM, and CHRM3 = 289.4 nCPM. This is co-expression in one annotated cell population, not proof of receptor protein signaling or occupancy. It supports convergence: histamine, gastrin, and acetylcholine can initiate their own signals in parietal cells, while the pump supplies a shared downstream transport step. Their upstream signals need not be identical for a complete pump block to remove that terminal step.

### Strength and limit of the disease claim

This is strong **independent convergence plus direct molecular measurement** for the identity and localization of the acid-secreting machine. The cellular location also provides a coherent explanation for why injury occurs in an acid-exposed stomach or esophagus even though the esophageal epithelium itself has essentially no ATP4A/B signal.

The conclusion that blockade lowers acid after histamine, gastrin, or acetylcholine remains a **prediction** from pathway topology. The structures and cell-type records do not contain an actual blockade experiment. That experiment needs acid output measured after each stimulus, with vehicle, a pump-binding dose, and a control that fails to bind or inhibit. To connect the effect specifically to peptic ulcer disease or GERD, it would further need lesion or mucosal outcomes under that same controlled perturbation, because inflammation, H. pylori, NSAIDs, and barrier defects can affect disease independently of parietal-cell gene expression.

## Link 2: target / drug

### Evidence favoring engagement

The structural and chemical records give a specific hypothesis:

1. In 5YLV, ligand 8WX lies in the transmembrane drug pocket. It is within 5.5 Å of 23 protein residues. Its closest approach to the reactive cysteine is 3.416 Å from the ligand C8 atom to PDB Cys813 SG. Alignment maps that cysteine to human ATP4A Cys815.
2. Human Cys815 lies in the ATP4A transmembrane region annotated as residues 814–834. This positions the candidate nucleophile in the membrane transport domain, where the parietal cell can create an acidic luminal compartment and where the bound inhibitor contacts the protein.
3. The PubChem SDF confirms that omeprazole is supplied as a sulfoxide. Under acid, this class of sulfoxide–benzimidazole structure can rearrange to a reactive sulfur electrophile capable of attacking a cysteine thiol. That reaction is the mechanistic bridge from an acid-rich luminal environment to the neighboring cysteine. The chemical reasoning is plausible; it was not simulated or measured in this analysis.
4. The high parietal-cell localization of ATP4A/B places substrate, intended compartment, and target in the relevant cells. The 98.4% sequence identity between structured porcine ATP4A and human ATP4A makes the close Cys contact relevant to the human residue while retaining the two-residue numbering correction.

These observations are **independent convergence for feasibility**. They motivate a direct target-engagement test and identify the residue and environment that test should interrogate.

### Why this does not establish direct omeprazole engagement

The ligand that contacts PDB Cys813 is SCH28080 (ligand 8WX), not omeprazole. A pocket that binds one inhibitor does not demonstrate how a different molecule binds or reacts. A PDBe text search for omeprazole returned five structures, all associated in that search with a bifunctional cytochrome P450/reductase molecule; the gastric-pump search returned a separate set with no overlap. This is a search result, not proof that no such experiment has ever existed, but it confirms that the coordinates analyzed here contain no omeprazole–pump complex.

The SDF confirms the sulfoxide but cannot determine its protonation states, conversion rate to a sulfenamide/sulfenic species, partition into the secretory membrane, or reaction with Cys815. Likewise, the Sch28080-like proximity creates a binding hypothesis rather than a measured omeprazole adduct. No docking score was promoted to binding evidence.

The direct evidence that would close this link is concrete:

- measure ATP hydrolysis and/or H+ transport in gastric vesicle or reconstituted-pump preparations across an omeprazole concentration series, under a canaliculus-like acidic lumen and a neutral comparator, with vehicle and a nonreactive analogue;
- show acid-dependent, saturable modification of ATP4A and absence of that modification when Cys815 is mutated;
- identify the modified peptide and mass shift by proteomics, ideally demonstrating the covalent link between Cys815 and an omeprazole-derived group and loss in the cysteine mutant;
- in the same system, show that pump blockade lowers acid output evoked separately by histamine, gastrin, and cholinergic stimulation, and that rescuing pump activity restores the response.

Without those measurements, omeprazole inhibition is the leading mechanistic prediction, not an independently established direct effect. Without the functional and specificity controls, acid suppression cannot be assigned causally to that engagement.

## Controls and robustness

The main controls are internal and structural:

- non-stomach tissues in GTEx and non-parietal cell types in HPA show whether the subunits are broadly expressed or concentrated;
- esophageal epithelial cells provide an anatomically relevant negative control for the claim that the pump resides in the stomach rather than in the reflux-injured esophageal lining;
- direct human-to-structure alignment prevents a two-residue species/sequence numbering error in the claimed reactive-site residue;
- direct coordinate distances identify the phospho-analog, Mg, bound cations, ligand, and Cys contact independently of database prose;
- the PDBe cross-search checks whether the claimed omeprazole–pump structure actually exists in the analyzed coordinate set;
- assay summaries whose records declared ChEMBL or IUPHAR provenance were rejected after provenance checking and were not used for an activity estimate.

The analysis is intentionally descriptive. The expression values are processed public measurements, and no multiplicity-adjusted inference test was used to turn tissue localization into a disease association. The structure is from one porcine entry, although its 98.4% alpha-chain identity and the explicit residue mapping make human transfer for the site plausible. A single structure also cannot capture the full conformational cycle.

## Conclusion

The disease-target side is well supported at the level of **direct molecular structure plus independent human tissue and cell-type measurements**: ATP4A/B is the gastric parietal-cell ATP-driven H+/K+ pump, and the three named signaling receptors converge on the same parietal-cell population. Lowering luminal acid by complete blockade is a strong consequence of blocking the terminal transporter, but the controlled acute acid-output experiment and the PUD/GERD outcome experiment were not present in the analyzed data.

The target-drug side reaches **mechanistic prediction and independent convergence on a specific cysteine-containing pocket**. It does not reach direct measurement. The missing observations are an omeprazole-specific inhibition curve under controlled pH, an acid-dependent Cys815 adduct with mutant and mass-spectrometry specificity controls, and matched functional rescue. Until those are measured, “omeprazole directly inhibits this pump and thereby explains acid suppression” should remain a well-supported hypothesis rather than a result established by this reconstruction.
