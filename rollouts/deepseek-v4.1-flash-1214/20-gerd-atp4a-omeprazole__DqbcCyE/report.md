# Gastric H+/K+-ATPase, acid disease, and omeprazole

## Outcome

The raw structures establish the molecular identity and mechanism of the gastric pump more strongly than this evidence set establishes its role in peptic ulcer disease or GERD. Structures of the pig gastric H+/K+-ATPase place a potassium ion in a membrane cavity coordinated by acidic residues (**Glu795 and Glu820**) and place two deposited inhibitor complexes in that cavity. Human ATP4A and ATP4B align to the structured alpha and beta chains at **98.1%** and **85.2%** identity, respectively. This is direct structural measurement of an ion-transporting ATPase. It also shows a chemically accessible cysteine, but it is not a causal test of acid output in an intact stomach.

The omeprazole link is weaker. I found no omeprazole-bound ATP4A/ATP4B structure. The 13 directly relevant omeprazole–pump assay descriptions returned by PubChem are imported from ChEMBL (12) or IUPHAR-DB (one), rather than being original experimental deposits available for reanalysis. I treated these secondary aggregators as excluded and did not use their activity values. The permitted structural evidence therefore supports a **prediction** that a protonated, activated omeprazole species could reach the pump cavity. It does not measure omeprazole binding, covalent modification, or inhibition of the pump. Consequently, direct target engagement and the claim that acid suppression is explained by direct pump inhibition remain unestablished here.

The disease–target claim also needs a stricter division. The evidence directly measures a gastric potassium/proton pump and its inhibitor-binding cavity. The pivotal physiological experiment—removing that pump while separately stimulating histamine, gastrin, and cholinergic signaling and measuring the same acid output—was absent from the permitted records I could obtain. Thus, “the terminal step shared by all three secretagogues” remains a prediction from pump identity, rather than a causal result rebuilt here.

## Data and reproducible processing

I downloaded and analyzed:

- NCBI RefSeq proteins **NP_000695.2** (human ATP4A) and **NP_000696.1** (human ATP4B).
- NCBI MMDB's raw PDB-format copies of **5YLU** (2.80 Å, vonoprazan-bound pig pump), **5YLV** (2.80 Å, SCH28080-bound pig pump), and **6JXH** (2.50 Å, potassium-bound Tyr799Trp mutant pump).
- PubChem 2D SDF records for omeprazole (CID **4594**), vonoprazan (CID **15981397**), and SCH28080 (CID **108137**).
- NCBI structure search results and PubChem assay-provenance metadata used to test whether direct evidence was absent from the allowed sources.
- ClinVar records intersecting ATP4A or ATP4B with GERD or peptic ulcer search terms.

The scripts and machine-readable outputs are under `/app/analysis/`. The main computations were:

1. `structure_analysis.py` parsed coordinates, calculated ligand-to-residue distances, and found cysteine sulfur-to-ligand distances and potassium contacts.
2. `sequence_mapping.py` and `residue_mapping.py` aligned structure chains to human RefSeq proteins and mapped structure residue numbers onto human ATP4A.
3. `structure_search.py` searched all indexed NCBI structure records for omeprazole, ATP4A, gastric proton pump, and H+,K+-ATPase terms.
4. `chemistry_analysis.py` loaded the three PubChem SDFs with RDKit, calculated 2D descriptors, and compared 2048-bit radius-2 Morgan fingerprints by Tanimoto similarity.
5. PubChem PUG-REST returned 31 assays indexed to ATP4A. I resolved the source database for each assay before considering its contents. For the 13 assay descriptions in omeprazole's PubChem summary that directly named H+/K+-ATPase, proton-pump activity, or ATP4A, `omeprazole_assay_provenance.py` resolved 12 records to ChEMBL and one to IUPHAR-DB. These provenance checks are in `atp4a_pubchem_sources.json` and `omeprazole_direct_assay_sources.json`.
6. `clinvar_disease_query.py` filtered ClinVar at the gene level for GERD and peptic ulcer terms.

The structure search used a positive and negative condition. The pump searches returned 24 records, including independently deposited complexes with vonoprazan and SCH28080. The omeprazole search returned five records, all cytochrome P450 or monooxygenase structures; there was no intersection with the pump records. Thus, the empty omeprazole–pump intersection is not caused by an empty structure search. It specifically identifies a missing direct structural observation.

The PubChem assay provenance check was another negative control. Of the 31 ATP4A-indexed assays, the 16 H+/K+-ATPase assay descriptions supplied by ChEMBL and the two supplied by BindingDB were excluded. The remaining assays were unrelated RNAi screens. Of the 13 assay descriptions specifically encountered in omeprazole's summary and naming the pump, 12 were ChEMBL imports and one was an IUPHAR-DB record. I did not use the excluded IC50 or functional-response values.

## Disease target: gastric H+/K+-ATPase

### What the direct measurements show

The potassium-bound **6JXH** structure provides coordinate-level evidence for an ion-binding site in the transmembrane alpha chain. One potassium ion lies **2.77 Å** from a Glu795 side-chain oxygen and **3.16–3.90 Å** from the Glu820 carboxylate, with additional contacts to nearby backbone carbonyls. The same structure contains MgF4, a transition-state analog at the catalytic site. These observations establish a membrane domain for potassium binding coupled to an alpha-chain ATPase domain.

The two inhibitor structures provide a positive control for ligand occupancy in the pump:

- In **5YLU**, vonoprazan contacts Glu795 and lies close to Cys813. The closest ligand heavy atom is **3.31 Å** from the Cys813 Cβ atom, and the ligand-to-side-chain SG distance is **3.39 Å**.
- In **5YLV**, SCH28080 similarly contacts Glu795 and Tyr799. Its closest atom is **3.42 Å** from the Cys813 SG atom.

The shared Glu-795 region in the potassium and inhibitor structures supports a potassium-accessible cavity that can accept pump blockers. The cysteine proximity matters for covalent-drug hypotheses, but neither structure contains omeprazole. A nearby cysteine in structures of other compounds cannot be treated as proof that omeprazole reacts with it.

Residue mapping matters because the commonly used structure numbering differs from human ATP4A. Alignment of modeled chain A placed structure Cys813 at **human Cys815**, Cys822 at human Cys824, and Cys892 at human Cys894. The human and pig full-length alpha structure sequences align at 98.1% identity and the beta sequences at 85.2%. This makes cross-species structural transfer plausible, although it does not replace a human-cell functional experiment.

### Inference and boundary of the evidence

These data support the molecular classification as the gastric **potassium-transporting ATPase alpha/beta complex**. They do not themselves show that this transporter is the final shared step downstream of histamine, gastrin, and acetylcholine in intact gastric glands. Pump removal and secretagogue stimulation are separate manipulations; both are needed to test additivity or convergence.

The needed causal experiment is straightforward: in controlled parietal-cell, gland, or organoid preparations, measure acid flux after each secretagogue in ATP4A-sufficient and ATP4A-deficient cells, with forced ATP4A rescue. To show common dependence, histamine, gastrin, and a cholinergic agonist should all lose their incremental acid response when ATP4A is absent or blocked, and each should recover with catalytically competent ATP4A. A catalytically inactive ATP4A rescue would separate restoration of a cell marker from restoration of transport. A matched ATP4B perturbation or cell-viability control would separate pump loss from loss of the parietal-cell population. No permitted raw record retrieved here contained that complete perturbation and functional readout.

ClinVar does not supply the missing disease-level causal evidence either. Gene-level queries for ATP4A or ATP4B intersected with “gastroesophageal reflux,” “GERD,” or “peptic ulcer” returned **zero records for each of the six gene–disease intersections**. This is weak negative evidence because ClinVar records rare variation and depends on disease-term indexing; it is not a genetic test of association or effect size. Common-variant GWAS association or eQTL colocalization, followed by a directionally consistent perturbation, would be needed to claim causal disease risk. Such a disease-risk result would still not be required to show that the pump controls acid output.

Evidence **against** a direct disease-causal interpretation is the same limitation in another form: a terminal acid transporter can be a useful pharmacodynamic target without being an etiologic gene for reflux disease. The structures show neither tissue-specific regulation nor disease outcomes. The ClinVar empty intersections do not prove absence of disease relevance, because reflux and peptic ulcer have heterogeneous, largely polygenic or environmental causes.

### Strength for this link

- **Molecular disease target:** direct structural measurement for the pump identity and ion/inhibitor site.
- **Terminal shared step in three secretory pathways:** prediction supported by the pump architecture; no complete causal perturbation with functional acid measurement in the retrieved evidence.
- **Causal risk factor for GERD or peptic ulcer:** weak and not established. No permitted genetic association signal, colocalization, or perturbation-to-disease result was available.

## Target drug: omeprazole engagement

### What the allowed data measure

The PubChem structure identifies omeprazole as **C17H19N3O3S**, with molecular weight **345.42**, one donor, five acceptors, three rings, and two uncharged aromatic nitrogens in the neutral SDF. It is a different molecule from both pump inhibitors with deposited pump structures. The radius-2 Morgan Tanimoto similarities are **0.138 to vonoprazan** and **0.165 to SCH28080**.

A 2D fingerprint alone does not predict binding free energy and is not evidence that omeprazole fails to bind. Its useful role here is narrower: the low similarity rules out transferring a binding claim merely because all three are nitrogen-rich, ring-containing drugs. Vonoprazan and SCH28080 measurements establish that the depicted pump cavity can be occupied. They do not identify omeprazole as the occupying molecule.

The omeprazole record is the neutral parent compound. The permitted data do not include an acid-activation rate, the concentration of an activated species at gastric vesicle pH, or a time course of pump recovery after omeprazole washout. Hence I cannot rebuild either the chemistry of activation or the physiological exposure from a source that states them as conclusions.

Bounded geometric proximity gives a reasonable **hypothesis**: omeprazole or a derivative needs access to a site near Glu795/Tyr799 and perhaps the mapped Cys815. The structures cannot distinguish noncovalent blockade from covalent reaction, because omeprazole is absent from all pump coordinates. Docking or choosing a pose within these coordinates would add only a model. It would not turn proximity into observed binding.

### Missing direct observations

To establish direct inhibition under relevant conditions, the minimum useful record would contain original dose–response measurements on gastric pump vesicles or parietal cells across a pH range that includes gastric-lumen acidity. Controls should include a structurally related non-acid-activated compound and an acid-pretreated/inactivated omeprazole condition, with pump activity reported independently of cell viability.

To establish engagement specifically, mass spectrometry or high-resolution structural density should identify the omeprazole-derived adduct and its modified residue in ATP4A. A complementary test would compare wild-type with mutation of the implicated cysteine and measure loss and restoration of the acid-conditioned inhibition. Repeated washing and recovery kinetics would distinguish persistent covalent occupancy from reversible binding. A direct ATPase assay in cells rescued with the mutant would link engagement to pump function. None of those observations was present in the permitted records obtained here.

### Strength for this link

- **Omeprazole binds or modifies ATP4A:** prediction only; not established by an allowed direct measurement.
- **Omeprazole inhibits ATPase activity at gastric pH:** not established here. All 13 directly relevant assay descriptions found in PubChem were secondary aggregator imports.
- **Omeprazole suppression of acid follows from that inhibition:** not established as a closed causal chain without a permitted perturbation plus acid-flux readout.

## Overall evidence judgment

The molecular target is well supported by coordinates: the human subunits correspond closely to a pig ion-transporting pump, its cavity contains a potassium ion, and other pump inhibitors are directly resolved in that cavity. That is strong direct measurement for the target’s identity.

The drug evidence does not reach the same standard. No omeprazole–pump structure and no permitted original omeprazole–pump activity measurement were available. Similarity to part of a pump-binding pocket is insufficient to claim engagement. The strongest defensible conclusion from these commands is therefore **direct structural support for ATP4A/ATP4B as the gastric ion pump, followed by predictions for omeprazole engagement and for acid suppression across secretagogues**. A cooperative, washout-controlled engagement experiment and a secretagogue-by-pump perturbation experiment would close those two missing causal links.
