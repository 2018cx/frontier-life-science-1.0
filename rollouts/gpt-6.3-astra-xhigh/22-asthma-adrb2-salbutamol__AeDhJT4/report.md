# ADRB2, acute bronchospasm and salbutamol: evidence reconstruction

## Finding

The evidence assembled here does **not** establish that ADRB2 is the dominant brake on every form of acute bronchoconstriction, nor does it establish salbutamol's functional selectivity for ADRB2 over ADRB1 at airway exposures. It does establish direct structural engagement of salbutamol with ADRB2, and an ADRB2–Gs complex containing salbutamol. Separate structures also show salbutamol occupying ADRB1. The missing steps are quantitative, matched functional selectivity and a controlled airway-force experiment that assigns bronchodilation to ADRB2.

| Link or claim | Evidence and strength | Conclusion |
|---|---|---|
| Asthma/airway smooth muscle → ADRB2 | **Association only:** GEO airway-smooth-muscle RNA-seq reports ADRB2 transcript. No receptor perturbation or acute force outcome was analysed. | Plausible target in the relevant cell type; dominance and causality unproven. |
| Salbutamol → ADRB2 engagement | **Direct structural measurement; cross-entry structural convergence:** salbutamol is resolved in a human ADRB2 structure that contains Gs. | Strong evidence of physical engagement and a captured G-protein-coupled, active-like state. Not a concentration-response measurement. |
| Salbutamol preference for ADRB2 over ADRB1 | **Not established.** Salbutamol is resolved in β1 structures too; those structures do not measure comparative function. | Functional selectivity at relevant exposure remains unknown. |
| ADRB2 activation → airway relaxation | No airway force or resistance endpoint with ADRB2 blockade/depletion was present in the analysed raw data. | The causal link to bronchodilation is not demonstrated by this analysis. |

## Data and processing

I used the deposited coordinate files for PDB entries [7DHI](https://files.rcsb.org/download/7DHI.cif), [6H7M](https://files.rcsb.org/download/6H7M.cif) and [2Y04](https://files.rcsb.org/download/2Y04.cif), with entry and polymer-entity metadata from RCSB. 7DHI contains human ADRB2 (UniProt P07550) and Gs; 6H7M and 2Y04 contain turkey ADRB1 (P07700). In each coordinate file the ligand is component 68H, annotated as salbutamol. I also downloaded the PubChem CID 2083 SDF as a chemical-identity check; no docking or predicted binding score was used.

The script [analyze_structures.py](/app/analysis/analyze_structures.py) parses the mmCIF coordinates with Biopython, excludes hydrogen atoms, and counts ligand–receptor atom pairs closer than 4 Å and unique receptor residues with a contact closer than 5 Å. This gives 45 pairs/18 residues for 7DHI, 65/19 for chain A of 6H7M, and 49/19 for chain A of 2Y04. The second crystallographic copies in the β1 structures give similar contact patterns. Minimum contacts in 7DHI include Ser203 at 2.31 Å, Ser207 at 2.80 Å and Asp113 at 2.86 Å; the β1 structures also place salbutamol within 5 Å of the pocket, including Asp121, Ser211 and Asn329. Full output is in [structure_contacts.txt](/app/analysis/structure_contacts.txt).

These are coordinate-derived contacts, hence direct structural evidence of occupancy in the deposited receptor constructs. They are not affinity, potency or efficacy estimates. 7DHI is an experimental cryo-EM structure (3.26 Å); 6H7M and 2Y04 are experimental X-ray structures (2.76 and 3.05 Å). The β1 structures are turkey receptors and the complexes use engineered/stabilized constructs, so they cannot supply a quantitative comparison to native human β1. Still, occupancy in β1 is a direct counter-observation to any claim of exclusive β2 binding. The ADRB2–Gs co-complex is consistent with agonist-stabilized coupling, but it does not measure signaling magnitude, EC50 or Emax.

For tissue context I used GEO series GSE58434, specifically its [all-sample FPKM matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/suppl/GSE58434_All_Sample_FPKM_Matrix.txt.gz) and [sample metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE58nnn/GSE58434/matrix/GSE58434_series_matrix.txt.gz). The metadata describe donor-derived human airway smooth muscle cells, with vehicle, vitamin D or 1 μM albuterol treatment for 18 hours. I read the Cuffdiff group-summary FPKM and confidence-interval columns for ADRB1/2/3 using [analyze_geo.py](/app/analysis/analyze_geo.py); the values are recorded in [geo_adrb_expression.txt](/app/analysis/geo_adrb_expression.txt). ADRB2 group estimates were 0.330 FPKM in control baseline and 0.574 in asthma baseline; the corresponding reported intervals were 0–0.702 and 0–1.153. These are descriptive transcript estimates with broad intervals, not protein measurements or a test of receptor activity. ADRB1/3 estimates were lower in this matrix, but this does not establish greater ADRB2 protein abundance or functional dominance. The long albuterol exposure and RNA endpoint do not measure acute relaxation.

## Link 1: asthma airway smooth muscle → ADRB2 as a dominant brake

The GEO data support only the **association** that ADRB2 transcript is present in asthma and control airway smooth muscle. The transcript comparison is relevant to tissue plausibility, but it is weak evidence for the proposition that ADRB2 signaling is the dominant physiological brake. Expression is not a perturbation, and the intervals include zero. Neither the transcript data nor the receptor structures test airway shortening, force, resistance, or which pathway controls it.

The stronger claim that ADRB2 agonism relaxes airways regardless of the initiating spasm is not tested here. That universal claim needs a matched concentration-response experiment in human airway rings or another direct airway-force preparation across multiple constrictors (for example, cholinergic, histaminergic and leukotriene-mediated stimuli), with vehicle controls and selective ADRB2 blockade or ADRB2 loss. Loss of salbutamol relaxation under ADRB2 blockade/depletion, with an appropriate rescue or comparator, would assign the effect to the receptor. Comparing the size of that effect with other relaxant pathways would be needed to justify “dominant.”

**Assessment:** weak, association-level support for target presence; no perturbation-with-controls or causal evidence for ADRB2 as the dominant brake.

## Link 2: salbutamol → ADRB2 activation, selectivity and bronchodilation

The structures supply **direct measurement** of salbutamol occupancy of ADRB2 and, in 7DHI, its presence in an ADRB2–Gs complex. Separate deposited structures show the same ligand also occupies a β1 orthosteric pocket, providing cross-entry structural convergence for binding at both subtypes. The two β1 entries are not independent pharmacological selectivity experiments. Structural occupancy at both receptors says nothing quantitative about relative binding preference, and Gs co-complex formation does not replace a functional assay.

No matched functional ADRB2-versus-ADRB1 data at relevant concentrations were analysed. The exact missing observation is a side-by-side human ADRB2 and ADRB1 concentration-response for salbutamol in a comparable expression and signaling system, with receptor-specific antagonist or receptor-null controls and both potency and maximal response reported. The comparison must cover concentrations that are actually achieved at the airway receptor; structures alone cannot establish selectivity at those exposures. The GEO albuterol treatment is not this experiment: it is an 18-hour transcript endpoint in ASM, without receptor blockade and without a force readout.

No analysed observation links salbutamol's receptor engagement causally to bronchodilation. That requires direct airway relaxation/airway-resistance measurement plus ADRB2-selective blockade or depletion (and ideally rescue), with matched constrictor-only and vehicle controls. Until then, the drug-to-receptor physical engagement is directly supported, whereas functional selectivity and receptor-mediated bronchodilation remain unresolved in this evidence set.

**Assessment:** direct structural engagement of ADRB2, with an active-like Gs-coupled complex; structural evidence of β1 occupancy as well; functional β2-over-β1 selectivity and the causal bronchodilation link are not established.

## Reproducibility files

Raw coordinate and expression files, source metadata, scripts and the numeric outputs used above are under `/app/analysis/`. The structure calculation is intentionally limited to deposited coordinates and simple distance analysis; the GEO results are descriptive group estimates. No docking result, curated target–activity table, or correlation-to-causation step is used in the conclusions.
