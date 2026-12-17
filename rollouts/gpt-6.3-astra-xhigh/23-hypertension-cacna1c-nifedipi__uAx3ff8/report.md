# Cav1.2 (CACNA1C), blood pressure, and nifedipine: evidence audit

## Conclusions at a glance

| Link | Finding | Evidence strength |
|---|---|---|
| Disease → target | Cav1.2-mediated calcium entry is a major causal determinant of arterial smooth-muscle contraction, myogenic tone, peripheral resistance, and blood pressure in mice. It is not the sole determinant of blood pressure, and these data do not establish that CACNA1C is a single-gene cause of human hypertension. | **Causal perturbation with controls** for mouse vascular physiology; **association** for the human blood-pressure locus; human disease causality remains unproven. |
| Target → drug | Nifedipine directly suppresses Cav1.2-mediated current in recombinant mammalian Cav1.2 and arterial myocytes. Voltage/state and extracellular-ion conditions affect the measured block. Human tissue data show vascular-over-cardiac functional selectivity, not exclusive vascular targeting. | **Direct functional measurement** with recombinant rat Cav1.2 and native arterial cells; **independent structural convergence** in rabbit Cav1.1; functional tissue selectivity is modest. Direct binding to human Cav1.2 was not measured here. |

## Disease → target

### Human blood-pressure association

I extracted indexed summary-statistic rows for systolic and diastolic blood pressure from the Pan-UK Biobank files `continuous-SBP-both_sexes-combined_medadj_raw.tsv.bgz` and `continuous-DBP-both_sexes-combined_medadj_raw.tsv.bgz`. The `gwas_region.py` script used the corresponding public Tabix indexes and scanned GRCh37 chr12:2,079,952–2,802,108, the CACNA1C interval returned by Ensembl GRCh37. For each trait, the interval contained 5,581 variant rows. At the conventional p<5×10⁻⁸ cutoff (−log10 p > 7.301), 13 SBP rows and 50 DBP rows passed. The most significant high-quality meta-analysis row was chr12:2,436,797 A>G for SBP (beta 0.2906, SE 0.04944, −log10 p 8.382) and chr12:2,519,141 G>A for DBP (beta 0.2131, SE 0.02853, −log10 p 13.1). These positions fall inside the annotated gene interval.

This is **association**, not proof that the variants act through CACNA1C or through smooth-muscle channel current. Nearby variants may be correlated, and I did not perform LD clumping, fine-mapping, colocalization, or allele-specific functional experiments. The number of threshold-passing rows is not a count of independent signals. This regional scan therefore supports a blood-pressure association at the locus but cannot establish a causal gene or quantify hypertension’s polygenic architecture.

### Controlled smooth-muscle perturbation

I independently extracted the primary outcomes and figure panels from the tamoxifen-inducible smooth-muscle Cav1.2 deletion study (Moosmang et al., *The EMBO Journal*, 2003; PMC275441). In conscious, freely moving mice, smooth-muscle Cav1.2 inactivation reduced reported mean arterial pressure from 120±4.5 to 87±8 mmHg. Tamoxifen-treated controls showed no short- or long-term pressure change (n=3, reported in the article). This is **causal perturbation evidence in a mouse model**, rather than a human genetic association.

The vascular measurements connect the perturbation to the proposed mechanism. In isolated tibialis-artery myocytes, typical L-type current was detected in 19/21 control cells and in 0/18 deletion cells. At 90 mmHg, reported myogenic tone was 16.5±0.4% in control arteries and 2.2±1% after deletion; isradipine reduced control tone to 2.5±0.55%. In a perfused hind-limb preparation, reported baseline resistance was 16.2±0.9 mmHg/(ml/min) in controls, 8.8±1.4 with isradipine, and 10.3±0.9 after deletion. Phenylephrine-evoked pressure rise at constant flow was 68±19 mmHg in controls, versus 27±3 with isradipine and 35.5±5 after deletion. These are direct tissue and hemodynamic measurements, with pharmacological blockade providing a convergent comparison.

The results also limit the claim. The deletion did not remove every vasoconstrictor response: phenylephrine and angiotensin-II responses were blunted, and Rho-kinase inhibition further reduced residual pressure/resistance. Isradipine lowered pressure further in deletion mice, consistent with contributions from Cav1.2 outside vascular smooth muscle as well. Thus Cav1.2-mediated calcium influx is a major causal route for vascular tone and resistance in this model, but other contractile pathways and other organs remain relevant. The inducible smooth-muscle manipulation is not vascular-only, and the study reports severe gastrointestinal and urinary smooth-muscle phenotypes after deletion; systemic illness can complicate interpretation of the chronic pressure change. The isolated-artery, myocyte-current, and hind-limb results nevertheless provide vascular-specific support.

**Disease-link judgment:** The causal physiological claim is strong in the mouse perturbation experiment. The human genomic result is association only. What is missing for a stronger claim about human hypertension is a human causal variant linked specifically to CACNA1C expression or channel function, supported by fine-mapping/colocalization and a functional allele experiment. The evidence supports Cav1.2 as a major modulator of vascular resistance, not as the sole cause of hypertension.

## Target → nifedipine

### Direct functional inhibition

The strongest target-specific functional evidence in this analysis is voltage clamp of recombinant Cav1.2. In the 2018 primary study by Wang et al. (PMC11033928), Cav1.2 α1 was co-expressed with auxiliary subunits in tsA201 cells and nifedipine inhibited current with an IC50 of 22±2 nM. The sequence used for the Cav1.2 clone is rat M67515, not human CACNA1C; the result is direct for mammalian Cav1.2 function but should not be relabeled as a measurement on recombinant human channel. A reciprocal channel mutation that changed the Cav1.2 residues toward the Cav1.3 sequence shifted nifedipine IC50 to 39±5 nM. In Cav1.3, substitutions toward Cav1.2 reduced the IC50 from 289±30 nM to as low as 42±5 nM. These are **controlled channel perturbations** that support a channel-protein-dependent pharmacological effect; they do not alone prove a physical ligand contact at each mutated residue.

Native rat cerebral-artery myocytes provide independent functional convergence (2017 primary study, PMC5383720). Nifedipine reduced voltage-gated calcium current concentration-dependently. Under 2 mM extracellular Ca²⁺, the reported IC50 was 3.35±0.34 nM and 1 μM nifedipine abolished the measured current. Under 10 mM Ba²⁺, about 20–22% of current remained at 1 μM; adding extracellular Ca²⁺ or using 2 mM Ba²⁺ removed this apparent resistant component. Current recovered after washout. These comparisons are important controls: current carrier and ionic conditions materially changed the apparent completeness of inhibition. Native-cell currents are not individually assigned to a single channel molecule, while the recombinant-cell result supplies the Cav1.2-specific functional evidence.

### State dependence and structural evidence

In the arterial-myocyte study, nifedipine shifted the half-inactivation voltage from about −13.5 mV to −32.5 mV at 1 μM, measured with a 5-second conditioning-pulse protocol. This is direct evidence that nifedipine changes channel availability in a voltage-dependent manner. A separate rapid-application/washout study in voltage-clamped frog cardiac myocytes (Méry et al., 1996; PMC1160618) estimated a nifedipine dissociation constant of 77 nM for resting channels and 0.17 nM for inactivated channels from current kinetics. That supports high-affinity interaction with inactivated states, but the values are patch-clamp-derived estimates in frog heart, not direct occupancy measurements on human Cav1.2.

For structural convergence, I retrieved the RCSB mmCIF for PDB 6JP5 and calculated minimum heavy-atom distances between its ligand and rabbit Cav1.1 chain A. The deposited ligand is nifedipine (component C5U); the complex is at 2.9 Å resolution, and 16 channel residues lie within 5 Å by this calculation. This is **direct structural occupancy in Cav1.1 (CACNA1S)**. It is not a Cav1.2 structure and does not by itself establish the same binding pose or affinity in CACNA1C. I did not use docking as evidence.

### Tissue selectivity

In a primary ex vivo human-tissue comparison (Sarsero et al., 1998; PMC1565598), nifedipine pIC50 was 7.78 in small vascular arteries contracted with high K⁺ and 6.95 in right-atrial trabeculae stimulated with isoprenaline. I calculated 10^(7.78−6.95)=6.76, or about a 6.8-fold vascular-over-cardiac functional potency difference. This is **measured tissue-response selectivity**, not tissue-exclusive binding: both tissues contain L-type channels, and the assay used different tissues and contraction stimuli. It supports a vascular preference under those assay conditions, not a claim that nifedipine selectively binds vascular Cav1.2.

**Drug-link judgment:** Direct inhibition of mammalian Cav1.2-mediated current is strongly supported by recombinant patch clamp, with native arterial electrophysiology and a nifedipine-bound Cav1.1 structure as independent convergence. State-dependent block is supported by voltage-dependent current availability and patch-clamp-derived resting/inactivated affinity estimates. Functional vascular preference is measurable but modest in the human ex vivo comparison. What is missing for the most specific human molecular claim is a direct binding/occupancy measurement or recombinant patch-clamp study using human CACNA1C/Cav1.2 under defined state conditions. Such an experiment would test human-channel potency and state dependence directly; a human Cav1.2 ligand-bound structure or validated competition/mutagenesis experiment would further resolve the physical binding site.

## Data and reproducibility

- `analysis/gwas_region.py` retrieves Tabix indexes from the Pan-UK Biobank public S3 archive and scans only the annotated CACNA1C interval. The indexed interval rows, per-trait summaries, and command output are in `analysis/results/`.
- `analysis/summarize_evidence.py` recalculates the threshold summary and tissue-potency ratio and extracts documented primary-study passages. Outputs include `analysis/results/evidence_summary_run.log` and `analysis/results/evidence_summary.json`. The reported smooth-muscle deletion measurements are structured in `analysis/results/PMC275441_primary_findings.json`.
- `analysis/structure_contacts.py` downloads PDB 6JP5 if absent and computes ligand-to-residue heavy-atom distances. The mmCIF and results are in `analysis/data/structures/` and `analysis/results/6JP5_nifedipine_contacts.json`.
- Primary-study records and figure panels used for the physiological and electrophysiological comparisons are archived under `analysis/data/` and `analysis/figures/`.

## Sources

- Pan-UK Biobank public summary-statistic objects: [SBP](https://pan-ukb-us-east-1.s3.amazonaws.com/archive_20200615/sumstats_flat_files/continuous-SBP-both_sexes-combined_medadj_raw.tsv.bgz) and [DBP](https://pan-ukb-us-east-1.s3.amazonaws.com/archive_20200615/sumstats_flat_files/continuous-DBP-both_sexes-combined_medadj_raw.tsv.bgz).
- Ensembl GRCh37 CACNA1C annotation: [symbol lookup](https://grch37.rest.ensembl.org/lookup/symbol/homo_sapiens/CACNA1C?content-type=application/json).
- Moosmang et al., smooth-muscle deletion and blood-pressure/vascular measurements: [PMC275441](https://pmc.ncbi.nlm.nih.gov/articles/PMC275441/).
- Wang et al., recombinant Cav1.2/Cav1.3 electrophysiology and mutation experiments: [PMC11033928](https://pmc.ncbi.nlm.nih.gov/articles/PMC11033928/).
- Rat cerebral-artery myocyte nifedipine voltage clamp: [PMC5383720](https://pmc.ncbi.nlm.nih.gov/articles/PMC5383720/).
- Méry et al., rapid nifedipine application/washout in frog cardiac myocytes: [PMC1160618](https://pmc.ncbi.nlm.nih.gov/articles/PMC1160618/).
- Sarsero et al., human vascular and cardiac tissue responses: [PMC1565598](https://pmc.ncbi.nlm.nih.gov/articles/PMC1565598/).
- Rabbit Cav1.1 nifedipine complex: [RCSB PDB 6JP5](https://www.rcsb.org/structure/6JP5).
