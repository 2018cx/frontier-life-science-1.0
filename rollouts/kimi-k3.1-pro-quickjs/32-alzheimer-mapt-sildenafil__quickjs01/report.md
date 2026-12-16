# MAPT/tau–Alzheimer’s disease and sildenafil engagement

## Data actually analysed

I retrieved the human tau FASTA record `P10636` from UniProt, the complete PDB coordinate record `5O3L` from RCSB, and the PubChem 3D SDF for sildenafil (`CID 5212`). In QuickJS I parsed the FASTA and coordinate records directly, counting atoms, chains, residue positions, C-alpha positions, and heteroatom records. I also parsed the sildenafil atom table. There was no docking or use of a precomputed drug–target answer.

Attempts to obtain AD/control GEO series-matrix files returned HTTP 404 or an unsupported-format response. Consequently, **no transcriptomic differential-expression result, cohort statistic, or progression analysis is claimed**.

## 1. Disease–target: MAPT/tau and AD

### Evidence obtained

The raw `5O3L` record is titled “PAIRED HELICAL FILAMENT IN ALZHEIMER'S DISEASE BRAIN,” identifies the molecule as microtubule-associated protein tau, and identifies the organism and source organ as human brain. It is an electron-microscopy structure reported at **3.40 Å**.

My coordinate parsing found:

- **11,360** ATOM/HETATM coordinate records, all ATOM;
- **10 tau chains** (A–J);
- **73 C-alpha positions per chain**, with observed model positions **306–378**;
- the same 73-residue filament-core sequence in every chain;
- **no HETATM records**.

Thus, the raw structural record provides a molecularly resolved tau paired-helical-filament state in material annotated as AD brain. This is stronger than expression correlation: it is a **direct structural measurement of a disease-associated tau assembly**. It supports a link between MAPT/tau pathology and an AD tissue state.

### Limits and contrary possibilities

This single coordinate set contains no non-AD brain, other neurodegenerative disease, disease-stage, or longitudinal controls. It therefore cannot establish that this state is unique to AD, that its abundance differs from controls, or that tau drives progression. Neuronal injury could precede, follow, or independently accompany filament formation on the basis of these data alone.

**Strength:** direct measurement of an AD-associated tau structure; **moderate support for the tissue-state link, inconclusive for AD specificity, progression, or causality**. Independent convergence was not established.

The missing observations for a stronger disease-specific or causal claim are quantitative tau-pathology measurements in AD, non-AD neurodegeneration, and non-diseased controls with appropriate sampling and covariates, followed—if progression or causality is claimed—by longitudinal measures and controlled perturbation. The present structure alone supplies none of those comparisons.

## 2. Target–drug: sildenafil and human MAPT/tau

The separately retrieved sildenafil SDF contains **63 atoms and 66 bonds** and encodes the formula **C22H30N6O4S**, establishing which small-molecule coordinate record was inspected.

However, the tau filament PDB contains **no heterogens at all**, and a search of the complete coordinate text found neither `sildenafil` nor `VGR`. Therefore there is no modelled sildenafil–tau complex in this structure. Importantly, the structure was not presented by these data as a sildenafil challenge experiment, so the absence of a modelled ligand is **not evidence that sildenafil cannot bind tau**. Atomic coordinates also do not permit assessment of unmodelled ligand density, solution binding, or pathway modulation.

I obtained no controlled sildenafil-versus-vehicle tau phenotype data, and performed no docking. Accordingly, I do **not** promote structural plausibility to binding or infer direct engagement from downstream tau biology.

**Strength:** direct engagement is **inconclusive and unsupported by the inspected data**; this is not a demonstrated negative result. The available evidence here establishes sildenafil identity and an unliganded tau-filament model, not a physical interaction. The full disease–target–drug mechanism is therefore **not established**.

A stronger claim requires a physical measurement on purified human tau in a specified state—ideally both soluble tau and disease-relevant PHFs. Suitable observations would be a reproducible, concentration-dependent binding affinity (for example, Kd by an orthogonal solution method such as MST/SPR with aggregation and nonspecific-binding controls), together with direct confirmation such as ligand-resolved cryo-EM/NMR and competition or specificity controls. For PHFs, paired vehicle- and sildenafil-treated cryo-EM maps with defined ligand density and reproducible occupancy would be especially informative; docking scores or downstream phospho-tau changes would not suffice. Absence of such an observation should remain reported as “not established,” rather than converted into either a binding or non-binding conclusion.

## Overall conclusion

The raw structural data support the existence of an ordered tau paired-helical-filament state in AD brain, but not comparative AD specificity, progression, or causality. They provide no evidence that sildenafil directly engages tau. Indirect pathway modulation remains untested by this analysis, and the complete proposed mechanism cannot be endorsed.