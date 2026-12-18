# CFTR F312del mechanism and ivacaftor engagement

F312del changes CFTR channel gating. In single-channel records, the mutant spends less time open because the closed intervals between bursts are longer, while the open-burst duration is not clearly changed. That is a controlled functional perturbation of the channel itself. It is not, by itself, proof that this gating change causes cystic fibrosis in people.

Direct engagement of the F312del protein by ivacaftor is not established. The same single-channel preparation shows no concentration-dependent change in open probability or current amplitude from 10 nM to 10 µM VX-770. Atomic coordinates show ivacaftor packed against Phe312 in wild-type and F508del CFTR. That is a direct measurement for those constructs, not for the deletion.

## Sources and observation units

Functional numbers were recalculated from the raw cells in `jci.insight.148841.sdd1.xlsx` (JCI Insight source data). Sheet formulas, printed means, p-values, and fitted EC50 cells were not used as evidence. The script that recomputes them is `/app/analysis/recalculate.py`; numeric output is `/app/analysis/results.json`.

| Sheet | What was used | Observation unit |
| --- | --- | --- |
| Figure 2 | individual ΔIsc values | one person; each value is already the mean of 4 technical replicates |
| Figure 4 | current amplitude, open probability (Po), mean burst duration (MBD), interburst interval (IBI) | one single-channel record, WT n=8; F312del amplitude and Po n=8; MBD and IBI n=5 |
| Figure 5 | amplitude and Po of F312del across VX-770 concentrations | one record; n=8, 5, 8, 6, 3 at 0, 10 nM, 100 nM, 1 µM, 10 µM |
| Figure 6A | mature-band fraction, band C / (C+B), normalized to Na/K ATPase | one immunoblot lane; n=3 per genotype or clone |
| Figure 6B | Ct values for two CFTR primer sets and HPRT1 | 4 columns × 3 technical rows; short-circuit currents for F312del clone 2, n=4 filters |
| Figure 7 | forskolin concentration–ΔIsc means and SEM | summary of filters, n=3 (n=2 for F508C); individual filters are not in the sheet |

Sequence identity is UniProt P13569 (`/app/analysis/uniprot/P13569.fasta`). Residue 312 is phenylalanine in the canonical sequence (`SAFFFSGFF` at 308–316). UniProt annotates transmembrane helix 5 as residues 299–319, inside the first ABC transmembrane domain (residues 81–365). Coordinates are the deposited mmCIF files under `/app/analysis/pdb/`.

## Disease to target

### The variant is the named deletion, in the constructs that were measured

UniProt P13569 and the atomic models agree that position 312 is Phe. In PDB 6O2P, the only residue that differs from P13569 among ordered Cα atoms is the engineered E1371Q substitution. PDB 8EIQ is a different construct: it lacks Phe508 (auth residues jump from Ile507 to Gly509, and the entity record states an F508 deletion) and also carries E1371Q. Neither model is an F312del structure. No public coordinate set of the deletion was used here, so any statement about the mutant's three-dimensional structure would be a prediction.

### Gating is reduced; conductance and maturation are not the main measured defects

Figure 4 compares F312del-CFTR with WT-CFTR under the same single-channel protocol. Welch tests and two-sided permutation tests (20,000 shuffles) were computed from the listed records:

| Endpoint | F312del mean (SD, n) | WT mean (SD, n) | F312del/WT | Welch p | permutation p | Hedges g |
| --- | --- | --- | --- | --- | --- | --- |
| Open probability | 0.278 (0.047, 8) | 0.424 (0.055, 8) | 0.657 | 6.5×10⁻⁵ | 0.00035 | −2.67 |
| Interburst interval | 278 (88, 5) | 162 (61, 8) | 1.71 | 0.040 | 0.018 | +1.49 |
| Mean burst duration | 138 (13, 5) | 128 (19, 8) | 1.08 | 0.27 | 0.31 | +0.56 |
| Current amplitude | −0.711 (0.037, 8) | −0.775 (0.038, 8) | 0.918 | 0.0042 | 0.0057 | +1.61 |

Po falls by about one third (difference −0.146, 95% CI −0.201 to −0.090). The closed time between bursts is longer, and the burst length is not detectably different. Mean MBD/(MBD+IBI) moves in the same direction (0.33 for F312del versus 0.44 for WT), but it does not equal the reported Po, so burst parameters and Po are related measurements rather than a closed arithmetic identity. Amplitude is only about 8% smaller. That difference is statistically detectable in these eight-versus-eight records, but it is a minor conductance change next to the gating change.

Maturation does not show an F508del-like processing failure. In transient HEK293 cells the mature fraction is 0.905 (SD 0.028, n=3) for F312del, 0.959 (SD 0.111, n=3) for WT, and 0 for F508del (n=3). One-way ANOVA on those nine lanes gives F(2,6)=199, p=3.3×10⁻⁶, driven by F508del. F312del versus WT is not distinguishable (Welch p=0.49). In stable CF bronchial epithelial clones the fractions are 0.867 for WT, 0.750 for F312del clone 1, and 0.763 for clone 2 (n=3 lanes each). Clone 1 versus WT reaches Welch p=0.026; clone 2 does not (p=0.20). With three lanes, this is a small and inconsistent reduction, not loss of band C.

Forskolin-stimulated short-circuit current in the same CF bronchial epithelial background still responds, but the ceiling is lower than WT. Figure 7 stores means and SEM, not the individual filters, so the fit below treats each published mean as one point and cannot recover between-filter variance. A four-parameter logistic refit, weighted by the reported SEM, gives:

| Construct | ΔIsc at 10 µM forskolin | fraction of WT at 10 µM | fitted top, fraction of WT | fitted EC50 (µM) |
| --- | --- | --- | --- | --- |
| WT | 156.5 | 1 | 1 | 0.26 |
| F508C | 146.2 | 0.93 | 0.90 | 0.38 |
| F312del clone 2 | 108.7 | 0.69 | 0.69 | 0.48 |
| F312del clone 1 | 67.7 | 0.43 | 0.42 | 0.38 |
| G551D clone 5 | 11.5 | 0.074 | 0.10 | 3.14 |
| G551D clone 4 | 8.4 | 0.054 | 0.06 | 1.75 |

R² of each refit is 0.991–1.000. F312del therefore retains a cAMP-activated chloride current with a forskolin EC50 within twofold of WT, and a maximal current roughly half of WT, varying by clone. G551D in the same assay is an order of magnitude smaller, which is the useful gating-defective comparator present in this sheet. The two F312del clones are not interchangeable: clone 1 reaches 43% of the WT 10 µM current and clone 2 reaches 69%.

The sheet also lists raw Ct values for clone 2. Relative to HPRT1, 2^(−ΔCt) averaged within each of the four columns is 0.79, 0.80, 0.55, and 0.72 (mean 0.71, SD 0.12). The cell labeled 0.79 does not match that calculation, so 0.79 was not used. A separate external factor, 242.61, is cited from another study's standard curve and is not an observation in this workbook. Clone 2 forskolin current, from the four raw filters 99.1, 107.6, 96.9, and 111.7 µA/cm², averages 103.8 (SD 7.0). Those filters are a different current set from the Figure 7 dose-response means.

### What this does and does not say about disease

The channel comparison is a perturbation with controls: the same recording endpoints, WT versus the named variant, with the direction of effect concentrated in closed-time gating and reproduced as a lower forskolin current ceiling in epithelial monolayers. Processing is comparatively preserved against an F508del control that loses band C.

Two links are missing before this becomes a causal account of cystic fibrosis. First, the human rectal-biopsy ΔIsc values do not separate genotypes. F312del/F508del individuals average 8.50 µA (SD 2.11, n=3), F508del/WT average 9.03 (SD 4.31, n=3), and WT/WT average 12.87 (SD 5.22, n=12). One-way ANOVA gives F(2,15)=1.47, p=0.26. The heterozygous point estimate is about 66% of WT, but the confidence interval includes no difference. These biopsies are also compound heterozygous, so any epithelial defect cannot be assigned to F312del alone. Second, there is no measurement here of airway ion transport, mucus, or clinical outcome under a design that isolates F312del from the second allele. The disease-relevant phenotype is therefore supported at the level of a CFTR gating perturbation in heterologous and CF bronchial epithelial cells, not as a demonstrated cause of organ disease.

## Target to drug

### VX-770 does not change F312del gating in the concentration series

Figure 5 applies VX-770, which is ivacaftor, to F312del channels and records the same amplitude and Po endpoints. One-way ANOVA across control, 10 nM, 100 nM, 1 µM, and 10 µM:

- Amplitude: means −0.735, −0.724, −0.722, −0.711, −0.689; F(4,25)=0.75, p=0.56.
- Po: means 0.286, 0.267, 0.262, 0.234, 0.239; F(4,25)=0.87, p=0.50.

Po at 10 µM is 0.84 of the matched control mean, and the Welch comparison of those two groups is p=0.44. The groups are independent records with unequal n, not a paired within-patch titration, and the 10 µM group has only three records. The experiment can exclude a large, consistent potentiation of the sort a gating corrector would be expected to produce across this thousand-fold range. It cannot exclude a small effect, and it contains no WT or G551D arm inside the same VX-770 series, so drug exposure and assay sensitivity are not internally controlled on this sheet.

No binding, thermostability, photo-affinity, or mutational-cycle experiment on F312del plus ivacaftor is present in the workbook.

### Ivacaftor contacts Phe312 in other CFTR constructs

That absence is specific to the deletion. In deposited structures the drug site includes this side chain.

PDB 6O2P is an electron-microscopy model at 3.3 Å (FSC 0.143) titled as the ivacaftor–CFTR complex. The ligand residue VX7 is N-(2,4-di-tert-butyl-5-hydroxyphenyl)-4-oxo-1,4-dihydroquinoline-3-carboxamide, occupancy 1.00, 29 non-hydrogen atoms. The protein is full-length human CFTR with Phe312 present and only E1371Q as an engineered substitution. The nearest heavy-atom contact is Phe312 CE1 to VX7 N11 at 3.61 Å, with 39 Phe312–VX7 heavy-atom pairs under 4.5 Å. Other residues within 5 Å include Phe931 (3.10 Å), Phe305 (3.51 Å), Phe932 (3.62 Å), Ser308 (3.64 Å), and Ala309 (3.80 Å). Phe312 is therefore part of the contact shell, not a remote neighbor: its Cα is 5.8 Å from the nearest ligand atom. Transmembrane helix 8 residues 929–932 contribute the other side of the pocket, which matches the UniProt transmembrane spans 299–319 and 919–939.

The same pocket is occupied by a different potentiator. In PDB 6O1V (3.2 Å), GLPG1837 (residue LJP) comes within 2.87 Å of Phe312. After aligning the site on Cα atoms, the closest mapped LJP atom lies 0.22 Å from an ivacaftor atom of 6O2P, so the two potentiators occupy one site rather than two unrelated sites.

The contact survives F508 deletion. PDB 8EIQ (3.0 Å) is phosphorylated F508del CFTR bound to elexacaftor (WJX), tezacaftor (CV6), and ivacaftor (VX7). Phe312 remains 3.89 Å from VX7 (CZ to O13; 30 pairs under 4.5 Å). The same Phe312 atom is 32.4 Å from elexacaftor and 27.0 Å from tezacaftor. Lumacaftor and tezacaftor are also far from Phe312 in the corrector complexes 8EIO (26.5 Å), 7SVD (26.7 Å), and 7SV7 (26.7 Å). The potentiator site and the corrector sites are separate.

These distances are direct measurements of binding pose for WT (E1371Q) and F508del (E1371Q) CFTR. They are not a measurement of binding to F312del. At 3.0–3.3 Å, side-chain rotamers are not known with bond-level precision; the claim that survives that uncertainty is contact within about 4 Å, not a named hydrogen bond. Removing Phe312 could preserve, weaken, or destroy binding. The structures do not choose among those possibilities.

## Strength of each link

Disease to target: perturbation with controls, limited to channel function. Relative to WT, F312del lowers Po to 66% by lengthening the interburst interval, leaves burst duration and protein maturation largely intact, and still conducts a forskolin-activated current whose maximum is about 43–69% of WT depending on the epithelial clone. The human biopsy comparison is only an underpowered association and is confounded by F508del on the other allele. A causal disease claim would require an F312del measurement separated from a second pathogenic allele, with a prespecified clinical or organ-level endpoint.

Target to drug: not established for F312del. The functional test that does exist is a negative perturbation: VX-770 across 10 nM–10 µM does not move F312del Po or amplitude (ANOVA p=0.50 and 0.56). Direct engagement is measured for a different protein. Ivacaftor approaches Phe312 to 3.6 Å in 6O2P and 3.9 Å in F508del 8EIQ, in a site shared with GLPG1837 and not shared with the correctors. Transferring that pose onto F312del is a prediction.

## What would resolve the remaining uncertainty

An F312del binding measurement is the missing observation: a dissociation constant, occupancy, or competition result against a labeled potentiator, with WT and a pocket mutant as controls. A structure or a rigorous model of the deletion is also missing; the present coordinates cannot show whether the site still forms after residue 312 is removed. On function, a paired within-patch VX-770 titration of F312del and WT, at a concentration that demonstrably increases WT Po in the same setup, would show whether the negative Figure 5 result is drug failure or assay insensitivity. On disease, epithelial current or clinical outcome in F312del homozygotes, or in heterozygotes compared with an allele-matched control, is absent from these sheets.
