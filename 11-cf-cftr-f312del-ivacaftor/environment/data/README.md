# CFTR measurements and structural data

All files are available offline. CSVs retain the supplied observations, not the
original figure-level means, p-values, figures, or conclusions.

| File | Observation unit and conditions |
| --- | --- |
| `airway_transport.csv` | One donor per value in primary human nasal epithelial cultures. Each value is already a mean of four technical replicates. `delta_isc_ua` is CFTR-dependent short-circuit current in microamps. Sample numbers are local to each genotype group. |
| `baseline_patches.csv` | Single-channel current amplitude in pA, and open probability as a fraction. WT measurements were made in C127 cells and F312del measurements in CHO cells. The observation number is local to each endpoint and construct. |
| `ivacaftor_patches.csv` | Single-channel current amplitude and open probability for F312del in CHO cells, with ivacaftor concentration in nM. Zero denotes control. Observation numbers are local to each endpoint and concentration; they are not shared patch identifiers across groups. |
| `clonal_transport.csv` | CFTR-dependent short-circuit current density, in microamps per square centimeter, for replicate measurements from stable CFBE cell-line clones. Replicates within a clone are not independent clones. |
| `clonal_expression.csv` | One CFTR/HPRT1 relative mRNA expression mean per mutant clone. An external WT calibration used a slope of 242.61 microamps per square centimeter per unit of relative expression. The calibration cohort is not supplied. |
| `6O2P.cif`, `6MSM.cif` | Coordinate and sequence-mapping fields from the PDB deposits. Coordinates are in angstroms. PDB chemical component VX7 denotes ivacaftor. Use author chain and residue numbering when comparing CFTR positions. |

There are no per-patient outcomes, raw current time series, or specimen identifiers
in this package. The two electrophysiology tables with different current units
come from different assay systems; keep their scales separate.
