# Fixed measurements and structural data

| File | Contents |
| --- | --- |
| `colony_growth.csv` | Relative soft-agar growth observations, up to three per condition, from three human ccRCC cell lines. Empty vector and GFP are controls. `SOCS3+HIF2A` is ectopic target re-expression in the SOCS3 overexpression background. Compare within each line. |
| `socs3_expression.csv` | Relative EPAS1 transcript values after SOCS3 overexpression or empty vector in 786-O and A498. The scale is dimensionless, not counts or absolute transcript abundance. |
| `tumor_drug_qpcr.csv` | Relative transcript values for seven genes after vehicle, belzutifan, or the different compound PT2399 in 786-O cells, with and without hypoxia. Sequences of row numbers are not matched sample IDs. Missing source cells are omitted. |
| `tcell_drug_qpcr.csv` | Relative transcript values from primary human T cells under the indicated conditions. The normoxic vehicle values are normalized to one; they do not provide an independent estimate of baseline variability. Use within-context comparisons rather than comparing raw values with 786-O. |
| `7W80.cif`, `3F1O.cif` | Experimental coordinates, species, construct metadata and sequence mapping. Distances are in angstroms. `72Q` is the coordinate identifier for belzutifan; do not assume the comparison structure contains the same ligand or the same constructs. |

Observation numbers index reported values within a group. Except where an assay
explicitly supplies matched identifiers, do not infer cross-condition pairing
from column order. These are source-data values extracted from the deposited
workbooks, not raw instrument traces or already scored summaries.
