#!/usr/bin/env python3
"""Check the CVL218/CpG-ODN IL-6 summary in US 2024/0016775 Figure 5.

The patent supplies a bar chart rather than the underlying ELISA observations.
Bar heights were read from the public 2560x3300 page image using the 0-40
pg/mL axis. The calculation tests the patent's statement that CVL218 reduces
the CpG-induced increment above the shared PBS control at 12 h.
"""

from pathlib import Path

import pandas as pd

OUT = Path("/app/analysis/patents/results")
OUT.mkdir(exist_ok=True)

# Approximate bar heights read from Figure 5 (pg/mL). The source image has one
# shared PBS bar, three 6-h bars, and three 12-h bars.
values = {
    "PBS": 26.3,
    "CpG_1uM_6h": 32.7,
    "CpG_1uM_plus_CVL218_1uM_6h": 27.7,
    "CpG_1uM_plus_CVL218_3uM_6h": 27.6,
    "CpG_1uM_12h": 37.5,
    "CpG_1uM_plus_CVL218_1uM_12h": 31.8,
    "CpG_1uM_plus_CVL218_3uM_12h": 29.3,
}
frame = pd.DataFrame([{"condition": k, "IL6_pg_mL_approx": v} for k, v in values.items()])
frame.to_csv(OUT / "cvl218_figure5_il6_digitized.csv", index=False)

induced = values["CpG_1uM_12h"] - values["PBS"]
rows = []
for dose in [1, 3]:
    treated = values[f"CpG_1uM_plus_CVL218_{dose}uM_12h"]
    remaining = treated - values["PBS"]
    rows.append({
        "CVL218_uM": dose,
        "CpG_induced_increment_pg_mL": induced,
        "remaining_increment_pg_mL": remaining,
        "reduction_of_induced_increment_percent": 100 * (1 - remaining / induced),
        "patent_reported_reduction_percent": 50.0 if dose == 1 else 72.65,
    })
result = pd.DataFrame(rows)
result.to_csv(OUT / "cvl218_figure5_il6_reduction.csv", index=False)
print(frame.to_string(index=False))
print()
print(result.to_string(index=False))
