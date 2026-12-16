#!/usr/bin/env python3
"""Extract and calculate selectivity from the EP3184546B1 assay tables.

The patent PDF is a primary document containing the numerical assay tables.  This
script parses the text layer and does not use a curated mechanism summary.
"""
import csv
import re
from pathlib import Path

ROOT = Path("/app/analysis")
text = (ROOT / "patent_EP3184546B1.txt").read_text(errors="replace")
out = ROOT / "results"
out.mkdir(exist_ok=True)

# Table 11 rows: clone, human CGRP cAMP IC50, cyno CGRP cAMP IC50,
# rat CGRP, human AMY1, human AM1, human AM2, human CGRP radioligand Ki.
row_re = re.compile(
    r"^(\d{2}[A-Z]\d+\.\d+)\s+"
    r"([0-9.]+)\s+([0-9.]+)\s+(>1000)\s+(>1000)\s+(>1000)\s+(>1000)\s+([0-9.]+)$"
)
rows = []
for line in text.splitlines():
    match = row_re.match(line.strip())
    if not match:
        continue
    clone, h, cyno, rat, amy1, am1, am2, ki = match.groups()
    h_value = float(h)
    rows.append(
        {
            "clone": clone,
            "human_CGRP_cAMP_IC50_nM": h_value,
            "cyno_CGRP_cAMP_IC50_nM": float(cyno),
            "rat_CGRP_cAMP_IC50_lower_bound_nM": rat,
            "human_AMY1_cAMP_IC50_lower_bound_nM": amy1,
            "human_AM1_cAMP_IC50_lower_bound_nM": am1,
            "human_AM2_cAMP_IC50_lower_bound_nM": am2,
            "human_CGRP_radioligand_Ki_nM": float(ki),
            "minimum_selectivity_vs_related_receptors": 1000.0 / h_value,
            "human_to_cyno_IC50_ratio": h_value / float(cyno),
        }
    )

with open(out / "EP3184546B1_table11_cAMP_binding.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

# The crystallized erenumab variable domains exactly match patent VH1 (SEQ 158)
# and VL14 (SEQ 150).  Table 3 assigns VH1 to 1E11/4E4/9D4 and VL14 to 12G8.
relevant = [row for row in rows if row["clone"] in {"01E11.2", "04E4.2", "09D4.2", "12G8.2"}]
with open(out / "EP3184546B1_erenumab_variable_family_assays.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(relevant[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(relevant)

print("Parsed Table 11 rows:", len(rows))
print("Relevant exact-variable-family rows:")
for row in relevant:
    print(
        row["clone"],
        "human cAMP IC50", row["human_CGRP_cAMP_IC50_nM"], "nM;",
        "cyno", row["cyno_CGRP_cAMP_IC50_nM"], "nM;",
        "related receptors", row["rat_CGRP_cAMP_IC50_lower_bound_nM"], "nM;",
        "minimum selectivity", f">{row['minimum_selectivity_vs_related_receptors']:.1f}x;",
        "radioligand Ki", row["human_CGRP_radioligand_Ki_nM"], "nM",
    )

human = [row["human_CGRP_cAMP_IC50_nM"] for row in relevant]
ki = [row["human_CGRP_radioligand_Ki_nM"] for row in relevant]
print("Relevant human cAMP IC50 range:", min(human), max(human), "nM")
print("Relevant radioligand Ki range:", min(ki), max(ki), "nM")

# Table 12 FACS Kd row for 12G8 (the exact VL14 family member, but its VH is
# VH11 rather than the erenumab VH1).
match = re.search(
    r"^12G8\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)$",
    text,
    flags=re.M,
)
if match:
    kd, low, high, error, ratio = map(float, match.groups())
    print("12G8 FACS Kd:", kd, "nM; 95% interval", low, high,
          "nM; percent error", error, "; 16K-cell ratio", ratio)
