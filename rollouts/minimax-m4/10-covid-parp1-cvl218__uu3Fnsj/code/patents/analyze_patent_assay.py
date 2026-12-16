#!/usr/bin/env python3
"""Transcribe and calculate the PARP assay summaries in US 9,533,965.

Values are transcribed from the public patent pages 29-31 after OCR and
visual inspection of the page images. Calculations here are limited to ratios
between the reported summary values; no raw dose-response observations were
published in the patent.
"""

from pathlib import Path

import pandas as pd

OUT = Path("/app/analysis/patents/results")
OUT.mkdir(exist_ok=True)


def main():
    table2 = pd.DataFrame([
        {"compound": "olaparib (AZD2281)", "PARP1_ELISA_IC50_nM": 8.9, "SD_nM": 6.3,
         "VC8_IC50_uM": 0.82, "VC8_SD_uM": 0.33, "V79_IC50_uM": ">10"},
        {"compound": "CVL218 (patent compound 5b)", "PARP1_ELISA_IC50_nM": 44.8, "SD_nM": 12.5,
         "VC8_IC50_uM": 0.59, "VC8_SD_uM": 0.15, "V79_IC50_uM": ">10"},
    ])
    table2.to_csv(OUT / "us9533965_table2_parp1.csv", index=False)

    table3 = pd.DataFrame([
        {"enzyme": "PARP1", "CVL218_IC50_nM": 3.2, "olaparib_IC50_nM": 1.1, "censor": "="},
        {"enzyme": "PARP2", "CVL218_IC50_nM": 1.9, "olaparib_IC50_nM": 0.9, "censor": "="},
        {"enzyme": "PARP3", "CVL218_IC50_nM": 10000.0, "olaparib_IC50_nM": 258.0, "censor": ">"},
        {"enzyme": "TNKS1", "CVL218_IC50_nM": 1600.0, "olaparib_IC50_nM": 14.5, "censor": "="},
        {"enzyme": "TNKS2", "CVL218_IC50_nM": 1300.0, "olaparib_IC50_nM": 5.9, "censor": "="},
        {"enzyme": "PARP6", "CVL218_IC50_nM": 10000.0, "olaparib_IC50_nM": None, "censor": ">"},
    ])
    table3["CVL218_selectivity_vs_PARP1"] = table3["CVL218_IC50_nM"] / 3.2
    table3["CVL218_to_olaparib_IC50_ratio"] = table3["CVL218_IC50_nM"] / table3["olaparib_IC50_nM"]
    table3.to_csv(OUT / "us9533965_table3_parp_family.csv", index=False)

    summary = pd.DataFrame([
        {"quantity": "CVL218/olaparib PARP1 IC50 ratio, Table 2",
         "value": 44.8 / 8.9},
        {"quantity": "CVL218/olaparib PARP1 IC50 ratio, Table 3",
         "value": 3.2 / 1.1},
        {"quantity": "CVL218 Table 2/Table 3 PARP1 IC50 ratio",
         "value": 44.8 / 3.2},
        {"quantity": "Olaparib Table 2/Table 3 PARP1 IC50 ratio",
         "value": 8.9 / 1.1},
        {"quantity": "PARP2/PARP1 CVL218 potency ratio",
         "value": 1.9 / 3.2},
        {"quantity": "Minimum PARP3 selectivity over PARP1",
         "value": 10000.0 / 3.2},
        {"quantity": "TNKS1 selectivity over PARP1",
         "value": 1600.0 / 3.2},
        {"quantity": "TNKS2 selectivity over PARP1",
         "value": 1300.0 / 3.2},
        {"quantity": "Minimum PARP6 selectivity over PARP1",
         "value": 10000.0 / 3.2},
    ])
    summary.to_csv(OUT / "us9533965_calculated_ratios.csv", index=False)
    print(table2.to_string(index=False))
    print()
    print(table3.to_string(index=False))
    print()
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
