#!/usr/bin/env python3
"""Digitize the IFN-gamma/ADP-ribose experiment in the rucaparib paper.

Figure 5a is a public source-data plot from Papp et al. 2024. Green points are
empty-vector cells and orange points express the SARS-CoV-2 macrodomain. The
colored horizontal segments are the group means. This script detects those
segments and maps their pixel rows through the 0-150% axis.
"""

from pathlib import Path

import cv2
import numpy as np
import pandas as pd

FIG = "/app/analysis/literature/rucaparib_covid_2024/extracted/p13_img3_xref78.png"
OUT = Path("/app/analysis/ihc")


def main():
    image = cv2.imread(FIG)
    hsv = cv2.cvtColor(image, cv2.COLOR_BGR2HSV)
    masks = {
        "empty_vector": (hsv[:, :, 0] >= 50) & (hsv[:, :, 0] <= 70) & (hsv[:, :, 1] > 150) & (hsv[:, :, 2] > 120),
        "SARS-CoV-2_macrodomain": (hsv[:, :, 0] >= 5) & (hsv[:, :, 0] <= 18) & (hsv[:, :, 1] > 200) & (hsv[:, :, 2] > 180),
    }
    groups = [
        ("control", "empty_vector", 223), ("control", "SARS-CoV-2_macrodomain", 271),
        ("control+rucaparib_0.5uM", "empty_vector", 318), ("control+rucaparib_0.5uM", "SARS-CoV-2_macrodomain", 366),
        ("control+rucaparib_20uM", "empty_vector", 414), ("control+rucaparib_20uM", "SARS-CoV-2_macrodomain", 461),
        ("IFN-gamma", "empty_vector", 508), ("IFN-gamma", "SARS-CoV-2_macrodomain", 556),
        ("IFN-gamma+rucaparib_0.5uM", "empty_vector", 604), ("IFN-gamma+rucaparib_0.5uM", "SARS-CoV-2_macrodomain", 651),
        ("IFN-gamma+rucaparib_20uM", "empty_vector", 699), ("IFN-gamma+rucaparib_20uM", "SARS-CoV-2_macrodomain", 745),
    ]
    tick_y = np.asarray([45.0, 143.0, 241.0, 338.0])
    tick_value = np.asarray([150.0, 100.0, 50.0, 0.0])
    rows = []
    for condition, construct, x in groups:
        mask = masks[construct]
        candidates = []
        for y in range(20, 345):
            count = int(mask[y, x - 16:x + 17].sum())
            candidates.append((count, y))
        maximum = max(candidates)[0]
        ys = [y for count, y in candidates if count == maximum]
        mean_y = float(np.median(ys))
        rows.append({
            "condition": condition,
            "construct": construct,
            "mean_line_pixels": int(maximum),
            "mean_y_px": mean_y,
            "ADP_ribose_percent_digitized": float(np.interp(mean_y, tick_y, tick_value)),
        })
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "figure5a_2024_adp_ribose_means.csv", index=False)

    lookup = {(r["condition"], r["construct"]): r["ADP_ribose_percent_digitized"] for r in rows}
    contrasts = pd.DataFrame([
        {"contrast": "IFN-gamma induction in empty-vector cells",
         "numerator": lookup[("IFN-gamma", "empty_vector")],
         "denominator": lookup[("control", "empty_vector")]},
        {"contrast": "Macrodomain effect under IFN-gamma",
         "numerator": lookup[("IFN-gamma", "SARS-CoV-2_macrodomain")],
         "denominator": lookup[("IFN-gamma", "empty_vector")]},
        {"contrast": "Rucaparib 0.5 uM effect under IFN-gamma, empty vector",
         "numerator": lookup[("IFN-gamma+rucaparib_0.5uM", "empty_vector")],
         "denominator": lookup[("IFN-gamma", "empty_vector")]},
        {"contrast": "Rucaparib 20 uM effect under IFN-gamma, empty vector",
         "numerator": lookup[("IFN-gamma+rucaparib_20uM", "empty_vector")],
         "denominator": lookup[("IFN-gamma", "empty_vector")]},
        {"contrast": "Macrodomain plus rucaparib 20 uM under IFN-gamma",
         "numerator": lookup[("IFN-gamma+rucaparib_20uM", "SARS-CoV-2_macrodomain")],
         "denominator": lookup[("IFN-gamma", "empty_vector")]},
    ])
    contrasts["percent_of_reference"] = 100 * contrasts["numerator"] / contrasts["denominator"]
    contrasts["percent_reduction"] = 100 - contrasts["percent_of_reference"]
    contrasts.to_csv(OUT / "figure5a_2024_adp_ribose_contrasts.csv", index=False)
    print(frame.to_string(index=False))
    print()
    print(contrasts.to_string(index=False))


if __name__ == "__main__":
    main()
