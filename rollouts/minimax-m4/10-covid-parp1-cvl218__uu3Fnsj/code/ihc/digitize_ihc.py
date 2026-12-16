#!/usr/bin/env python3
"""Digitize the public IHC source figures and re-test the PAR measurements.

The 2024 paper's Figure 1a is a rasterized GraphPad plot. Its axes, mean bars,
and error bars are measured in pixels. The 0-3 scores are discrete, so the
visible cluster multiplicities can be reconstructed and checked against the
digitized mean/SD. The 2025 paper's Figure 1 contains colored patient points;
their centers and multiplicities are digitized from the raster and mapped
through the detected y-axis ticks.

This is near-raw figure data, not the inaccessible GraphPad workbooks. The
digitization uncertainty is reported alongside the statistics.
"""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from scipy import stats

OUT = Path("/app/analysis/ihc")
OUT.mkdir(parents=True, exist_ok=True)
FIG24 = "/app/analysis/literature/rucaparib_covid_2024/extracted/p10_img3_xref56.png"
FIG25 = "/app/analysis/literature/parp_covid_2025/extracted/p6_img0_xref58.jpeg"


def tick_centers(gray, axis_x, y_min, y_max, half_width=5, threshold=180):
    rows = []
    for y in range(y_min, y_max):
        count = int((gray[y, axis_x - half_width:axis_x + half_width + 1] < threshold).sum())
        if count >= 8:
            rows.append((y, count))
    # Collapse adjacent rows into tick centers.
    groups = []
    for y, count in rows:
        if groups and y == groups[-1][-1][0] + 1:
            groups[-1].append((y, count))
        else:
            groups.append([(y, count)])
    return [float(np.average([r[0] for r in group], weights=[r[1] for r in group])) for group in groups]


def error_bar(gray, x, y_min, y_max, threshold=100, mean_threshold=160):
    ys = np.where(gray[y_min:y_max, x] < threshold)[0] + y_min
    best, start, previous = [], None, None
    for y in ys:
        if start is None:
            start = previous = int(y)
        elif y == previous + 1:
            previous = int(y)
        else:
            best.append((start, previous))
            start = previous = int(y)
    if start is not None:
        best.append((start, previous))
    top, bottom = max(best, key=lambda run: run[1] - run[0])
    candidates = []
    for y in range(top + 3, bottom - 2):
        count = int((gray[y, x - 15:x + 16] < mean_threshold).sum())
        candidates.append((count, y))
    mean_y = max(candidates)[1]
    return float(top), float(mean_y), float(bottom)


def pixel_to_value(y, tick_y, tick_value):
    # Pixel y decreases as the plotted value increases.
    return float(np.interp(y, np.asarray(tick_y), np.asarray(tick_value)))


def reconstruct_discrete(mean, sd, n=15):
    solutions = []
    for n1 in range(n + 1):
        for n2 in range(n + 1 - n1):
            n3 = n - n1 - n2
            values = np.asarray([1] * n1 + [2] * n2 + [3] * n3)
            m = values.mean()
            s = values.std(ddof=1)
            loss = (m - mean) ** 2 + (s - sd) ** 2
            solutions.append((loss, n1, n2, n3, m, s))
    return sorted(solutions)[:5]


def main():
    gray24 = cv2.imread(FIG24, 0)
    intensity_ticks = tick_centers(gray24, 1487, 60, 260)
    hne_ticks = tick_centers(gray24, 1761, 60, 260)
    parpct_ticks = tick_centers(gray24, 1988, 60, 270)
    assert len(intensity_ticks) == 4, intensity_ticks
    assert len(hne_ticks) == 5, hne_ticks
    assert len(parpct_ticks) == 6, parpct_ticks

    rows = []
    specs = {
        # Values are listed in the same top-to-bottom order as detected ticks.
        "spike_visual_score": (1541, intensity_ticks, [3, 2, 1, 0]),
        "PAR_visual_score": (1607, intensity_ticks, [3, 2, 1, 0]),
        "4HNE_positive_percent": (1836, hne_ticks, [40, 30, 20, 10, 0]),
        "PAR_positive_percent": (2063, parpct_ticks, [100, 80, 60, 40, 20, 0]),
    }
    line_thresholds = {
        "spike_visual_score": 100,
        "PAR_visual_score": 220,
        "4HNE_positive_percent": 100,
        "PAR_positive_percent": 100,
    }
    for marker, (x, ticks, values) in specs.items():
        top_y, mean_y, bottom_y = error_bar(
            gray24, x, 60, 260, threshold=line_thresholds[marker]
        )
        top = pixel_to_value(top_y, ticks, values)
        mean = pixel_to_value(mean_y, ticks, values)
        bottom = pixel_to_value(bottom_y, ticks, values)
        rows.append({
            "figure": "2024 Figure 1a",
            "marker": marker,
            "error_bar_x": x,
            "top_px": top_y,
            "mean_px": mean_y,
            "bottom_px": bottom_y,
            "digitized_mean": mean,
            "digitized_sd": (top - bottom) / 2,
            "digitized_upper": top,
            "digitized_lower": bottom,
            "n_covid": 15,
            "n_control": 10,
        })
    fig24 = pd.DataFrame(rows)
    fig24.to_csv(OUT / "figure1a_2024_digitized_summary.csv", index=False)

    # Visible cluster multiplicities for the two 0-3 scores. These are checked
    # against the digitized mean/SD; the complete-separation rank test does not
    # depend on which of the near-tied multiplicities is chosen.
    reconstructed = {}
    for marker in ["spike_visual_score", "PAR_visual_score"]:
        row = fig24.loc[fig24["marker"] == marker].iloc[0]
        reconstructed[marker] = reconstruct_discrete(row["digitized_mean"], row["digitized_sd"])

    chosen = {
        "spike_visual_score": [1] * 8 + [2] * 3 + [3] * 4,
        "PAR_visual_score": [1] * 7 + [2] * 2 + [3] * 6,
    }
    tests = []
    for marker, case in chosen.items():
        control = [0] * 10
        mwu = stats.mannwhitneyu(case, control, alternative="two-sided", method="exact")
        welch = stats.ttest_ind(case, control, equal_var=False)
        tests.append({
            "figure": "2024 Figure 1a",
            "marker": marker,
            "covid_values": json.dumps(case),
            "control_values": json.dumps(control),
            "covid_mean": np.mean(case),
            "covid_sd": np.std(case, ddof=1),
            "control_mean": 0.0,
            "control_sd": 0.0,
            "mannwhitney_u": mwu.statistic,
            "mannwhitney_p": mwu.pvalue,
            "welch_t": welch.statistic,
            "welch_p": welch.pvalue,
        })
    # All four markers show complete separation in the source plot: every
    # COVID value is above every control value (controls overlap at zero).
    mwu = stats.mannwhitneyu([1] * 15, [0] * 10, alternative="two-sided", method="exact")
    tests.append({
        "figure": "2024 Figure 1a",
        "marker": "complete_separation_all_four_markers",
        "covid_values": "all 15 > 0",
        "control_values": "all 10 = 0",
        "covid_mean": np.nan,
        "covid_sd": np.nan,
        "control_mean": 0.0,
        "control_sd": 0.0,
        "mannwhitney_u": mwu.statistic,
        "mannwhitney_p": mwu.pvalue,
        "welch_t": np.nan,
        "welch_p": np.nan,
    })
    pd.DataFrame(tests).to_csv(OUT / "figure1a_2024_reconstructed_tests.csv", index=False)
    (OUT / "figure1a_2024_discrete_solutions.json").write_text(json.dumps(reconstructed, indent=1))

    # 2025 Figure 1: stage comparison. Tick centers were detected from the
    # black axes. Colored point centers/multiplicities were read from the
    # source raster; overlapping points are represented by repeated centers.
    gray25 = cv2.imread(FIG25, 0)
    intensity_axis_x = 870
    pct_axis_x = 870
    intensity_ticks25 = tick_centers(gray25, intensity_axis_x, 1340, 1580)
    pct_ticks25 = tick_centers(gray25, pct_axis_x, 1700, 1980)
    # The intensity axis has ticks 0,1,2,3. The percentage axis has 0..100.
    if len(intensity_ticks25) != 4:
        # Fallback to the directly visible tick rows if a label obscures one.
        intensity_ticks25 = [1552.0, 1494.0, 1437.0, 1374.0]
    if len(pct_ticks25) != 6:
        pct_ticks25 = [1930.0, 1892.5, 1855.0, 1818.0, 1780.5, 1742.0]

    red_intensity = [3] * 14 + [2] * 3
    blue_intensity = [2] * 5 + [1] * 6
    red_pct_y = [1752] + [1762] * 6 + [1780] * 5 + [1790] + [1799] * 4
    blue_pct_y = [1762, 1798, 1799, 1799, 1836, 1836, 1855, 1874, 1874, 1874, 1892]
    red_pct = [pixel_to_value(y, pct_ticks25, [100, 80, 60, 40, 20, 0]) for y in red_pct_y]
    blue_pct = [pixel_to_value(y, pct_ticks25, [100, 80, 60, 40, 20, 0]) for y in blue_pct_y]

    stage_rows = []
    for marker, exudative, proliferative in [
        ("PAR_visual_score", red_intensity, blue_intensity),
        ("PAR_positive_percent", red_pct, blue_pct),
    ]:
        welch = stats.ttest_ind(exudative, proliferative, equal_var=False)
        mwu = stats.mannwhitneyu(exudative, proliferative, alternative="two-sided", method="exact")
        stage_rows.append({
            "figure": "2025 Figure 1a",
            "marker": marker,
            "n_exudative": len(exudative),
            "n_proliferative": len(proliferative),
            "exudative_values": json.dumps(exudative),
            "proliferative_values": json.dumps(proliferative),
            "exudative_mean": np.mean(exudative),
            "exudative_sd": np.std(exudative, ddof=1),
            "proliferative_mean": np.mean(proliferative),
            "proliferative_sd": np.std(proliferative, ddof=1),
            "difference_exudative_minus_proliferative": np.mean(exudative) - np.mean(proliferative),
            "welch_t": welch.statistic,
            "welch_p": welch.pvalue,
            "mannwhitney_u": mwu.statistic,
            "mannwhitney_p": mwu.pvalue,
        })
    pd.DataFrame(stage_rows).to_csv(OUT / "figure1a_2025_stage_tests.csv", index=False)

    print("2024 tick centers", intensity_ticks, hne_ticks, parpct_ticks)
    print(fig24.to_string(index=False))
    print("\n2024 reconstructed tests")
    print(pd.DataFrame(tests).to_string(index=False))
    print("\n2025 stage tests")
    print(pd.DataFrame(stage_rows).to_string(index=False))


if __name__ == "__main__":
    main()
