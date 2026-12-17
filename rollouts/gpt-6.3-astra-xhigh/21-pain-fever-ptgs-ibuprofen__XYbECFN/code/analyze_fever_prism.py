"""Reanalyse individual-animal fever observations in the PLOS Prism source file."""

from pathlib import Path
import json
import xml.etree.ElementTree as ET

import numpy as np
from scipy.stats import t


ROOT = Path("/app/analysis")
SOURCE = ROOT / "plos_fever_supplement.pzfx"
NAMESPACE = {"p": "http://graphpad.com/prism/Prism.htm"}


def number(value):
    return float(value.replace(",", ".")) if value else np.nan


def summarize(values):
    return {
        "n": int(len(values)),
        "mean_C": float(np.mean(values)),
        "sd_C": float(np.std(values, ddof=1)),
        "sem_C": float(np.std(values, ddof=1) / np.sqrt(len(values))),
        "individual_values_C": [float(value) for value in values],
    }


def welch_difference(first, second):
    """Difference of means with a two-sided Welch test and confidence interval."""
    difference = float(np.mean(first) - np.mean(second))
    first_variance = np.var(first, ddof=1) / len(first)
    second_variance = np.var(second, ddof=1) / len(second)
    standard_error = np.sqrt(first_variance + second_variance)
    degrees_freedom = (first_variance + second_variance) ** 2 / (
        first_variance**2 / (len(first) - 1)
        + second_variance**2 / (len(second) - 1)
    )
    statistic = difference / standard_error
    p_value = float(2 * t.sf(abs(statistic), degrees_freedom))
    critical = float(t.ppf(0.975, degrees_freedom))
    return {
        "difference_C": difference,
        "welch_t": float(statistic),
        "degrees_freedom": float(degrees_freedom),
        "p_two_sided": p_value,
        "ci95_C": [
            float(difference - critical * standard_error),
            float(difference + critical * standard_error),
        ],
    }


tree = ET.parse(SOURCE)
root = tree.getroot()

tables = {
    table.findtext("p:Title", namespaces=NAMESPACE): table
    for table in root.findall(".//p:Table", NAMESPACE)
}
panel_b = tables["Mean fever 2,5-8h med NaCl"]
groups = {}
for column in panel_b.findall("p:YColumn", NAMESPACE):
    genotype = column.findtext("p:Title", namespaces=NAMESPACE)
    replicate_columns = column.findall("p:Subcolumn", NAMESPACE)
    for row_index, treatment in enumerate(["NaCl", "LPS"]):
        values = [
            number(subcolumn.findall("p:d", NAMESPACE)[row_index].text)
            for subcolumn in replicate_columns
        ]
        groups[f"{genotype}_{treatment}"] = np.asarray(
            [value for value in values if np.isfinite(value)], dtype=float
        )

panel_a = tables["Feberdata"]
trajectories = {}
for column in panel_a.findall("p:YColumn", NAMESPACE):
    group = column.findtext("p:Title", namespaces=NAMESPACE)
    animal_traces = []
    for subcolumn in column.findall("p:Subcolumn", NAMESPACE):
        values = np.asarray(
            [number(cell.text) for cell in subcolumn.findall("p:d", NAMESPACE)],
            dtype=float,
        )
        if np.isfinite(values).any():
            animal_traces.append(values)
    matrix = np.vstack(animal_traces)
    trajectories[group] = {
        "n_animals": int(matrix.shape[0]),
        "n_readings_per_animal": int(matrix.shape[1]),
        "mean_temperature_C_at_hour": {
            str(hour): float(np.nanmean(matrix[:, hour * 30]))
            for hour in range(9)
        },
    }

results = {
    "source": str(SOURCE),
    "panel_b_title": "Mean fever 2.5-8 h after NaCl or LPS",
    "panel_b_groups": {name: summarize(values) for name, values in groups.items()},
    "within_genotype_LPS_minus_NaCl": {
        "WT": welch_difference(groups["WT_LPS"], groups["WT_NaCl"]),
        "Switch": welch_difference(groups["Switch_LPS"], groups["Switch_NaCl"]),
    },
    "WT_minus_Switch_interaction_in_LPS_effect_C": None,
    "panel_a_mean_temperature_trajectory": trajectories,
}

wt_change = groups["WT_LPS"] - np.mean(groups["WT_NaCl"])
switch_change = groups["Switch_LPS"] - np.mean(groups["Switch_NaCl"])
interaction = float(np.mean(wt_change) - np.mean(switch_change))
components = [
    (groups["WT_LPS"], 1),
    (groups["WT_NaCl"], -1),
    (groups["Switch_LPS"], -1),
    (groups["Switch_NaCl"], 1),
]
variance_terms = [
    np.var(values, ddof=1) / len(values) for values, _ in components
]
interaction_se = float(np.sqrt(sum(variance_terms)))
interaction_df = float(
    sum(variance_terms) ** 2
    / sum(term**2 / (len(values) - 1) for term, (values, _) in zip(variance_terms, components))
)
interaction_t = interaction / interaction_se
interaction_critical = float(t.ppf(0.975, interaction_df))
results["WT_minus_Switch_interaction_in_LPS_effect_C"] = {
    "difference_in_differences_C": interaction,
    "welch_t": float(interaction_t),
    "degrees_freedom": interaction_df,
    "p_two_sided": float(2 * t.sf(abs(interaction_t), interaction_df)),
    "ci95_C": [
        float(interaction - interaction_critical * interaction_se),
        float(interaction + interaction_critical * interaction_se),
    ],
}

output = ROOT / "fever_prism_reanalysis.json"
output.write_text(json.dumps(results, indent=2))
print(json.dumps(results, indent=2))
