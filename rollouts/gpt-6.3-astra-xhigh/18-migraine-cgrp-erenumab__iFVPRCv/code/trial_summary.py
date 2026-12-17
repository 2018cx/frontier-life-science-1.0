import json


def load(nct):
    return json.load(open(f"analysis/{nct}.json"))


def outcome_by_text(document, text):
    outcomes = document["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    return next(outcome for outcome in outcomes if text.lower() in outcome["title"].lower())


for nct, time_points in [
    ("01688739", ["Day 4", "Day 15"]),
    ("01723514", ["Day 8", "Day 57"]),
]:
    trial = load(nct)
    protocol = trial["protocolSection"]
    outcome = outcome_by_text(trial, "post-capsaicin dermal blood flow")
    groups = {group["id"]: group["title"] for group in outcome["groups"]}
    print(
        "\ntrial",
        nct,
        "allocation",
        protocol["designModule"]["designInfo"]["allocation"],
        "masking",
        protocol["designModule"]["designInfo"]["maskingInfo"]["masking"],
        "endpoint",
        outcome["title"],
        "unit",
        outcome["unitOfMeasure"],
    )
    for time_point in time_points:
        result = next(item for item in outcome["classes"] if item.get("title") == time_point)
        counts = {
            count["groupId"]: count["value"]
            for denominator in result.get("denoms", [])
            for count in denominator["counts"]
        }
        values = {
            measurement["groupId"]: measurement["value"]
            for category in result["categories"]
            for measurement in category["measurements"]
        }
        placebo_id = next(group_id for group_id in groups if "Migraine: Placebo" == groups[group_id])
        erenumab_id = next(
            group_id
            for group_id in groups
            if "Migraine: Erenumab 140 mg" in groups[group_id]
            or "Migraine: Erenumab 140 mg SC" in groups[group_id]
        )
        placebo = float(values[placebo_id])
        treated = float(values[erenumab_id])
        print(
            time_point,
            "placebo_n",
            counts.get(placebo_id),
            "erenumab_n",
            counts.get(erenumab_id),
            "placebo_geomean_ratio",
            placebo,
            "erenumab_geomean_ratio",
            treated,
            "percent_lower_vs_placebo",
            100 * (1 - treated / placebo),
            "analysed_groups",
            groups[placebo_id],
            groups[erenumab_id],
        )
        if nct == "01723514":
            for analysis in outcome["analyses"]:
                if (
                    analysis["groupIds"] == [placebo_id, erenumab_id]
                    and analysis["groupDescription"].startswith(f"{time_point}:")
                ):
                    print(
                        "registered_comparison",
                        "p",
                        analysis["pValue"],
                        "method",
                        analysis["statisticalMethod"],
                        "effect",
                        analysis["paramValue"],
                        analysis["ciPctValue"],
                        "CI",
                        analysis["ciLowerLimit"],
                        analysis["ciUpperLimit"],
                    )


episodic = load("02456740")
protocol = episodic["protocolSection"]
outcome = outcome_by_text(episodic, "Change From Baseline in Mean Monthly Migraine Days")
groups = {group["id"]: group["title"] for group in outcome["groups"]}
class_result = outcome["classes"][0]
counts = {
    count["groupId"]: count["value"]
    for denominator in outcome["denoms"]
    for count in denominator["counts"]
}
values = {
    measurement["groupId"]: measurement["value"]
    for category in class_result["categories"]
    for measurement in category["measurements"]
}
print(
    "\nepisodic-prevention-trial",
    "allocation",
    protocol["designModule"]["designInfo"]["allocation"],
    "masking",
    protocol["designModule"]["designInfo"]["maskingInfo"]["masking"],
    "eligibility",
    protocol["eligibilityModule"]["eligibilityCriteria"].splitlines()[2],
    "endpoint",
    outcome["title"],
)
for analysis in outcome["analyses"]:
    control, treated = analysis["groupIds"]
    print(
        "comparison",
        groups[control],
        "n",
        counts[control],
        values[control],
        groups[treated],
        "n",
        counts[treated],
        values[treated],
        "difference",
        analysis["paramValue"],
        "95%CI",
        analysis["ciLowerLimit"],
        analysis["ciUpperLimit"],
        "p",
        analysis["pValue"],
    )
