from geo import *
import json

u = "https://clinicaltrials.gov/api/v2/studies"
for tid in ["NCT00394329", "NCT00753948", "NCT00200967", "NCT00273013", "NCT00159380"]:
    f = raw / (tid + ".json")
    if not f.exists():
        r = get(
            u + "/" + tid,
            params={
                "fields": "NCTId,HasResults,Condition,DesignModule,ArmsInterventionsModule,OutcomeMeasuresModule"
            },
        ).json()
        for o in (
            r.get("resultsSection", {})
            .get("outcomeMeasuresModule", {})
            .get("outcomeMeasures", [])
        ):
            o.pop("analyses", None)
        f.write_text(json.dumps(r, indent=2))
    d = json.loads(f.read_text())
    print(tid, d["hasResults"], d["protocolSection"]["designModule"]["designInfo"])
    for o in (
        d.get("resultsSection", {})
        .get("outcomeMeasuresModule", {})
        .get("outcomeMeasures", [])
    ):
        if (
            re.search("nitric|FeNO|Exacerbation|FEV|eNO", o["title"], re.I)
            or tid == "NCT00753948"
        ):
            print({k: v for k, v in o.items() if k != "groups"})
            print([(x["id"], x["title"]) for x in o["groups"]])
