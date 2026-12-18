import json
import time
import requests

out = "/app/data/pubchem/"
aids = json.load(open(out + "chlorphenamine_aids.json"))["InformationList"]["Information"][0]["AID"]
summaries = []
for start in range(0, len(aids), 50):
    batch = aids[start:start + 50]
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/" + ",".join(map(str, batch)) + "/summary/JSON"
    response = requests.get(url, timeout=120)
    response.raise_for_status()
    rows = response.json()["AssaySummaries"]["AssaySummary"]
    summaries.extend(rows)
    print(start, len(rows))
    time.sleep(0.3)
json.dump(summaries, open(out + "assay_summaries.json", "w"), indent=2)
for row in summaries:
    text = json.dumps(row).lower()
    if any(term in text for term in ["histamine", "hrh1", "h1 receptor"]):
        print(json.dumps({k: row.get(k) for k in ["AID", "Name", "Description", "Protocol"]}, indent=2))
