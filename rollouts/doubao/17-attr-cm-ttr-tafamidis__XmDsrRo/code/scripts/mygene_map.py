import urllib.request, urllib.parse, json, time, pandas as pd
de = pd.read_csv("/app/analysis/results/geod44856_de.tsv", sep="\t")
ids = sorted({int(p.replace("_at", "")) for p in de.probe})
print("entrez ids:", len(ids))
mapping = {}
for i in range(0, len(ids), 900):
    chunk = ",".join(map(str, ids[i:i+900]))
    url = "https://mygene.info/v3/gene?ids=" + chunk + "&fields=symbol,name"
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "er/1.0"})
            data = json.loads(urllib.request.urlopen(req, timeout=90).read())
            for rec in data:
                if not rec.get("notfound"):
                    mapping[int(rec["query"])] = (rec.get("symbol"), rec.get("name"))
            break
        except Exception as e:
            print("retry", e); time.sleep(3 + 3*attempt)
    time.sleep(0.5)
json.dump({str(k): v for k, v in mapping.items()}, open("/app/analysis/data/mygene_map.json", "w"))
print("mapped:", len(mapping))
