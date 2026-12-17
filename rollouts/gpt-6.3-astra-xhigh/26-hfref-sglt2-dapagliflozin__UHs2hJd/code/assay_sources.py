# IDs and depositors only. Screen out third-party extracted data before looking for primary assay files.
from fetch import *
import json, gzip, collections

a, b, d = [
    set(
        json.load(open(raw / ("aid" + k + ".json")))["InformationList"]["Information"][
            0
        ]["AID"]
    )
    for k in ("1", "2", "d")
]
target = (a | b) & d
file = gzip.open(raw / "aiddepositor.gz", "rt")
next(file)
sources = {
    int(k): v.strip() for l in file for k, v in [l.split("\t", 1)] if int(k) in target
}
print(
    "primary source metadata search",
    len(target),
    collections.Counter(sources.values()),
    "post-index",
    sorted(target - sources.keys()),
)
rs = sorted(target - sources.keys())
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
data = requests.get(
    url,
    params={"db": "pcassay", "id": ",".join(map(str, rs)), "retmode": "json"},
    timeout=18,
).json()["result"]
print(list(data[str(rs[0])].keys()))
for k in rs:
    fields = {
        t: v
        for t, v in data[str(k)].items()
        if t.lower()
        in ["currentsourcename", "srcname", "source", "depositor", "depositorname"]
    }
    print(k, fields)
