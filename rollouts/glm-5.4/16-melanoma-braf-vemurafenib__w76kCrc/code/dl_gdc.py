import json, sys, os, collections, concurrent.futures, urllib.request

name = sys.argv[1]
base = "/app/data/raw/gdc"
d = json.load(open(f"{base}/{name}_files.json"))
hits = d["data"]["hits"]
os.makedirs(f"{base}/{name}", exist_ok=True)


def dl(f):
    out = f"{base}/{name}/{f['file_id']}.maf.gz"
    if os.path.exists(out) and os.path.getsize(out) == f["file_size"]:
        return "skip"
    for a in range(4):
        try:
            with urllib.request.urlopen(
                f"https://api.gdc.cancer.gov/data/{f['file_id']}", timeout=120
            ) as r, open(out, "wb") as o:
                o.write(r.read())
            return "ok"
        except Exception:
            pass
    return "fail"


with concurrent.futures.ThreadPoolExecutor(16) as ex:
    res = list(ex.map(dl, hits))
print(collections.Counter(res))
