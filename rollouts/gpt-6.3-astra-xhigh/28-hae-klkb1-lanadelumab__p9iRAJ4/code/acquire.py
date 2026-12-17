from pathlib import Path
import requests, concurrent.futures, time, json

raw = Path(__file__).resolve().parent / "raw"
raw.mkdir(exist_ok=True)
targets = {}
for nct in ["02586805", "04206605", "04030598", "05139810", "04656418", "04070326"]:
    targets[f"NCT{nct}.json"] = f"https://clinicaltrials.gov/api/v2/studies/NCT{nct}"
for pdb in (
    "4OGX 4OGY 4PUB 2ANY 1DAN 1TRN 1A5H 1PPB 1HCG 5F8T 6B74 1FJS 1BML 6B77 8R8D".split()
):
    targets[f"{pdb}.pdb"] = f"https://files.rcsb.org/download/{pdb}.pdb"
for gene, up in (
    t.split(":")
    for t in "KLKB1:P03952 F11:P03951 PLG:P00747 F2:P00734 F7:P08709 F9:P00740 F10:P00742 F12:P00748 PRSS1:P07477 KLK1:P06870 KNG1:P01042 SERPING1:P05155 C1S:P09871 PROC:P04070 PLAT:P00750 PLAU:P00749".split()
):
    targets[f"uniprot_{gene}_{up}.json"] = (
        f"https://rest.uniprot.org/uniprotkb/{up}.json"
    )


def get(item):
    f, url = item
    path = raw / f
    if path.exists():
        return
    for attempt in range(3):
        try:
            r = requests.get(url, timeout=24)
            r.raise_for_status()
            if f.endswith(".json"):
                r.json()
            path.write_bytes(r.content)
            return
        except Exception as e:
            if attempt == 2:
                raise
            time.sleep(1)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        list(ex.map(get, targets.items()))
