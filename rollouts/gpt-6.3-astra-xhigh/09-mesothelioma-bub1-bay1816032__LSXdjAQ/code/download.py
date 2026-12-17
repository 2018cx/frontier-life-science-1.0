import requests, hashlib, concurrent.futures as cf, os, json, sys, time
from pathlib import Path

os.chdir("/app/analysis")
Path("raw").mkdir(exist_ok=True)


def download(spec):
    name, u, *check = spec
    fname = Path("raw") / name
    if fname.exists():
        return
    for attempt in range(3):
        try:
            with requests.get(u, stream=True, timeout=100) as r:
                if not r.ok:
                    raise ValueError((r.status_code, next(r.iter_content(80))))
                with open(str(fname) + ".part", "wb") as f:
                    for b in r.iter_content(1024 * 512):
                        f.write(b)
            p = Path(str(fname) + ".part")
            digest = hashlib.file_digest(p.open("rb"), "md5").hexdigest()
            print(name, p.stat().st_size, digest, flush=True)
            if check:
                assert digest == check[0], check
            p.rename(fname)
            return
        except Exception as e:
            print("problem", name, repr(e), flush=True)
            time.sleep(2)


def run(jobs, n=5):
    with cf.ThreadPoolExecutor(n) as t:
        list(t.map(download, jobs))


if __name__ == "__main__":
    manifest = Path("raw/depmap.json")
    if not manifest.exists():
        manifest.write_text(
            json.dumps(
                requests.get("https://api.figshare.com/v2/articles/27993248").json()[
                    "files"
                ],
                indent=2,
            )
        )
    files = json.loads(manifest.read_text())
    names = "Model CRISPRScreenMap ScreenSequenceMap AvanaGuideMap KYGuideMap AchillesCommonEssentialControls AchillesNonessentialControls AchillesSequenceQCReport OmicsDefaultModelProfiles OmicsAbsoluteCNSegmentsProfile OmicsSignaturesProfile OmicsProfiles AvanaRawReadcounts KYRawReadcounts CRISPRGeneEffect".split()
    run(
        [
            (x["name"], x["download_url"], x["computed_md5"])
            for name in names
            for x in files
            if x["name"] == name + ".csv"
        ]
    )
