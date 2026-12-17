from pathlib import Path
import requests, sys, hashlib, concurrent.futures as cf, json, time

raw = Path("/app/data/raw")


def download(name, url, expected=None):
    out = raw / name
    if out.exists() and (
        not expected or hashlib.md5(out.read_bytes()).hexdigest() == expected
    ):
        return
    try:
        with requests.get(url, stream=True, timeout=90) as r:
            r.raise_for_status()
            dig = hashlib.md5()
            print(name, "start", r.headers.get("content-length"), flush=True)
            with out.with_suffix(out.suffix + ".part").open("wb") as o:
                for chunk in r.iter_content(1024 * 256):
                    o.write(chunk)
                    dig.update(chunk)
            if expected and expected != dig.hexdigest():
                raise ValueError(f"{dig.hexdigest()} != {expected}")
            o.name.rename(out) if isinstance(o.name, Path) else Path(o.name).rename(out)
            print(name, out.stat().st_size, dig.hexdigest(), flush=True)
    except Exception as e:
        print(name, str(e)[:125], flush=True)


def run(jobs, workers=7):
    with cf.ThreadPoolExecutor(workers) as p:
        list(p.map(lambda args: download(*args), jobs))


if __name__ == "__main__":
    ids = [27993248, 9393293]
    jobs = []
    for art in ids:
        name = f"{art}.json"
        download(name, f"https://api.figshare.com/v2/articles/{art}")
        for f in json.load(open(raw / name))["files"]:
            if f["name"].split(".")[0] in sys.argv:
                jobs.append((f["name"], f["download_url"], f["computed_md5"]))
    run(jobs)
