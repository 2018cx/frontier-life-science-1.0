import requests, sys, concurrent.futures as cf, os, pathlib, time, re

raw = pathlib.Path("/app/data/raw")


def get(t):
    name, url = t
    try:
        p = raw / name
        if not p.exists():
            r = requests.get(url, stream=True, timeout=65)
            if not r.ok:
                return f"{name} {r.status_code} {next(r.iter_content(140), b'')!r}"
            with open(str(p) + ".tmp", "wb") as f:
                for c in r.iter_content(1024 * 512):
                    f.write(c)
            os.rename(str(p) + ".tmp", p)
            with open("/app/analysis/logs/urls.tsv", "a") as f:
                f.write(f"{name}\t{url}\t{p.stat().st_size}\n")
        return f"{name} {p.stat().st_size}"
    except Exception as e:
        return str(t) + str(e)


def batch(jobs, n=6):
    with cf.ThreadPoolExecutor(n) as ex:
        for future in cf.as_completed(ex.submit(get, t) for t in jobs):
            print(future.result(), flush=True)


if __name__ == "__main__":
    batch([l.strip().split() for l in sys.stdin if l.strip()])
