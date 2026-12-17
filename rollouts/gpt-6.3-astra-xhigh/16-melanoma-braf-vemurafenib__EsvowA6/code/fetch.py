import requests, sys, concurrent.futures as cf, os, pathlib, time

D = pathlib.Path("/app/data/raw")
A = pathlib.Path("/app/analysis")
L = A / "logs"


def get(kv):
    k, url = kv
    path = D / k
    if path.is_file():
        return f"{k} cached {path.stat().st_size}"
    try:
        with requests.get(url, timeout=(12, 65), stream=True) as r:
            if not r.ok:
                return f"{k} {r.status_code} {r.text[:120]}"
            tmp = path.with_suffix(path.suffix + ".partial")
            with tmp.open("wb") as f:
                for b in r.iter_content(1024 * 128):
                    f.write(b)
            tmp.rename(path)
            with open(L / "sources.tsv", "a") as f:
                print(k, path.stat().st_size, url, sep="\t", file=f)
            return f'{k} {path.stat().st_size} {path.open("rb").read(36)!r}'
    except Exception as e:
        return f"{k} {str(e)[:155]}"


def many(d, n=8):
    with cf.ThreadPoolExecutor(n) as ex:
        for f in cf.as_completed([ex.submit(get, kv) for kv in d.items()]):
            print(f.result(), flush=True)


if __name__ == "__main__":
    many(dict(s.strip().split(maxsplit=1) for s in sys.stdin if s.strip()))
