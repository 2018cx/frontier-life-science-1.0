import requests as rq, re, time, gzip, sys, pathlib, concurrent.futures as cf, io, os, csv
from pathlib import Path

base = Path(__file__).resolve().parent
raw = base / "raw"
raw.mkdir(exist_ok=True)


def get(url, **kw):
    for i in range(4):
        try:
            r = rq.get(url, timeout=80, **kw)
            r.raise_for_status()
            return r
        except Exception as exc:
            if i == 3 or "404" in str(exc):
                raise
            time.sleep(1 + i)


def listing(g, cat="matrix"):
    url = (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/"
        + g[:-3]
        + "nnn/"
        + g
        + "/"
        + cat
        + "/"
    )
    page = get(url).text
    return [
        (url + f, s)
        for f, s in re.findall('href="(' + g + '[^"/]+)".*?  ([0-9.]+[KMG]?) *\n', page)
    ]


def download(pair):
    url, size = pair
    f = raw / url.split("/")[-1]
    if not f.exists():
        data = get(url).content
        f.write_bytes(data)
    return f


def inspect(f):
    lines = [str(f.name)]
    with gzip.open(f, "rt", errors="ignore") as fp:
        for line in fp:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                k, *v = next(csv.reader([line], delimiter="\t"))
                k = k[8:]
                vv = list(dict.fromkeys(v))
                n = len(vv)
                if k in [
                    "platform_id",
                    "geo_accession",
                    "source_name_ch1",
                    "title",
                    "characteristics_ch1",
                    "data_processing",
                    "description",
                    "treatment_protocol_ch1",
                ]:
                    lines.append(f"{k} [{n}] " + " | ".join(vv[:4])[:280])
    print("\n".join(lines), flush=True)


def search(term):
    p = {
        "db": "gds",
        "term": f"({term}) AND gse[ETYP]",
        "retmode": "json",
        "retmax": 150,
    }
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    ids = get(url + "esearch.fcgi", params=p).json()["esearchresult"]["idlist"]
    time.sleep(0.4)
    print(term, len(ids), flush=True)
    if not ids:
        return
    for i in range(0, len(ids), 30):
        d = get(
            url + "esummary.fcgi",
            params={"db": "gds", "id": ",".join(ids[i : i + 30]), "retmode": "json"},
        ).json()["result"]
        time.sleep(0.4)
        for id in d["uids"]:
            x = d[id]
            print(
                x["accession"],
                x["n_samples"],
                x["taxon"][:15],
                x["title"][:135],
                flush=True,
            )


def run(g):
    try:
        for p in listing(g):
            inspect(download(p))
    except Exception as e:
        print(g, e, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "search":
        for t in sys.argv[2:]:
            search(t)
    elif sys.argv[1] == "list":
        for g in sys.argv[2:]:
            print(listing(g, "suppl"), flush=True)
    else:
        with cf.ThreadPoolExecutor(5) as pool:
            list(pool.map(run, sys.argv[1:]))
