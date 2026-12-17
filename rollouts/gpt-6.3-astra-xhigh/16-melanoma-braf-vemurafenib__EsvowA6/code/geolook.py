from fetch import *
import gzip, csv, json, io
from collections import Counter


def geo(n):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{n//1000}nnn/GSE{n}/matrix/GSE{n}_series_matrix.txt.gz"


def check(n):
    file = L / f"GSE{n}.labels"
    if file.exists():
        return file.read_text()
    try:
        with requests.get(geo(n), stream=True, timeout=22) as r:
            if not r.ok:
                return str(n) + " " + str(r.status_code)
            v = []
            for line in gzip.GzipFile(fileobj=r.raw):
                if line.startswith(b"!series_matrix_table_begin"):
                    break
                if not line.startswith(
                    (
                        b"!Sample_title",
                        b"!Sample_source_name_ch1",
                        b"!Sample_characteristics_ch1",
                    )
                ):
                    continue
                row = next(csv.reader([line.decode(errors="replace")], delimiter="\t"))
                u = list(dict.fromkeys(row[1:]))
                v.append(" ".join(u[:5])[:120])
            res = str(n) + " " + "; ".join(v)
            file.write_text(res)
            return res
    except Exception as e:
        return str(n) + " " + str(e)[:50]


if __name__ == "__main__":
    ns = list(
        dict.fromkeys(
            int(i) - 200000000
            for j in sys.argv[1:]
            for i in json.load(open(D / ("geo" + j + ".json")))["esearchresult"][
                "idlist"
            ]
        )
    )
    with cf.ThreadPoolExecutor(3) as ex:
        for a in ex.map(check, ns):
            print(a[:260], flush=True)
