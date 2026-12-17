from mapget import *

# Resume interrupted range transfers at the first unreceived byte
pieces = [i for i in range(0, size, span) if not (p / str(i)).exists()]


def fetch(i):
    m = min(i + span, size)
    f = p / (str(i) + ".partial")
    for attempt in range(35):
        s = i + (f.stat().st_size if f.exists() else 0)
        if s == m:
            f.rename(p / str(i))
            print(i, "done")
            return
        try:
            with requests.get(
                url, headers={"Range": f"bytes={s}-{m-1}"}, timeout=(8, 20), stream=True
            ) as res:
                assert res.status_code == 206 and res.headers[
                    "Content-Range"
                ].startswith("bytes %s-" % s)
                with f.open("ab") as o:
                    for b in res.iter_content(16384):
                        o.write(b)
        except Exception:
            time.sleep(1)
    raise ValueError(i)


jobs(fetch, pieces, 4)
