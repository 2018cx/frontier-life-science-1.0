from fetch import *
import json, functools, random
from collections import Counter

raw = {
    f["name"]: f
    for i in ["depmap25", "prism9393293"]
    for f in json.load(open(D / (i + ".json")))["files"]
}
cs = D / "slices"
cs.mkdir(exist_ok=True)


def chunk(name, start, length):
    f = raw[name]
    start = int(max(0, start))
    end = min(start + length - 1, f["size"] - 1)
    tgt = cs / f"{f['id']}_{start}_{end}"
    if tgt.exists():
        return tgt.read_bytes()
    for trial in range(4):
        try:
            r = requests.get(
                f["download_url"],
                headers={"Range": f"bytes={start}-{end}"},
                timeout=(10, 55),
            )
            r.raise_for_status()
            assert (
                r.headers["Content-Range"].startswith(f"bytes {start}-{end}/")
                and len(r.content) == end - start + 1
            ), (r.status_code, len(r.content), r.headers.get("Content-Range"))
            tgt.write_bytes(r.content)
            return r.content
        except Exception as e:
            if trial == 3:
                raise
            time.sleep(1 + random.random())


def parallel(w, its, n=8):
    with cf.ThreadPoolExecutor(n) as ex:
        return list(ex.map(w, its))


def survey(file, step, length=20000):
    def check(start):
        data = chunk(file, start, length).splitlines()[1:-1]
        return (start, len(data), data[0][:42] if data else None)

    for x in parallel(check, range(0, raw[file]["size"], step)):
        print(x, flush=True)


if __name__ == "__main__":
    survey("OmicsSomaticMutations.csv", 16000000)
