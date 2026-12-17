from fetch import *
import random, os

registry = {
    f["name"].split(".")[0]: f
    for art in [27993248, 9393293, 6025238]
    for f in json.load(open(raw / f"{art}.json"))["files"]
}
registry["gdsc_raw"] = dict(
    name="gdsc_raw.csv",
    size=2112924313,
    download_url="https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv",
    computed_md5=None,
)


def get(task):
    key, lo, hi = task
    f = registry[key]
    out = raw / (f["name"] + ".chunks")
    out.mkdir(exist_ok=True)
    part = out / str(lo)
    need = hi - lo
    if part.exists() and part.stat().st_size == need:
        return
    for n in range(5):
        try:
            t = time.time()
            r = requests.get(
                f["download_url"],
                headers={"Range": f"bytes={lo}-{hi-1}"},
                timeout=50,
                stream=True,
            )
            assert r.status_code == 206 and r.headers.get(
                "Content-Range", ""
            ).startswith(f"bytes {lo}-{hi-1}/"), (
                r.status_code,
                r.headers.get("Content-Range"),
            )
            blob = r.content
            assert len(blob) == need
            part.write_bytes(blob)
            if lo % 20000000 == 0:
                print(key, lo, round(time.time() - t, 1), flush=True)
            return
        except Exception as e:
            if n > 1:
                print(key, lo, str(e)[:60], flush=True)
            time.sleep(n + 1)
    raise RuntimeError(task)


def combine(key):
    f = registry[key]
    out = raw / f["name"]
    dig = hashlib.md5()
    with open(str(out) + ".joining", "wb") as o:
        for part in sorted(
            (raw / (out.name + ".chunks")).iterdir(), key=lambda p: int(p.name)
        ):
            assert o.tell() == int(part.name)
            b = part.read_bytes()
            o.write(b)
            dig.update(b)
        assert o.tell() == f["size"]
    assert f["computed_md5"] in (None, dig.hexdigest())
    os.replace(str(out) + ".joining", out)
    print("verified", key, dig.hexdigest(), flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(int(sys.argv[1])) as p:
        queue = {}
        for key in sys.argv[2:]:
            f = registry[key]
            size = f["size"]
            chunk = 2000000
            if not (raw / f["name"]).exists():
                queue[key] = [
                    p.submit(get, (key, i, min(i + chunk, size)))
                    for i in range(0, size, chunk)
                ]
        for key, batch in queue.items():
            for t in batch:
                t.result()
            combine(key)
