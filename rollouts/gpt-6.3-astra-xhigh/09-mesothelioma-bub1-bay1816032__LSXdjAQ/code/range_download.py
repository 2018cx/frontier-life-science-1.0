from download import *
import random

files = json.loads(Path("raw/depmap.json").read_text())
target = [
    x for x in files if x["name"] in ["AvanaRawReadcounts.csv", "CRISPRGeneEffect.csv"]
]
Path("chunks").mkdir(exist_ok=True)
step = 5000000


def partial(arg):
    x, a = arg
    b = min(a + step, x["size"]) - 1
    fname = Path("chunks") / (str(x["id"]) + "_" + str(a))
    if fname.exists():
        return
    for it in range(5):
        try:
            r = requests.get(
                x["download_url"], headers={"Range": f"bytes={a}-{b}"}, timeout=75
            )
            assert (
                r.status_code == 206
                and len(r.content) == b - a + 1
                and r.headers["content-range"].startswith(f"bytes {a}-{b}/")
            ), (r.status_code, len(r.content))
            fname.write_bytes(r.content)
            break
        except Exception as e:
            print(x["id"], a, repr(e), flush=True)
            time.sleep(2 + it)


work = [(x, a) for x in target for a in range(0, x["size"], step)]
random.Random(123).shuffle(work)
with cf.ThreadPoolExecutor(12) as t:
    for i, _ in enumerate(t.map(partial, work)):
        if i % 25 == 0:
            print(i, len(work), flush=True)
for x in target:
    p = Path("raw") / x["name"]
    tmp = p.with_suffix(".combined")
    if p.exists():
        continue
    with tmp.open("wb") as fout:
        for a in range(0, x["size"], step):
            fout.write((Path("chunks") / (str(x["id"]) + "_" + str(a))).read_bytes())
    digest = hashlib.file_digest(tmp.open("rb"), "md5").hexdigest()
    print(x["name"], digest, flush=True)
    assert digest == x["computed_md5"]
    tmp.rename(p)
