from index import *
import gzip, struct, zlib


# TBI linear index (16kbp tiles) to bound BGZF ranges on coordinate-sorted files; pad both sides and verify span.
def offsets(i):
    f = gzip.open(raw / (i + ".tbi"), "rb")
    assert f.read(4) == b"TBI\1"
    unpack = lambda fmt: struct.unpack("<" + fmt, f.read(struct.calcsize("<" + fmt)))
    n, _, _, _, _, _, _, l = unpack("8i")
    names = f.read(l).decode().strip("\0").split("\0")
    look = {}
    for c in names:
        for _ in range(unpack("i")[0]):
            b, nc = unpack("Ii")
            f.read(nc * 16)
        k = unpack("i")[0]
        look[c] = [x >> 16 for x in unpack(f"{k}Q")]
    return look


def byte(i, x, y):
    p = raw / f"{i}.{x}.{y}.bgz"
    if not p.exists():
        for a in range(3):
            try:
                r = requests.get(
                    link(i), headers={"Range": f"bytes={x}-{y}"}, timeout=40
                )
                assert r.status_code == 206 and len(r.content) == y + 1 - x, (
                    r.status_code,
                    len(r.content),
                )
                p.write_bytes(r.content)
                break
            except Exception as e:
                if a == 2:
                    raise
        with open("/app/analysis/logs/urls.tsv", "a") as o:
            o.write(f"{p.name}\t{link(i)}\t{x}-{y}\n")
    data = p.read_bytes()
    out = []
    while len(data) > 18:
        assert data[:2] == b"\x1f\x8b"
        n = struct.unpack("<H", data[16:18])[0] + 1
        if n > len(data):
            break
        out.append(gzip.decompress(data[:n]))
        data = data[n:]
    return b"".join(out).splitlines()[1:-1] if x else b"".join(out).splitlines()[:1]


intervals = {
    "SLC5A2": ("16", 31483002, 31490860),
    "TTN": ("2", 178525000, 178807500),
    "BAG3": ("10", 119651000, 119688000),
    "SLC5A1": ("22", 32090000, 32170000),
}


def run(t):
    i, g = t
    c, a, b = intervals[g]
    a -= 500000
    b += 500000
    off = offsets(i)[c]
    x = off[(a >> 14) - 6]
    y = off[(b >> 14) + 6] + 131072
    data = byte(i, x, y)
    h = byte(i, 0, 65535)[0]
    cols = h.decode().split("\t")
    col = cols.index("base_pair_location")
    chrcol = cols.index("chromosome")
    loc = [
        (int(q[col]), l) for l in data if (q := l.split(b"\t"))[chrcol].decode() == c
    ]
    assert loc[0][0] < a and loc[-1][0] > b, (loc[0][0], loc[-1][0])
    keep = [l for pos, l in loc if a <= pos <= b]
    (raw / f"{i}.{g}.tsv").write_bytes(b"\n".join([h] + keep) + b"\n")
    print(i, g, len(keep), h[:230], keep[0][:140], flush=True)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(4) as ex:
        fut = [ex.submit(run, (i, g)) for i in sys.argv[1:] for g in intervals]
        for z in cf.as_completed(fut):
            if z.exception():
                print("failure", repr(z.exception()))
