from get import *
import zipfile, inflate64, base64, re, sys, hashlib
import numpy as np
from rdkit.Chem import Descriptors
from chem import ba, active, coa

url = "https://www.metabolomicsworkbench.org/studydownload/ST003376_rawdata.zip"
size = 1939457002
p = Path("/tmp/aclyMS")
p.mkdir(exist_ok=True)
# offsets via sparse zip with intact end-of-central-directory
if not (R / "ziptail").exists():
    get(url, R / "ziptail", (size - 6002, size - 1))
with open(p / "index.zip", "wb") as f:
    f.seek(size - 6002)
    f.write((R / "ziptail").read_bytes())
info = zipfile.ZipFile(p / "index.zip").infolist()
assert len(info) == 25
# mass models from real input SDFs and constructed thioester
d = {
    "parent": Descriptors.ExactMolWt(ba),
    "thio": Descriptors.ExactMolWt(active),
    "CoA": Descriptors.ExactMolWt(coa),
    "acetyl": Descriptors.ExactMolWt(coa) + 42.010565,
}
adducts = {
    "H": (1.00727647, 1),
    "Na": (22.989218, 1),
    "NH4": (18.033823, 1),
    "2H": (2.01455294, 2),
}
targets = {
    k + "_" + a: (m + v) / z
    for k, m in d.items()
    for a, (v, z) in adducts.items()
    if (m + v) / z >= 200
}
targets.update(
    {n + "_iso": m + 1.003355 / (2 if "2H" in n else 1) for n, m in targets.items()}
)
targets.update({n + "_off": m + 0.075 for n, m in targets.items() if "iso" not in n})
mz = np.array(list(targets.values()))


def chunk(arg):
    i, a, b = arg
    f = p / f"{i}_{a}.chunk"
    s = info[i].header_offset
    for k in range(12):
        start = a + (f.stat().st_size if f.exists() else 0)
        if start == b:
            return
        try:
            with requests.get(
                url,
                headers={"Range": f"bytes={s+start}-{s+b-1}"},
                timeout=(8, 25),
                stream=True,
            ) as res:
                assert res.status_code == 206 and res.headers[
                    "Content-Range"
                ].startswith("bytes %s-" % (s + start))
                with f.open("ab") as out:
                    for u in res.iter_content(65536):
                        out.write(u)
        except Exception:
            time.sleep(1)
    if f.stat().st_size != b - a:
        raise ValueError(arg)


step = 8000000


def extract(i):
    z = info[i]
    l = z.compress_size + 30 + len(z.filename)
    dest = R / (z.filename + ".npz")
    if dest.exists() and np.load(dest)["complete"]:
        return
    inf = inflate64.Inflater()
    raw = []
    for a in range(0, l, step):
        f = p / f"{i}_{a}.chunk"
        if not f.exists() or f.stat().st_size != min(l - a, step):
            break
        b = f.read_bytes()
        raw.append(
            inf.inflate(b if a else b[30 + sum(struct.unpack("<HH", b[26:30])) :])
        )
    if not raw:
        raise ValueError(z.filename)
    r = b"".join(raw)
    done = len(r) == z.file_size
    assert done and zlib.crc32(r) == z.CRC
    t = []
    H = []
    M = []
    tic = []
    pre = []
    for m in re.finditer(
        rb"<scan ([^>]+)>\s*(?:<precursorMz[^>]*>([^<]+)</precursorMz>\s*)?<peaks [^>]+>([^<]+)</peaks>",
        r,
    ):
        hdr, prec, b = m.groups()
        rt = float(re.search(rb'retentionTime="PT([.0-9]+)S', hdr)[1])
        if b'msLevel="1"' not in hdr:
            if prec:
                pre.append([rt, float(prec)])
            continue
        arr = np.frombuffer(base64.b64decode(b), dtype=">f4").reshape(-1, 2)
        assert len(arr) == int(re.search(rb'peaksCount="([0-9]+)', hdr)[1])
        t.append(rt)
        tic.append(arr[:, 1].sum())
        v = arr[:, 0]
        a = np.searchsorted(v, mz * (1 - 5e-6))
        u = np.searchsorted(v, mz * (1 + 5e-6))
        hh = np.zeros(len(mz))
        mm = hh.copy()
        for j in np.where(a < u)[0]:
            k = a[j] + arr[a[j] : u[j], 1].argmax()
            mm[j], hh[j] = arr[k]
        H.append(hh)
        M.append(mm)
    print(i, z.filename, done, len(t), int(t[-1]), len(pre), flush=True)
    np.savez_compressed(dest, rt=t, tic=tic, H=H, M=M, prec=pre, complete=done)


if __name__ == "__main__":
    (O / "mz.json").write_text(json.dumps(targets, indent=2))
    print("targets", targets)
    print("file entries", [(z.filename, z.compress_size) for z in info])
    for start, end in [(0, 100000000)]:
        args = []
        for i, z in enumerate(info):
            l = z.compress_size + 30 + len(z.filename)
            args.extend(
                (i, a, min(a + step, l)) for a in range(start, min(l, end), step)
            )
        jobs(chunk, args, 14)
        jobs(extract, list(range(25)), 2)
