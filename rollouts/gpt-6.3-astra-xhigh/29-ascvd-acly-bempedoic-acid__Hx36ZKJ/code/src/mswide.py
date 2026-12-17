"""Re-read every scan allowing 12 ppm rather than 5, because the 5 ppm XICs are edge-truncated."""

from msraw import *
import pandas as pd
from scipy.ndimage import uniform_filter1d
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

fac = {
    v["raw_data"].replace("-", "_"): v
    for v in json.load(open(R / "mw_factors.json")).values()
}


def run(i):
    z = info[i]
    l = z.compress_size + 30 + len(z.filename)
    dest = R / (z.filename + ".wide.npz")
    if dest.exists():
        return
    inf = inflate64.Inflater()
    raw = []
    for a in range(0, l, step):
        b = (p / f"{i}_{a}.chunk").read_bytes()
        assert len(b) == min(l - a, step)
        raw.append(
            inf.inflate(b if a else b[30 + sum(struct.unpack("<HH", b[26:30])) :])
        )
    r = b"".join(raw)
    del raw
    assert len(r) == z.file_size and zlib.crc32(r) == z.CRC
    assert set(re.findall(rb'msLevel="(.)"', r)) == {b"1"}
    assert set(re.findall(rb'polarity="(.)"', r)) == {b"+"}
    assert set(re.findall(rb'precision="(.+?)"', r)) == {b"32"}
    q = np.load(R / (z.filename + ".npz"))
    rt = q["rt"]
    assert len(rt) == int(re.search(rb'scanCount="(\d+)"', r)[1])
    H = []
    M = []
    for m in re.finditer(rb"<peaks [^>]+>([^<]+)</peaks>", r):
        arr = np.frombuffer(base64.b64decode(m[1]), dtype=">f4").reshape(-1, 2)
        v = arr[:, 0]
        assert (np.diff(v) >= 0).all()
        a = np.searchsorted(v, mz * (1 - 12e-6))
        u = np.searchsorted(v, mz * (1 + 12e-6))
        hh = np.zeros(len(mz))
        mm = hh.copy()
        for j in np.where(a < u)[0]:
            k = a[j] + arr[a[j] : u[j], 1].argmax()
            mm[j], hh[j] = arr[k]
        H.append(hh)
        M.append(mm)
    assert len(H) == len(rt)
    np.savez_compressed(dest, H=H, M=M)
    print("CRC and scan counts verified", i, len(rt), flush=True)


if __name__ == "__main__":
    jobs(run, list(range(25)), 2)
    rows = []
    keys = list(targets)
    for i, z in enumerate(info):
        d = np.load(R / (z.filename + ".wide.npz"))
        q = np.load(R / (z.filename + ".npz"))
        H = d["H"]
        M = d["M"]
        t = q["rt"]
        tx = "BPA" in fac[z.filename]["factors"]
        sm = uniform_filter1d(H, 5, axis=0, mode="constant")
        for j, k in enumerate(keys):
            if k.endswith("_iso"):
                continue
            a = sm[:, j].argmax()
            ix = np.abs(t - t[a]) <= 5
            tot = H[ix, j].sum()
            iso = (
                H[ix, keys.index(k + "_iso")].sum() / tot
                if tot > 0 and not k.endswith("_off")
                else np.nan
            )
            ppm = (
                1e6 * (np.average(M[ix, j], weights=H[ix, j]) / mz[j] - 1)
                if tot > 0
                else np.nan
            )
            rows.append([i, k, tx, sm[a, j], t[a], ppm, iso, sum(H[ix, j] > 0)])
    x = pd.DataFrame(rows, columns="sample ion drug peak rt ppm isotope hits".split())
    x.to_csv(O / "wide.tsv", sep="\t", index=False)
    a = []
    for k, d in x.groupby("ion", sort=False):
        y = d[d.drug]
        v = d[~d.drug]
        a.append(
            [
                k,
                y.peak.median(),
                v.peak.median(),
                y.rt.median(),
                y.ppm.median(),
                y.isotope.median() if y.isotope.notna().any() else None,
                y.hits.median(),
                mannwhitneyu(y.peak, v.peak, method="asymptotic").pvalue,
            ]
        )
    s = pd.DataFrame(a, columns="ion drug vehicle RT ppm ratio hits p".split())
    s["adj"] = multipletests(s.p, method="holm")[1]
    print(s.head(15).round(6).to_string(index=False))
    print("adjusted significant", s[s.adj < 0.05].ion.to_list())
    b = x.query("drug").pivot(index="sample", columns="ion", values="rt")
    print("median abs delta RT H vs NH4", abs(b.parent_H - b.parent_NH4).median())
    print(
        b[["parent_H", "parent_Na", "parent_NH4", "thio_H", "thio_2H"]]
        .round(2)
        .to_string()
    )
