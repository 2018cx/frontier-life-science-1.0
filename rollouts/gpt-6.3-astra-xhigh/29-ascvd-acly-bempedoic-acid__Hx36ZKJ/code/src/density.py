from structure import *
from scipy.spatial.transform import Rotation
from mapget import size, span, p
import hashlib

rng = np.random.default_rng(174)
if (
    not (R / "emd_53847.map.gz").exists()
    or (R / "emd_53847.map.gz").stat().st_size != size
):
    with open(R / "emd_53847.map.gz", "wb") as out:
        for i in range(0, size, span):
            out.write((p / str(i)).read_bytes())
# gzip CRC check
with gzip.open(R / "emd_53847.map.gz") as stream:
    print(
        "uncompressed map bytes",
        sum(len(chunk) for chunk in iter(lambda: stream.read(1024**2), b"")),
    )
mp = gemmi.read_ccp4_map(str(R / "emd_53847.map.gz"), setup=True).grid
ar = np.array(mp, copy=False)
mu = ar.mean()
sig = ar.std()
print("grid", ar.shape, "mean,sd", mu, sig)


def density(x):
    return (mp.interpolate_position_array(np.array(x, dtype="float64")) - mu) / sig


m = model("9r90")
w = ligand(m, "A", 1202)
wx = coords(w)
prot, _ = protein(m)
ptree = cKDTree(prot)
for name, x in [
    ("W1K", wx),
    ("ADP", coords(ligand(m, "A", 1201))),
    ("nearby protein", prot[cKDTree(wx).query(prot)[0] < 5]),
]:
    vals = density(x)
    print(
        name,
        "n, median,mean,10-90% z",
        len(x),
        np.median(vals),
        vals.mean(),
        np.percentile(vals, [10, 90]),
    )
    if name == "nearby protein":
        continue
    cen = x.mean(0)
    rot = Rotation.random(2000, random_state=rng)
    sets = np.einsum("nij,kj->nki", rot.as_matrix(), x - cen) + cen
    ctl = density(sets.reshape(-1, 3)).reshape(len(sets), -1).mean(1)
    print(
        "rotated controls means med,95%,max",
        np.percentile(ctl, [50, 95, 100]),
        "as high as actual",
        sum(ctl >= vals.mean()),
    )
    if name == "W1K":
        pd.DataFrame({"atom": [a.name for a in w], "z": vals}).to_csv(
            O / "density.tsv", sep="\t", index=False
        )
# look *only* at the projected native CoA continuation outside the modeled head
for pid, num in [("6uuz", 1201), ("6uv5", 1201)]:
    q = model(pid)
    coa = ligand(q, "A", num)
    t, n, r = align(q, m, coa, wx)
    y = t(coords(coa))
    keep = (ptree.query(y)[0] > 2.5) & (cKDTree(wx).query(y)[0] > 2.5)
    print(
        "projection",
        pid,
        "full CoA past atom 31 N, z median, closest sulfur z",
        keep[31:].sum(),
        np.median(density(y[31:][keep[31:]])),
        density(y[[47]]),
    )
    print("CA projection head mean z", density(y[:31]).mean())
# local extract for inspection and exact reproduction of density sampling
ix = np.floor(wx.min(0) / mp.spacing - 30).astype(int)
end = np.ceil(wx.max(0) / mp.spacing + 30).astype(int)
np.savez_compressed(
    O / "local_map.npz",
    data=ar[tuple(slice(i, j) for i, j in zip(ix, end))],
    start=ix,
    spacing=mp.spacing,
    mean=mu,
    sd=sig,
)
