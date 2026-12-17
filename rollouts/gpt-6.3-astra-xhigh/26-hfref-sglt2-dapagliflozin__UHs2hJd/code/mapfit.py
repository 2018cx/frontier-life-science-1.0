from structure import *
import mrcfile
from scipy.ndimage import map_coordinates
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree

with mrcfile.open(raw / "emd.map.gz") as a:
    assert tuple(a.header[k].item() for k in ["mapc", "mapr", "maps"]) == (
        1,
        2,
        3,
    ) and not any(
        list(a.header.origin.item())
        + [a.header[k].item() for k in ["nxstart", "nystart", "nzstart"]]
    )
    v = float(a.voxel_size.x)
    rho = a.data.copy().transpose(2, 1, 0)
print(
    "EMD-34705 grid/voxel/mean/sd/fraction exactly zero",
    rho.shape,
    v,
    rho.mean(),
    rho.std(),
    np.mean(rho == 0),
)
rho = (rho - rho.mean()) / rho.std()
at = lambda a: map_coordinates(rho, (a / v).T, order=1, mode="nearest")
P = np.array([pos(a) for r, a in atoms(m)])
D = at(L)
print(
    "protein atom mean",
    at(P).mean(),
    "all ligand",
    D.mean(),
    D.min(),
    D.max(),
    "min protein-ligand",
    cdist(P, L).min(),
)
print(
    "water & sodium",
    [
        (r.name, r.seqid.num, round(float(at(xyz(r))[0]), 3))
        for c in m
        for r in c
        if r.name in ["HOH", "NA"]
    ],
)
dd = pd.DataFrame(
    {"atom": [a.name for a in l], "part": parts, "map_z": D, "B": [a.b_iso for a in l]}
)
print(dd.round(2).to_string(index=False))
dd.to_csv(out / "density.tsv", sep="\t", index=False)
# same centroid, random rigid orientations, keep fixed native map mask; exclude voxels close to protein. Not independent validation.
rng = np.random.default_rng(159)
rn = Rotation.random(2000, random_state=rng).as_matrix()
poses = (L - L.mean(0)) @ rn + L.mean(0)
Ptree = cKDTree(P)
nearest = Ptree.query(poses)[0]
decoy = at(poses.reshape(-1, 3)).reshape(-1, len(l))
for name, mask in [
    ("all", np.ones(len(l), bool)),
    ("sugar", sugar),
    ("chloroaryl", aryl),
    ("tail", ~(sugar | aryl)),
]:
    av = decoy[:, mask].mean(1)
    print(
        name,
        "n",
        sum(mask),
        "mean",
        D[mask].mean(),
        "rotated median,95th,max",
        np.percentile(av, [50, 95, 100]),
        "rotated >=",
        sum(av >= D[mask].mean()),
    )
# pseudo-density: fixed-width Gaussian at each atom with Z weighting. Test several widths. Use only ligand-side voxels.
xyzv = np.argwhere(rho > -1e9) * v
xyzv = xyzv[(abs(xyzv - L.mean(0)) < 12).all(1)]
DL = cdist(xyzv, L)
DP = Ptree.query(xyzv)[0]
mask = (DL.min(1) <= 2.5) & (DP >= 2.2)
grid = xyzv[mask]
obs = at(grid)
Z = np.array([a.element.atomic_number for a in l])
print("mask voxels", len(obs))
for w in [0.8, 1.0, 1.2]:

    def score(X):
        calc = np.exp(-cdist(grid, X, "sqeuclidean") / (2 * w**2)) @ Z
        return np.corrcoef(obs, calc)[0, 1]

    alt = np.array([score(x) for x in poses])
    print(
        "sigma",
        w,
        "corr",
        score(L),
        "rotation median/95/max",
        np.percentile(alt, [50, 95, 100]),
        "n>=",
        sum(alt >= score(L)),
    )
# shift individual fragments transverse to their long axis for a within-cavity registration test
axis = L[~(sugar | aryl)].mean(0) - S
axis /= np.linalg.norm(axis)
u = np.cross(axis, [1, 0, 0])
u /= np.linalg.norm(u)
w = np.cross(axis, u)
for dis in [1, 2]:
    ds = np.array(
        [
            at(L + dis * (np.cos(a) * u + np.sin(a) * w))
            for a in np.arange(24) * 2 * np.pi / 24
        ]
    )
    print(
        "shift",
        dis,
        "24 directions mean/max",
        ds.mean(),
        ds.mean(1).max(),
        "sugar/tail maxima",
        ds[:, sugar].mean(1).max(),
        ds[:, ~(sugar | aryl)].mean(1).max(),
    )
