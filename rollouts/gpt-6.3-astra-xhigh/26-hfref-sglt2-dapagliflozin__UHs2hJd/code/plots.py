from structure import *
from matplotlib import pyplot as plt
import matplotlib as mpl
from matplotlib.ticker import MaxNLocator
from scipy.ndimage import map_coordinates
import mrcfile

blue = "#23548b"
orange = "#bc4d20"
teal = "#00796c"
ink = "#182d43"
muted = "#50677a"
dir = out.parent / "figures"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#c1ccd6",
        "axes.labelcolor": ink,
        "axes.titlecolor": ink,
        "text.color": ink,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.titleweight": "bold",
        "axes.titlepad": 11,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": "#e7ebef",
        "grid.linewidth": 0.7,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)
f, axes = plt.subplots(
    1,
    3,
    figsize=(12, 3.6),
    gridspec_kw={"width_ratios": [0.9, 1.05, 1.55]},
    layout="constrained",
)
rng = np.random.default_rng(33)
a = axes[0]
d = (
    pd.read_table(out / "gtex_donors.tsv", index_col=[0, 1])
    .SLC5A2.unstack(0)[["heart_left_ventricle", "kidney_cortex"]]
    .dropna()
)
a.set_yscale("symlog", linthresh=0.01)
a.plot([0, 1], d.values.T, c="#abc0d0", lw=0.6, alpha=0.65)
a.scatter(
    np.repeat([0, 1], len(d)),
    d.values.T.flatten(),
    s=8,
    color=np.repeat([blue, teal], len(d)),
)
a.set_xticks([0, 1], ["LV", "Cortex"])
a.set_xlim(-0.3, 1.3)
a.set_yticks([0, 0.01, 0.1, 1, 10, 100], ["0", "0.01", "0.1", "1", "10", "100"])
a.set_ylabel("SLC5A2 RNA (TPM)")
a.set_title("A   Matched tissues", loc="left")
a.grid(axis="x", visible=False)
a = axes[1]
d = pd.read_table(out / "heart135.tsv")
d = d[d.label != "excluded"]
a.set_yscale("symlog", linthresh=1)
for i, g in enumerate(["SLC5A2", "SLC5A1", "NPPB"]):
    for j, (k, c) in enumerate([("donor", blue), ("HFrEF", orange)]):
        by = d[d.label == k][g]
        x = i + (j - 0.5) * 0.34
        a.scatter(
            x + rng.uniform(-0.1, 0.1, len(by)),
            by,
            s=12,
            alpha=0.75,
            c=c,
            edgecolors="none",
            label=k if i == 0 else None,
        )
        a.plot([x - 0.12, x + 0.12], [by.median()] * 2, lw=2, c=ink)
a.grid(axis="x", visible=False)
a.legend(frameon=False, loc="upper left", fontsize=9)
a.set_xticks(range(3), ["SLC5A2", "SLC5A1", "NPPB"])
a.set_yticks([0, 1, 10, 100, 1000], ["0", "1", "10", "100", "1k"])
a.set_ylabel("LV transcript sum (FPKM)")
a.set_title("B   EF-defined cases", loc="left")
a.set_ylim(-0.25, 1800)
a = axes[2]
x = pd.read_table(raw / "GCST90654628.SLC5A2.tsv")
q = pd.read_table(raw / "ciseqtl.tsv")
q = q[q.position.between(30983002, 31990860)]
a.scatter(
    q.position / 1e6,
    -np.log10(q.pvalue),
    s=7,
    color=teal,
    alpha=0.47,
    lw=0,
    label="Kidney cis-eQTL",
)
a.scatter(
    x.base_pair_location / 1e6,
    -np.log10(x.p_value),
    s=7,
    color=orange,
    alpha=0.6,
    lw=0,
    label="HFrEF GWAS",
)
a.set_xlim(30.98, 32)
a.set_ylim(0, 5.2)
a.axvspan(31.483002, 31.49086, color=ink, alpha=0.6)
a.text(31.50, 4.35, "SLC5A2", fontsize=9)
a.legend(loc="upper left", frameon=False, fontsize=8, markerscale=2)
a.set_title("C   Regional association", loc="left")
a.set_ylabel("−log₁₀ P")
a.set_xlabel("Chromosome 16 (GRCh38, Mb)")
f.savefig(dir / "disease.png", dpi=180)
plt.close(f)
# Full rectangular slab, no ligand mask; transverse coordinate by PCA. Each pixel is max density across the slab.
_, _, B = np.linalg.svd(L - L.mean(0), full_matrices=False)
B[0] *= np.sign((L[~sugar].mean(0) - S) @ B[0])
D = (L - L.mean(0)) @ B.T
print("PCA atom bounds", D.min(0), D.max(0))
u = np.arange(-9.0, 9.0, 0.09)
v = np.arange(-4.5, 4.5, 0.09)
w = np.arange(-2.7, 2.71, 0.18)
U, V, W = np.meshgrid(u, v, w)
pixels = np.stack((U, V, W), 3) @ B + L.mean(0)
mol = checklig("LE6", "8hez")
fig, axes = plt.subplots(1, 2, figsize=(11, 3.1), layout="constrained")
for a, i in zip(axes, [1, 2]):
    with mrcfile.open(raw / f"h{i}.map.gz") as mm:
        rho = mm.data.copy().transpose(2, 1, 0)
        rho = (rho - rho.mean()) / rho.std()
        vg = float(mm.voxel_size.x)
    slab = map_coordinates(rho, np.moveaxis(pixels / vg, 3, 0), order=1)
    mip = slab.max(2)
    print("half", i, "min,max", mip.min(), mip.max())
    a.grid(False)
    a.imshow(
        mip,
        origin="lower",
        extent=[u.min(), u.max(), v.min(), v.max()],
        cmap="Blues",
        vmin=0.3,
        vmax=9,
    )
    a.set_yticks([])
    a.set_xticks([])
    a.set_title(f"EMD-34705    /    Half-map {i}", loc="left")
    a.spines["bottom"].set_visible(False)
    for b in mol.GetBonds():
        xy = D[[b.GetBeginAtomIdx(), b.GetEndAtomIdx()], :2].T
        a.plot(*xy, lw=3, c="white")
        a.plot(*xy, lw=1.4, c=ink)
    for j, at in enumerate(l):
        a.scatter(
            *D[j, :2],
            c={"C": ink, "O": "#ef502a", "Cl": "#00a35c"}[at.element.name],
            s=24 if at.element.name == "C" else 45,
            zorder=5,
            edgecolor="white",
            lw=0.7,
        )
    a.plot([5.9, 7.9], [-3.6, -3.6], color=ink, lw=2)
    a.text(
        6.9,
        -3.3,
        "2 Å",
        ha="center",
        va="bottom",
        fontsize=9,
        bbox=dict(fc="white", ec="none", pad=1, alpha=0.8),
    )
fig.savefig(dir / "density.png", dpi=170)
plt.close(fig)
