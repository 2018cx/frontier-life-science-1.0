from structure import *
import matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D

mpl.rcParams.update(
    {
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "text.color": "#182e42",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 10,
    }
)
fig, axs = plt.subplots(2, 1, figsize=(10.8, 8.4))
fig.subplots_adjust(left=0.03, right=0.98, hspace=0.31, top=0.830, bottom=0.115)
fig.text(
    0.048,
    0.94,
    "BAY-1816032 occupies the BUB1 nucleotide pocket",
    weight="bold",
    fontsize=18,
)
fig.text(
    0.048,
    0.898,
    "6F7B chain A  •  X-ray diffraction  •  2.00 Å  •  CVQ compared with ADP in 4R8Q chain A",
    fontsize=11,
    color="#526576",
)
# Reproduce the 4R8Q local superposition and project along the least variable ligand axis.
st = g.read_structure("raw/4r8q.cif")
c = st[0]["A"]
ad = heavy(next(q for q in c if q.name == "ADP"))
cb = calphas(c)
ids = sorted(
    n
    for n in ca.keys() & cb.keys()
    if np.linalg.norm(L - np.array(list(ca[n].pos)), axis=1).min() < 10
)
x = xyz([ca[n] for n in ids])
y = xyz([cb[n] for n in ids])
R, _ = Rotation.align_vectors(x - x.mean(0), y - y.mean(0))
AD = R.apply(xyz(ad) - y.mean(0)) + x.mean(0)
_, _, axes = np.linalg.svd(L - L.mean(0))
C = L.mean(0)
rL = (L - C) @ axes.T
rA = (AD - C) @ axes.T
bonds = pd.DataFrame(ccd.get_mmcif_category("_chem_comp_bond."))
ligbonds = [
    (i, j)
    for i, aa in enumerate(la)
    for j, bb in enumerate(la)
    if (aa.name, bb.name) in set(zip(bonds.atom_id_1, bonds.atom_id_2))
]
adbonds = [(i, j) for i, j in zip(*np.where(np.triu(cdist(AD, AD) < 1.85, 1)))]
print("ligand, ADP drawn bonds", len(ligbonds), len(adbonds))
teal = "#006f66"
orange = "#d45a26"
dark = "#193c58"
blue = "#676ed6"
for k, a in enumerate(axs):
    z = np.vstack([rL, rA]) if k else rL
    x0, y0 = z[:, :2].min(0) - 1.4
    x1, y1 = z[:, :2].max(0) + 1.4
    a.set_aspect("equal")
    a.set_xlim(x0, x1)
    a.set_ylim(y0, y1)
    a.axis("off")
    if k == 0:
        a.set_title("A   Difference density after removing the drug")
        xx = np.arange(x0, x1, 0.075)
        yy = np.arange(y0, y1, 0.075)
        zz = np.arange(rL[:, 2].min() - 0.8, rL[:, 2].max() + 0.8, 0.12)
        u = np.stack(np.meshgrid(xx, yy, zz, indexing="xy"), axis=-1)
        mp = omit.interpolate_position_array(
            np.ascontiguousarray(u.reshape(-1, 3) @ axes + C)
        ).reshape(u.shape[:-1])
        val = mp.max(axis=-1)
        a.contourf(
            xx,
            yy,
            val,
            levels=[3, 4.5, 6, 15],
            colors=["#dfecfa", "#c1d8f6", "#96bbed"],
        )
        a.contour(
            xx,
            yy,
            val,
            levels=[3, 4.5, 6],
            colors=["#85a6db", "#6b93cf", "#4e7db9"],
            linewidths=[0.7, 0.6, 0.6],
        )
    else:
        a.set_title("B   ADP superposed by protein coordinates")
    for pts, edges, color in (
        [(rL, ligbonds, teal)]
        if not k
        else [(rL, ligbonds, teal), (rA, adbonds, orange)]
    ):
        for i, j in edges:
            a.plot(
                *pts[[i, j], :2].T,
                color=color,
                linewidth=2.1,
                alpha=0.91,
                zorder=3,
                solid_capstyle="round",
            )
        a.scatter(*pts[:, :2].T, s=31, lw=0.45, edgecolor="white", c=color, zorder=4)
    a.plot([x0 + 0.15, x0 + 2.15], [y0 + 0.25, y0 + 0.25], color=dark, lw=1.6)
    a.text(x0 + 1.15, y0 + 0.55, "2 Å", ha="center", fontsize=9)
    if k == 1:
        a.legend(
            handles=[
                Line2D([0], [0], color=teal, marker="o", label="BAY-1816032"),
                Line2D([0], [0], color=orange, marker="o", label="ADP"),
            ],
            loc="upper center",
            bbox_to_anchor=(0.55, 0.02),
            frameon=False,
            ncol=2,
            fontsize=9,
        )
fig.text(
    0.048,
    0.026,
    "A: maximum through the ligand slab, contours at 3, 4.5 and 6 map SD.  B: 2D projection; overlap counts use 3D distances.",
    fontsize=9,
    color="#526576",
)
fig.savefig("../proof/pocket.png", dpi=180)
fig.savefig("/tmp/pocket.png", dpi=95)
