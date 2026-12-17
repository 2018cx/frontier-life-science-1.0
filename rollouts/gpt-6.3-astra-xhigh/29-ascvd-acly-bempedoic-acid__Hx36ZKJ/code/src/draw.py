from structure import *
from rdkit.Chem import rdDepictor
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

fig = plt.figure(figsize=(12, 7.1))
fig.text(
    0.03,
    0.937,
    "Which part of the molecule is actually modeled?",
    fontsize=19,
    weight="bold",
    color="#1a3346",
)
fig.text(
    0.03,
    0.887,
    "A common CoA head accounts for every ligand atom placed in 9R90. The two acyl chains differ.",
    fontsize=12,
    color="#395065",
)
ref = model("9r90")
wl = ligand(ref, "A", 1202)
wx = coords(wl)
g = graph("W1K", {a.name for a in wl})
for i, m in enumerate([active, w]):
    m = Chem.Mol(m)
    rdDepictor.Compute2DCoords(m)
    mgraph = nx.Graph()
    for atom in m.GetAtoms():
        mgraph.add_node(atom.GetIdx(), elem=atom.GetSymbol())
    for b in m.GetBonds():
        mgraph.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    mapping = next(
        nx.algorithms.isomorphism.GraphMatcher(
            mgraph, g, node_match=lambda a, b: a["elem"] == b["elem"]
        ).subgraph_isomorphisms_iter()
    )
    s = next(a for a in m.GetAtoms() if a.GetSymbol() == "S")
    c, _, _ = m.GetSubstructMatch(Chem.MolFromSmarts("C(=O)S"))
    mgraph.remove_edge(c, s.GetIdx())
    acyl = nx.node_connected_component(mgraph, c)
    print("highlighted", i, len(mapping), len(acyl))
    co = {a: (0.53, 0.84, 0.80) for a in mapping}
    co.update({a: (1.0, 0.81, 0.57) for a in acyl})
    cb = {
        b.GetIdx(): co[b.GetBeginAtomIdx()]
        for b in m.GetBonds()
        if b.GetBeginAtomIdx() in co and b.GetEndAtomIdx() in co
    }
    ax = fig.add_axes([0.015, 0.47 - i * 0.40, 0.63, 0.34])
    pos = m.GetConformer().GetPositions()[:, :2]
    Chem.Kekulize(m, clearAromaticFlags=True)
    if (
        pos[s.GetIdx(), 0] > pos[list(acyl)[-1], 0]
        and pos[list(acyl), 0].mean() < pos[list(mapping), 0].mean()
    ):
        pos[:, 0] *= -1
    for bd in m.GetBonds():
        k1, k2 = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        xy = pos[[k1, k2]]
        vec = xy[1] - xy[0]
        normal = np.array([-vec[1], vec[0]]) / np.linalg.norm(vec)
        if bd.GetIdx() in cb:
            ax.plot(
                *xy.T, color=cb[bd.GetIdx()], lw=8, solid_capstyle="round", zorder=0
            )
        for delta in ([0] if bd.GetBondTypeAsDouble() == 1 else [-0.09, 0.09]):
            ax.plot(*(xy + normal * delta).T, c="#25384b", lw=1.0, zorder=2)
    for atom in m.GetAtoms():
        k = atom.GetIdx()
        e = atom.GetSymbol()
        if e != "C":
            ax.text(
                *pos[k],
                e
                + (
                    "H"
                    if atom.GetTotalNumHs() == 1
                    else "H₂" if atom.GetTotalNumHs() == 2 else ""
                ),
                ha="center",
                va="center",
                fontsize=7.5,
                color={"N": "#2d54b6", "O": "#a52733", "S": "#957900", "P": "#62536b"}[
                    e
                ],
                weight="bold",
                bbox=dict(fc=co.get(k, "white"), ec="none", pad=0.01),
                zorder=5
            )
    ax.set_aspect("equal")
    ax.margins(0.04, 0.08)
    ax.axis("off")
    fig.text(
        0.03,
        0.81 - i * 0.40,
        [
            "Constructed bempedoyl-CoA  ·  hypothesis",
            "W1K  ·  complete dictionary graph, not complete coordinates",
        ][i],
        size=11,
        color="#1a3346",
        weight="bold",
    )
fig.text(
    0.03,
    0.035,
    "Teal: 31-atom head     /     Black: remaining CoA     /     Orange: acyl group   •   Connectivity only",
    color="#395065",
    size=10,
)
# projected map: mean z for each modeled atom and for extrapolated CoA continuation
ax = fig.add_axes([0.70, 0.21, 0.268, 0.52])
q = np.load(O / "local_map.npz")
from scipy.ndimage import map_coordinates

z = pd.read_table(O / "density.tsv").z.to_numpy()
data = [z]
for pid, num in [("6uuz", 1201), ("6uv5", 1201)]:
    m = model(pid)
    l = ligand(m, "A", num)
    t, _, _ = align(m, ref, l, wx)
    y = t(coords(l))
    keep = (cKDTree(protein(ref)[0]).query(y)[0] > 2.5) & (
        cKDTree(wx).query(y)[0] > 2.5
    )
    v = y[31:][keep[31:]]
    z = (
        map_coordinates(q["data"], (v / q["spacing"] - q["start"]).T, order=1)
        - q["mean"]
    ) / q["sd"]
    data.append(z)
    print(pid, "n,med", len(z), np.median(z))
for i, v in enumerate(data):
    col = ["#09857e", "#9d5f27", "#9d5f27"][i]
    ax.scatter(
        i + np.random.default_rng(i).uniform(-0.16, 0.16, len(v)),
        v,
        c=col,
        s=25,
        alpha=0.72,
        edgecolor="none",
    )
    ax.plot([i - 0.26, i + 0.26], [np.median(v)] * 2, lw=2, color="#1a3346")
ax.set_xticks([0, 1, 2], ["W1K\nmodeled", "6UUZ\nprojected", "6UV5\nprojected"])
ax.set_ylabel("Density at atom center (map SD)")
ax.set_title("EMD-53847", loc="center", size=12, pad=15, color="#1a3346", weight="bold")
ax.grid(axis="y", alpha=0.25)
ax.set_axisbelow(True)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(length=0)
fig.text(
    0.68,
    0.065,
    "Black bars: medians. Projections sample unmodeled\ncontinuations from other structures, not observed\nW1K atoms.",
    fontsize=9,
    color="#395065",
)
fig.savefig(O / "anchor.png", dpi=180)
