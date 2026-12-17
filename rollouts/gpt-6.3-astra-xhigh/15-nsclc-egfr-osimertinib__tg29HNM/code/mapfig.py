from common import *
from omit import omit
import gemmi as g, matplotlib.pyplot as plt

fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.9), layout="constrained")
for ax, (p, title) in zip(
    axs, [("6JWL", "L858R"), ("4ZAU", "Wild type"), ("6JXT", "E865A / E866A / K867A")]
):
    st = g.read_structure(str(raw / (p + ".cif")))
    mt = g.read_mtz_file(str(raw / (p + ".mtz")))
    grid, n, res = omit(st, mt)
    c = st[0]["A"]
    lig = c["1101"][0]
    sg = np.array(c["797"][0]["SG"][0].pos.tolist())
    c9 = np.array(lig["C9"][0].pos.tolist())
    c8 = np.array(lig["C8"][0].pos.tolist())
    u = c9 - sg
    d = np.linalg.norm(u)
    u /= d
    v = c8 - c9
    v -= np.dot(v, u) * u
    v /= np.linalg.norm(v)
    origin = (sg + c9) / 2
    tx = np.linspace(-3.5, 3.5, 180)
    ty = np.linspace(-2.9, 4.1, 180)
    xx, yy = np.meshgrid(tx, ty)
    pts = origin + xx[..., None] * u + yy[..., None] * v
    z = grid.interpolate_position_array(pts.reshape(-1, 3)).reshape(xx.shape)
    ax.contourf(
        xx,
        yy,
        z,
        levels=[3, 4, 5, 6, 7, 100],
        colors=["#dbefed", "#9dd9d6", "#56b1b3", "#30868a", "#05515b"],
    )
    ax.contour(xx, yy, z, levels=[3, 4, 5, 6, 7], colors="#1c7e87", linewidths=0.8)
    x = [(pos - origin) @ u for pos in (sg, c9, c8)]
    y = [(pos - origin) @ v for pos in (sg, c9, c8)]
    ax.plot(x[1:], y[1:], color="#343d52", linewidth=2)
    ax.plot(x[:2], y[:2], ls=":", c="#343d52", lw=1.5)
    ax.scatter(
        x, y, s=54, c=["#d59918", "#293041", "#293041"], edgecolor="white", zorder=5
    )
    ax.text(0, -0.66, f"{d:.2f} Å", ha="center", fontsize=9)
    ax.text(x[0], 0.32, "Sγ", ha="center")
    ax.text(x[1] + 0.32, y[1] - 0.17, "C9", ha="left")
    ax.text(x[2] - 0.1, y[2] + 0.35, "C8", ha="center")
    ax.set_title(p + "   " + title, fontsize=10, fontweight="bold", loc="left")
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_facecolor("#f4f6f8")
    ax.spines[:].set_visible(False)
    ax.plot([-3.0, -2.0], [-2.3, -2.3], lw=2, c="#263347")
    ax.text(-2.5, -2.08, "1 Å", fontsize=8, ha="center")
    print(p, d, grid.interpolate_value(lig["C9"][0].pos))
fig.savefig("/app/analysis/figures/omit.png", dpi=180)
fig.savefig("/tmp/omit.png", dpi=100)
