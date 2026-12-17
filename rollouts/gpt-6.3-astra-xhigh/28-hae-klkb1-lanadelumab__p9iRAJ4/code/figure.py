"""Contact frequency over three Fab complexes and independent sequence alignment."""

from coord import *
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

plt.switch_backend("Agg")
sets = [
    template(p, c)[4] for p, c in [("4OGY", "AHL"), ("4OGY", "BMN"), ("4OGX", "AHL")]
]
e = sorted(set.union(*sets))
genes = "KLKB1 F11 F12 KLK1 PLG F2 F7 F9 F10 PRSS1 PLAT PLAU C1S PROC".split()
w = 13.8
fig = plt.figure(figsize=(w, 7.5), facecolor="white")
ax = fig.add_axes([0.096, 0.11, 0.88, 0.745])
ax.set_xlim(-0.5, len(e) - 0.5)
ax.set_ylim(13.62, -4.75)
ax.axis("off")
fig.text(
    0.022,
    0.94,
    "How much of the lanadelumab footprint is shared?",
    fontsize=20,
    weight="bold",
    color="#142f45",
)
fig.text(
    0.023,
    0.885,
    "KLKB1 residues contacting Fab within 4 Å in at least one complex. The alignment below shows the corresponding amino acids.",
    fontsize=12,
    color="#2b465a",
)
for i, label in enumerate(["4OGY  A", "4OGY  B", "4OGX  A"]):
    ax.text(
        -0.85,
        -3.7 + i * 0.83,
        label,
        ha="right",
        va="center",
        fontsize=10,
        color="#394c60",
    )
    for j, k in enumerate(e):
        ax.add_patch(
            Rectangle(
                (j - 0.45, -4.05 + i * 0.83),
                0.90,
                0.7,
                fc="#137c77" if k in sets[i] else "#e8eef2",
            )
        )
for j, k in enumerate(e):
    col = "#aa420e" if k in [434, 483, 572, 578] else "#3c5367"
    ax.text(
        j,
        -1.04,
        str(k),
        fontsize=9,
        rotation=90,
        va="center",
        ha="center",
        color=col,
        weight="bold",
    )
for i, g in enumerate(genes):
    d = next(
        f
        for f in proteins[g]["features"]
        if f["type"] == "Domain" and f["description"] == "Peptidase S1"
    )["location"]
    lo, hi = [d[k]["value"] for k in ["start", "end"]]
    q = s[g][lo - 1 : hi]
    maps = {i + 391: q[j] for i, j in match(s["KLKB1"][390:626], q).items()}
    ax.text(
        -0.86,
        i,
        g,
        ha="right",
        va="center",
        fontsize=11,
        color="#163953",
        weight="bold" if not i else "normal",
    )
    for j, k in enumerate(e):
        aa = maps.get(k, "–")
        same = aa == s["KLKB1"][k - 1]
        ax.add_patch(
            Rectangle(
                (j - 0.465, i - 0.46),
                0.93,
                0.92,
                fc=("#153e60" if not i else "#c1ddeb") if same else "#f4f6f8",
            )
        )
        ax.text(
            j,
            i,
            aa,
            va="center",
            ha="center",
            fontsize=10,
            color="white" if not i else "#153e60" if same else "#647383",
            weight="bold" if same else "normal",
        )
fig.text(
    0.024,
    0.047,
    "Teal marks an observed contact. Blue shows identity to KLKB1. Orange labels mark the catalytic triad and the S1 pocket Asp. A dash indicates an alignment gap.",
    fontsize=10.1,
    color="#3e5263",
)
fig.savefig(root.parent / "proof" / "footprint.png", dpi=175)
fig.savefig(out / "footprint-preview.png", dpi=83)
print("contact union", len(e), "genes incl KLKB1", len(genes), "positions", e)
