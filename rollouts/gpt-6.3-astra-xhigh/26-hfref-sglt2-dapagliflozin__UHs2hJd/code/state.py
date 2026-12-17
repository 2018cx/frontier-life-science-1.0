from structure import *
from scipy.ndimage import label
from scipy.spatial import cKDTree

# unit membrane normal, pointing from cytosol toward the extracellular loops, from alternating terminal CA centroids.
vecs = []
for f, t, h in tm:
    if f not in C or t not in C:
        continue
    u = (C[f] - C[t]) * (-1) ** int(h[2:])
    vecs.append(u / np.linalg.norm(u))
z = np.mean(vecs, axis=0)
z /= np.linalg.norm(z)
x = np.cross(z, [1, 0, 0])
x /= np.linalg.norm(x)
y = np.cross(z, x)
basis = np.array([x, y, z]).T
pocket = [i for i in C if min(np.linalg.norm(L - C[i], axis=1)) < 8]
core = [i for i in C if any(a <= i <= b for a, b, h in tm)]
if __name__ == "__main__":
    print(
        "n helix vectors",
        len(vecs),
        "axis",
        z,
        "sugar,chloroaryl,tail z (relative to sugar)",
        [(p, round(((L[parts == p] - S) @ z).mean(), 3)) for p in np.unique(parts)],
    )
    print("NAG z", ((xyz(lig(m, "NAG")) - S) @ z).mean())
    for i, ligid in [
        ("8hez", "LE6"),
        ("7vsi", "7R3"),
        ("8hg7", "LFL"),
        ("7ynj", "GYP"),
        ("9kkq", "A1EFW"),
        ("9kmn", "A1EFW"),
        ("7ynk", ""),
        ("9kkw", ""),
        ("9kl0", ""),
        ("8hin", "LN9"),
        ("7wmv", "1YI"),
        ("7yni", "KQC"),
    ]:
        mol, tr, rms, n = match(i, core)
        A = atoms(mol)
        P = tr(np.array([pos(a) for r, a in A]))
        Q = (P - S) @ basis
        print(i, "TM alignment", n, "RMSD", round(rms, 3), end=" ")
        if ligid:
            ll = tr(xyz(lig(mol, ligid)))
            print(
                ligid,
                "z range",
                np.round(np.ptp((ll - S) @ z), 2),
                np.round([np.min((ll - S) @ z), np.max((ll - S) @ z)], 2),
                "centroid to sugar",
                round(np.linalg.norm(ll.mean(0) - S), 2),
                "sugar atoms matched within 1.5A",
                sum(cdist(L[sugar], ll).min(1) < 1.5),
                "of",
                sum(sugar),
                end=" ",
            )
        print(flush=True)
        # compare path widths with rigid protein, removing ligands/ions/waters. Grid bounded to exclude bypass at lipid interface.
        if i not in (
            "8hez",
            "7ynk",
            "7ynj",
            "9kkq",
            "9kmn",
            "7vsi",
            "7wmv",
            "9kl0",
            "9kkw",
        ):
            continue
        for step in [0.6, 0.4]:
            lim = int(10 / step)
            depth = int(16 / step)
            g = (
                np.mgrid[-lim : lim + 1, -lim : lim + 1, -depth : depth + 1].transpose(
                    1, 2, 3, 0
                )
                * step
            )
            clear = np.full(g.shape[:-1], 100.0)
            rad = {"C": 1.7, "O": 1.52, "S": 1.8, "N": 1.55}
            for e, r in rad.items():
                q = Q[[a.element.name == e for res, a in A]]
                clear = np.minimum(clear, cKDTree(q).query(g)[0] - r)
            clear[np.sum(g[:, :, :, :2] ** 2, 3) > 100] = -1
            central = np.sum(g**2, 3) < 2.5**2
            origin = np.unravel_index(
                np.where(central, clear, -1).argmax(), clear.shape
            )

            def width(flat):
                side = (
                    clear[:, :, depth:]
                    if flat == 1
                    else clear[:, :, : depth + 1][:, :, ::-1]
                )
                seed = (
                    central[:, :, depth:]
                    if flat == 1
                    else central[:, :, : depth + 1][:, :, ::-1]
                )
                lo = -1.0
                hi = 3.0
                for _ in range(9):
                    mid = (lo + hi) / 2
                    lab, _ = label(side >= mid)
                    start = np.unique(lab[seed])
                    end = np.unique(lab[:, :, -1])
                    if len(np.intersect1d(start[start > 0], end)) > 0:
                        lo = mid
                    else:
                        hi = mid
                return round(lo, 2)

            print(
                " step",
                step,
                "outside/inside clearance",
                width(1),
                width(-1),
                flush=True,
            )
