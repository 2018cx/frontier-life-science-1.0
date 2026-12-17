from structure import *
import mrcfile
from scipy.spatial.transform import Rotation
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.spatial import cKDTree

P = np.array([pos(a) for r, a in atoms(m)])
Z = np.array([a.element.atomic_number for a in l])
rn = Rotation.random(2000, random_state=np.random.default_rng(159)).as_matrix()
poses = (L - L.mean(0)) @ rn + L.mean(0)
models = np.concatenate([L[None], poses])
result = []
for i in [1, 2]:
    with mrcfile.open(raw / f"h{i}.map.gz") as a:
        v = float(a.voxel_size.x)
        rho = a.data.copy().transpose(2, 1, 0)
        print("half", i, "grid, voxel, origin", rho.shape, v, a.header.origin)
        assert all(
            a.header[k].item() == n
            for k, n in zip(
                ["mapc", "mapr", "maps", "nxstart", "nystart", "nzstart"],
                [1, 2, 3, 0, 0, 0],
            )
        )
    g = (
        np.stack(
            np.meshgrid(
                *[
                    np.arange(x, y)
                    for x, y in zip(
                        np.floor((L.min(0) - 3) / v), np.ceil((L.max(0) + 3) / v)
                    )
                ]
            ),
            axis=-1,
        ).reshape(-1, 3)
        * v
    )
    mask = (cdist(g, L).min(1) <= 2.5) & (cKDTree(P).query(g)[0] >= 2.2)
    g = g[mask]
    print("N grid", len(g))
    if i == 1:
        calc = np.array([np.exp(-0.5 * cdist(g, x, "sqeuclidean")) @ Z for x in models])
        calc -= calc.mean(1, keepdims=True)
        calc /= np.linalg.norm(calc, axis=1)[:, None]
    obs = map_coordinates(rho, (g / v).T, order=1)
    result.append(obs)
    scores = calc @ (obs - obs.mean()) / np.linalg.norm(obs - obs.mean())
    print(
        "unfiltered native, random median, 95th, best, n>native",
        scores[0],
        np.percentile(scores[1:], [50, 95, 100]),
        sum(scores[1:] > scores[0]),
    )
    for q in [sugar, aryl, ~(sugar | aryl)]:
        sub = q[cdist(g, L).argmin(1)]
        print(parts[q][0], sum(sub), np.corrcoef(calc[0, sub], obs[sub])[0, 1])
print("local half-half r", np.corrcoef(*result)[0, 1])
print("mean halves vs model", np.corrcoef(calc[0], np.mean(result, axis=0))[0, 1])
