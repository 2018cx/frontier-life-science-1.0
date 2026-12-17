from fetch import A, D
import gemmi as g, json, gzip, xml.etree.ElementTree as ET
import numpy as np, pandas as pd
from scipy.spatial.distance import cdist
from rdkit import Chem
from Bio.SeqUtils import seq1

T = A / "tables"
key = json.load(open(D / "drug.txt"))["PropertyTable"]["Properties"][0]
print("name lookup", key)
for n in ("032", "42611257"):
    mol = Chem.MolFromMolFile(str(D / (n + ".sdf")))
    print(n, mol.GetNumHeavyAtoms(), Chem.MolToInchiKey(mol))
    assert key["InChIKey"] == Chem.MolToInchiKey(mol)
ref = "".join((D / "BRAF.fasta").read_text().splitlines()[1:])
print("ref", len(ref), ref[593:605])


def omit(s, id):
    # Ligand omitted from calculated amplitudes and phases. No supplied phases or fits.
    b = g.as_refln_blocks(g.cif.read_file(str(D / (id + "-sf.cif"))))[0]
    hk = b.make_miller_array()
    d = b.make_d_array()
    fo = b.make_float_array("F_meas_au")
    sel = np.isfinite(fo) & (fo > 0) & (d >= s.resolution - 0.005) & (d <= 8.0)
    h = hk[sel]
    fo = fo[sel]
    d = d[sel]
    print("reflections", len(h), s.resolution)
    apo = s.clone()
    for ch in apo[0]:
        for i in reversed(range(len(ch))):
            if ch[i].name == "032":
                del ch[i]
    calc = g.DensityCalculatorX()
    calc.d_min = s.resolution
    calc.rate = 2
    calc.set_grid_cell_and_spacegroup(apo)
    calc.put_model_density_on_grid(apo[0])
    fc = g.transform_map_to_f_phi(calc.grid).get_value_by_hkl(h)
    amp = abs(fc)
    scaled = amp.copy()
    for j in np.array_split(np.argsort(d), 20):
        scaled[j] *= np.sum(amp[j] * fo[j]) / np.sum(amp[j] ** 2)
    print(
        "amplitude corr",
        np.corrcoef(fo, scaled)[0, 1],
        "R",
        abs(fo - scaled).sum() / fo.sum(),
    )
    F = (fo - scaled) * np.exp(1j * np.angle(fc))
    m = g.ComplexAsuData(b.cell, b.spacegroup, h, F.astype("complex64"))
    m.ensure_asu()
    mp = m.transform_f_phi_to_map(sample_rate=4)
    mp.normalize()
    return mp


rng = np.random.default_rng(9)
atoms = []
contacts = []
base = {}
for id in ["3og7", "4rzv", "5hes"]:
    s = g.read_structure(str(D / (id + ".pdb")))
    s.setup_entities()
    print("\n", id, s.spacegroup_hm)
    seq = seq1("".join(s.entities[0].full_sequence))
    print("SEQRES", len(seq), seq[:12], seq[-12:])
    if id != "5hes":
        offset = max(
            range(400, 460),
            key=lambda k: sum(a == b for a, b in zip(seq, ref[k - 1 :])),
        )
        start, end = (449, 720) if id == "3og7" else (443, 723)
        muts = [
            f"{ref[i-1]}{i}{seq[i-offset]}"
            for i in range(start, end + 1)
            if seq[i - offset] != ref[i - 1]
        ]
        print("offset, range, differences", offset, start, end, len(muts), muts)
        print("local sequence", seq[594 - offset : 606 - offset])
    else:
        print(
            [
                r[:65]
                for r in (D / (id + ".pdb")).read_text().splitlines()
                if r.startswith("DBREF")
            ]
        )
    mp = omit(s, id)
    v = ET.parse(gzip.open(D / (id + "-val.xml.gz")))
    val = {r.get("chain"): r.attrib for r in v.iter() if r.get("resname") == "032"}
    for ch in s[0]:
        lig = [r for r in ch if r.name == "032"]
        res = [r for r in ch if r.het_flag == "A"]
        num = {r.seqid.num: r for r in res}
        print(ch.name, "ligands", len(lig), "position600", num.get(600))
        if not lig:
            continue
        lig = lig[0]
        xyz = np.array([a.pos.tolist() for a in lig])
        print(
            "atom count occupancy",
            len(lig),
            set(a.occ for a in lig),
            "validation RSCC, RSR",
            val[ch.name]["rscc"],
            val[ch.name]["rsr"],
        )
        # read across ligand heavy atoms and at random translations within periodic cell
        z = mp.interpolate_position_array(xyz)
        null = []
        for _ in range(2000):
            shift = np.array(
                mp.unit_cell.orthogonalize(g.Fractional(*rng.random(3))).tolist()
            )
            null.append(mp.interpolate_position_array(xyz + shift).mean())
        print(
            "omit mean, median, n>2, null med/99th/max",
            z.mean(),
            np.median(z),
            sum(z > 2),
            np.quantile(null, [0.5, 0.99, 1]),
        )
        atoms.extend(
            [
                [id, ch.name, a.name, *a.pos.tolist(), a.b_iso, zt]
                for a, zt in zip(lig, z)
            ]
        )
        near = []
        ca = {}
        pairs = []
        for n, r in num.items():
            rxyz = [a.pos.tolist() for a in r if not a.is_hydrogen()]
            dd = cdist(xyz, rxyz)
            i, j = np.unravel_index(dd.argmin(), dd.shape)
            mini = dd[i, j]
            contacts.append([id, ch.name, n, r.name, mini, lig[i].name, r[j].name])
            if n == 600:
                print("min dist 600", mini)
            if mini <= 4:
                near.append(str(n) + r.name)
            if mini <= 7 and "CA" in r:
                ca[n] = np.array(r["CA"][0].pos.tolist())
            for a1, a2 in zip(*np.where(dd <= 3.4)):
                if lig[a1].element.name in ["N", "O"] and r[a2].element.name in [
                    "N",
                    "O",
                ]:
                    pairs.append(
                        (
                            lig[a1].name,
                            str(n) + r.name,
                            r[a2].name,
                            round(dd[a1, a2], 2),
                        )
                    )
        print("contacts", len(near), near, "N/O pairs", pairs)
        base[id + ch.name] = (
            ca,
            {a.name: np.array(a.pos.tolist()) for a in lig},
            set(near),
        )
pd.DataFrame(atoms, columns="PDB chain atom x y z B omit_z".split()).to_csv(
    T / "omit.csv", index=False
)
pd.DataFrame(
    contacts, columns="PDB chain position aa min_A ligand_atom protein_atom".split()
).to_csv(T / "contacts.csv", index=False)
c0, l0, n0 = base["3og7A"]
for cid in ["4rzvA", "4rzvB"]:
    ca, lig, near = base[cid]
    use = sorted(set(ca) & set(c0))
    x, y = [np.array([c[k] for k in use]) for c in (ca, c0)]
    u, sv, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    rot = u @ vt
    assert np.linalg.det(rot) > 0
    fit = lambda x1: (x1 - x.mean(0)) @ rot + y.mean(0)
    rms = lambda d: np.sqrt(np.mean(np.sum(d**2, axis=1)))
    print(
        cid,
        "n CA",
        len(use),
        "CA rmsd",
        rms(fit(x) - y),
        "common contacts",
        len(near & n0),
        "names match",
        set(lig) == set(l0),
    )
    if set(lig) == set(l0):
        print(
            "ligand RMSD via same names",
            rms(np.array([fit(lig[k]) - l0[k] for k in lig])),
        )
