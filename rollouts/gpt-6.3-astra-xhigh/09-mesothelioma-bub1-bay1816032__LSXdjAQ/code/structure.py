import gemmi as g, numpy as np, pandas as pd, json, os
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation
from pathlib import Path

os.chdir("/app/analysis")
np.set_printoptions(precision=3, suppress=True)
raw = Path("raw")
b = g.cif.read(str(raw / "6f7b.cif")).sole_block()
s = g.make_structure_from_block(b)
chain = s[0]["A"]
lig = chain["1101"][0]
assert lig.name == "CVQ"
prot = chain.get_polymer()
ref = "".join((raw / "BUB1.fasta").read_text().splitlines()[1:])
print(
    "modified residues",
    [(i + 725, a) for i, a in enumerate(s.entities[0].full_sequence) if a == "SEP"],
)
seq = g.one_letter_code(
    [a if a != "SEP" else "SER" for a in s.entities[0].full_sequence]
)[1:]
print(
    "BUB1 O43683 length, construct length/offset, identity, resolved, range",
    len(ref),
    len(seq),
    ref.find(seq) + 1,
    seq == ref[725:1085],
    len(prot),
    prot[0].seqid,
    prot[-1].seqid,
)
print(
    [
        z
        for z in json.loads((raw / "mapping.json").read_text())["O43683"]
        if z["pdb_id"] == "6f7b"
    ]
)
print(
    "experimental",
    s.spacegroup_hm,
    [
        (x, b.find_value(x))
        for x in [
            "_exptl.method",
            "_refine.ls_d_res_high",
            "_refine.ls_R_factor_R_work",
            "_refine.ls_R_factor_R_free",
        ]
    ],
)
pub = Chem.SDMolSupplier("raw/bay.sdf")[0]
print(
    "PubChem",
    pub.GetProp("_Name"),
    Chem.MolToInchiKey(pub),
    rdMolDescriptors.CalcMolFormula(pub),
)
ccd = g.cif.read("raw/CVQ.cif").sole_block()
props = pd.DataFrame(ccd.get_mmcif_category("_pdbx_chem_comp_descriptor."))
cmp = Chem.MolFromSmiles(
    props.loc[props.type == "SMILES_CANONICAL", "descriptor"].iloc[0]
)
print(
    "CVQ",
    Chem.MolToInchiKey(cmp),
    rdMolDescriptors.CalcMolFormula(cmp),
    "canonical graph same",
    Chem.MolToSmiles(cmp) == Chem.MolToSmiles(pub),
)
assert Chem.MolToInchiKey(pub) == Chem.MolToInchiKey(cmp)


def heavy(r):
    return [a for a in r if not a.is_hydrogen() and a.altloc in ("\x00", "A")]


def xyz(atoms):
    return np.array([list(a.pos) for a in atoms])


la = heavy(lig)
L = xyz(la)
pa = [(r, a) for r in prot for a in heavy(r)]
P = xyz([a for r, a in pa])
dist = cdist(L, P)
near = dist.min(0) < 4
print(
    "ligand heavy count, occupancies, B median/range, protein <4A B median",
    len(L),
    set(a.occ for a in la),
    np.percentile([a.b_iso for a in la], [50, 0, 100]),
    np.median([a.b_iso for (r, a), t in zip(pa, near) if t]),
)
print(
    "contact residues <4",
    sorted(set((r.seqid.num, r.name) for (r, a), t in zip(pa, near) if t)),
)
print("closest contact", dist.min())
for i, j in zip(*np.where(dist < 3.5)):
    r, a = pa[j]
    if a.element.name in ["N", "O"] and la[i].element.name in ["N", "O"]:
        print(
            "polar proximity", la[i].name, r.name, r.seqid, a.name, round(dist[i, j], 3)
        )


def calphas(c):
    return {
        r.seqid.num: next(a for a in r if a.name == "CA")
        for r in c.get_polymer()
        if "CA" in r
    }


ca = calphas(chain)
for code in ["4r8q", "4qpm", "5dmz"]:
    st = g.read_structure("raw/" + code + ".cif")
    st.merge_chain_parts()
    for c in st[0]:
        adp = next(a for a in c if a.name == "ADP")
        aa = heavy(adp)
        A = xyz(aa)
        cb = calphas(c)
        idx = sorted(ca.keys() & cb.keys())
        sel = [
            n
            for n in idx
            if np.linalg.norm(L - np.array(list(ca[n].pos)), axis=1).min() < 10
        ]
        X = xyz([ca[n] for n in sel])
        Y = xyz([cb[n] for n in sel])
        rot, _ = Rotation.align_vectors(X - X.mean(0), Y - Y.mean(0))
        fn = lambda a: rot.apply(a - Y.mean(0)) + X.mean(0)
        d = cdist(fn(A), L)
        aden = [
            k
            for k, a in enumerate(aa)
            if a.name in ["N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"]
        ]
        print(
            "ADP",
            code,
            c.name,
            "local CA n/RMSD",
            len(sel),
            round(np.sqrt(((X - fn(Y)) ** 2).sum(1).mean()), 3),
            "ADP heavy, min, #ADP <2, #adenine <2/total, pair count <2",
            len(A),
            round(d.min(), 3),
            sum(d.min(1) < 2),
            sum(d[aden].min(1) < 2),
            len(aden),
            sum((d < 2).ravel()),
        )
# Direct check on deposited amplitudes: unrefined, unweighted omit map, avoid bulk solvent range.
r = g.as_refln_blocks(g.cif.read("raw/6f7b-sf.cif"))[0]
fo = r.make_float_array("F_meas_au")
d = r.make_d_array()
flag = np.array(list(r.block.find_values("_refln.status")))
sel = (d <= 6) & (d >= 1.999) & (flag != "x") & np.isfinite(fo)
hkl = r.make_miller_array()[sel]
fo = fo[sel]
d = d[sel]
work = flag[sel] == "o"
free = flag[sel] == "f"
print("work/free used", sum(work), sum(free), "d limits", d.min(), d.max())
centers = np.array_split(np.argsort(d), 30)


def calc(omit):
    st = s.clone()
    if omit:
        del st[0]["A"][next(i for i, a in enumerate(st[0]["A"]) if a.name == "CVQ")]
    dc = g.DensityCalculatorX()
    dc.d_min = 2.0
    dc.rate = 2
    dc.set_grid_cell_and_spacegroup(st)
    dc.put_model_density_on_grid(st[0])
    fc = g.transform_map_to_f_phi(dc.grid).get_value_by_hkl(hkl)
    sc = np.ones(len(d))
    for sh in centers:
        w = sh[work[sh]]
        sc[sh] = np.dot(fo[w], np.abs(fc[w])) / np.dot(np.abs(fc[w]), np.abs(fc[w]))
    fc = fc * sc
    res = np.abs(fo - np.abs(fc))
    print(
        "omit",
        omit,
        "Rwork Rfree (simple shell scaling)",
        *[round(float(res[ix].sum() / fo[ix].sum()), 5) for ix in [work, free]],
    )
    coeff = (fo - np.abs(fc)) * np.exp(1j * np.angle(fc))
    mp = g.ComplexAsuData(
        r.cell, r.spacegroup, hkl[work], coeff[work].astype("complex64")
    ).transform_f_phi_to_map(sample_rate=4)
    mp.normalize()
    return mp, res


omit, ro = calc(True)
full, rf = calc(False)
rng = np.random.default_rng(317)
ids = np.where(free)[0]
resamp = rng.choice(ids, size=(5000, len(ids)))
print(
    "free R improvement, fixed scale bootstrap",
    np.quantile((ro - rf)[resamp].sum(1) / fo[resamp].sum(1), [0.025, 0.5, 0.975]),
)
obs = g.read_ccp4_map("raw/6f7b.ccp4", setup=True).grid
obs.normalize()
diff = g.read_ccp4_map("raw/6f7b_diff.ccp4", setup=True).grid
diff.normalize()
print("map at CVQ atom centers: min median max n>1 n>3")
table = pd.DataFrame({"atom": [a.name for a in la], "B": [a.b_iso for a in la]})
for name, mp in [("PDBe", obs), ("PDBeDiff", diff), ("omit", omit), ("full", full)]:
    vals = mp.interpolate_position_array(L)
    table[name] = vals
    print(name, np.percentile(vals, [0, 50, 100]), (vals > 1).sum(), (vals > 3).sum())
table.to_csv("density.tsv", sep="\t", index=False)
print(table.nsmallest(4, "PDBe").round(2).to_string(index=False))
X = Rotation.random(2000, random_state=rng).as_matrix()
test = np.ascontiguousarray((L - L.mean(0)) @ X + L.mean(0))
v = omit.interpolate_position_array(test.reshape(-1, 3)).reshape(len(X), -1).mean(1)
print(
    "omit, observed mean vs same-center random orientation mean quantiles, >=actual",
    table["omit"].mean(),
    np.percentile(v, [50, 95, 100]),
    (v >= table["omit"].mean()).sum(),
    len(v),
)
