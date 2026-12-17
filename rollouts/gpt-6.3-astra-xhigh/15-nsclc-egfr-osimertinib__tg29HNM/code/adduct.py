from common import *
from rdkit import Chem
import gemmi as g, json
from omit import omit

b = g.cif.read_file(str(raw / "Q6K.cif")).sole_block()
mol = Chem.RWMol()
idx = {}
for name, el in b.find("_chem_comp_atom.", ["atom_id", "type_symbol"]):
    if el != "H":
        idx[name] = mol.AddAtom(Chem.Atom(el.title()))
for a, c, order in b.find(
    "_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]
):
    if a in idx and c in idx:
        mol.AddBond(
            idx[a],
            idx[c],
            {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}[order],
        )
Chem.SanitizeMol(mol)
print("Q6K", Chem.MolToSmiles(mol))
mol.GetBondBetweenAtoms(idx["C32"], idx["C31"]).SetBondType(Chem.BondType.DOUBLE)
Chem.SanitizeMol(mol)
drug = Chem.SDMolSupplier(str(raw / "osimertinib.sdf"))[0]
assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(drug)
print("C32-C31 restored to double:", Chem.MolToInchiKey(mol))
ref = "".join((raw / "P00533.fasta").read_text().splitlines()[1:])
rows = []
for e in json.load(open(raw / "q6k_pdb.json"))["Q6K"]:
    p = e["pdb_id"].upper()
    f = str(raw / (p + ".cif"))
    s = g.read_structure(f)
    b = g.cif.read_file(f).sole_block()
    al = b.get_mmcif_category("_struct_ref_seq.")
    assert al["pdbx_db_accession"][0] == "P00533"
    a, z, i, j = [
        int(al[k][0])
        for k in ["seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end"]
    ]
    seq = "".join(
        b.get_mmcif_category("_entity_poly.")["pdbx_seq_one_letter_code_can"][0].split()
    )[a - 1 : z]
    addition = ""
    off = 0
    if p == "7LGS":
        off = 3
        addition = "ins" + seq[773 - i : 776 - i] + ","
        seq = seq[: 773 - i] + seq[776 - i :]
    assert len(seq) == j - i + 1
    mut = (
        addition
        + ",".join(
            f"{old}{n}{new}"
            for n, (old, new) in enumerate(zip(ref[i - 1 : j], seq), i)
            if new != old
        )
        or "WT"
    )
    mtz = g.read_mtz_file(str(raw / (p + ".mtz")))
    grid, n, R = omit(s, mtz)
    con = b.get_mmcif_category("_struct_conn.")
    for chain in s[0]:
        for r in chain:
            if r.name != "Q6K":
                continue
            atom = r["C32"][0]
            sg = chain[str(797 + off)][0]["SG"][0]
            link = any(
                typ == "covale" and x == "SG" and y == "C32" and ch == chain.name
                for typ, x, y, ch in zip(
                    *[
                        con.get(key, [])
                        for key in [
                            "conn_type_id",
                            "ptnr1_label_atom_id",
                            "ptnr2_label_atom_id",
                            "ptnr2_auth_asym_id",
                        ]
                    ]
                )
            )
            rows.append(
                dict(
                    pdb=p,
                    chain=chain.name,
                    mut=mut,
                    res=s.resolution,
                    linked=link,
                    d=sg.pos.dist(atom.pos),
                    C32Z=grid.interpolate_value(atom.pos),
                    medianZ=np.median(
                        [
                            grid.interpolate_value(at.pos)
                            for at in r
                            if not at.is_hydrogen()
                        ]
                    ),
                )
            )
x = pd.DataFrame(rows)
print(x.round(3).to_string(index=False))
x.to_csv(tab / "saturated.csv", index=False)
