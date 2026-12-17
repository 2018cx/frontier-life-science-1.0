from common import *
import gemmi as g, json
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from omit import omit

b = g.cif.read_file(str(raw / "YY3.cif")).sole_block()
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
drug = Chem.SDMolSupplier(str(raw / "osimertinib.sdf"))[0]
assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(drug)
print(
    "PubChem",
    drug.GetProp("_Name"),
    "and reconstructed YY3",
    Chem.MolToInchiKey(mol),
    rdMolDescriptors.CalcMolFormula(mol),
    Chem.MolToSmiles(mol),
)
print(
    "acrylamide match",
    [list(idx)[i] for i in mol.GetSubstructMatch(Chem.MolFromSmarts("C=CC(=O)N"))],
)
ref = "".join((raw / "P00533.fasta").read_text().splitlines()[1:])
print("ref residues", ref[745:750], ref[789], ref[796], ref[857])
rows = []
atomrows = []
for entry in json.loads((raw / "yy3_pdb.json").read_text())["YY3"]:
    p = entry["pdb_id"].upper()
    file = str(raw / (p + ".cif"))
    st = g.read_structure(file)
    b = g.cif.read_file(file).sole_block()
    al = b.get_mmcif_category("_struct_ref_seq.")
    assert al["pdbx_db_accession"][0] == "P00533"
    a, z, i, j = [
        int(al[k][0])
        for k in ["seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end"]
    ]
    seq = "".join(
        b.get_mmcif_category("_entity_poly.")["pdbx_seq_one_letter_code_can"][0].split()
    )[a - 1 : z]
    assert len(seq) == j - i + 1
    mut = (
        ",".join(
            f"{old}{n}{new}"
            for n, (old, new) in enumerate(zip(ref[i - 1 : j], seq), i)
            if new != old
        )
        or "WT"
    )
    mtz = g.read_mtz_file(str(raw / (p + ".mtz")))
    assert mtz.cell.is_similar(st.cell, 0.01, 0.1)
    grid, n, R = omit(st, mtz)
    full = mtz.transform_f_phi_to_map("FWT", "PHWT", sample_rate=4)
    full.normalize()
    con = b.get_mmcif_category("_struct_conn.")
    for chain in st[0]:
        for r in chain:
            if r.name != "YY3":
                continue
            lig = {at.name: at for at in r if not at.is_hydrogen()}
            assert set(lig) == set(idx)
            c9 = lig["C9"]
            nu = chain["797"][0]
            sg = nu["SG" if nu.name == "CYS" else "OG"][0]
            dist = sg.pos.dist(c9.pos)
            met = chain["793"][0]
            hinge = min(
                (met["N"][0].pos.dist(at.pos), at.name)
                for at in lig.values()
                if at.element.name == "N"
            )
            link = any(
                typ == "covale"
                and x == "SG"
                and y == "C9"
                and ch == chain.name
                and str(num) == "797"
                and str(lid) == str(r.seqid.num)
                for typ, x, y, ch, num, lid in zip(
                    *[
                        con.get(key, [])
                        for key in [
                            "conn_type_id",
                            "ptnr1_label_atom_id",
                            "ptnr2_label_atom_id",
                            "ptnr2_auth_asym_id",
                            "ptnr1_auth_seq_id",
                            "ptnr2_auth_seq_id",
                        ]
                    ]
                )
            )
            om = {k: grid.interpolate_value(at.pos) for k, at in lig.items()}
            fo = {k: full.interpolate_value(at.pos) for k, at in lig.items()}
            mid = full.interpolate_value((c9.pos + sg.pos) * 0.5)
            alt = min(
                [
                    sg.pos.dist(c9.pos)
                    for rr in chain
                    if rr.name == "CYS" and rr.seqid.num != 797
                    for sg in rr
                    if sg.name == "SG"
                ]
                + [np.inf]
            )
            for k, at in lig.items():
                atomrows.append(
                    dict(
                        pdb=p,
                        chain=chain.name,
                        ligand=r.seqid.num,
                        atom=k,
                        omitZ=om[k],
                        fullZ=fo[k],
                        B=at.b_iso,
                        occ=at.occ,
                    )
                )
            contact = [
                str(rr.name) + str(rr.seqid.num)
                for rr in chain
                if rr.het_flag == "A"
                and any(at.pos.dist(bb.pos) < 4 for at in rr for bb in lig.values())
            ]
            rows.append(
                dict(
                    pdb=p,
                    chain=chain.name,
                    ligand=r.seqid.num,
                    seq=f"{i}-{j}",
                    mut=mut,
                    res=st.resolution,
                    aa858=chain["858"][0].name if chain["858"] else "unresolved",
                    aa797=nu.name,
                    d=dist,
                    linked=link,
                    otherSG=alt,
                    hinge=hinge[0],
                    acceptor=hinge[1],
                    C9occ=c9.occ,
                    midZ=mid,
                    C9Z=om["C9"],
                    medZ=np.median(list(om.values())),
                    ge3=sum(k >= 3 for k in om.values()),
                    ge1full=sum(k >= 1 for k in fo.values()),
                    nref=n,
                    omitR=R,
                    contacts=" ".join(contact),
                )
            )
out = pd.DataFrame(rows)
out.to_csv(tab / "structures.csv", index=False)
pd.DataFrame(atomrows).to_csv(tab / "density.csv", index=False)
print(out.drop(columns=["contacts", "nref", "omitR"]).round(3).to_string(index=False))
print(
    out[out.pdb.isin(["6JWL", "4ZAU", "6JXT", "6LUD"])][["pdb", "contacts"]].to_string(
        index=False
    )
)
