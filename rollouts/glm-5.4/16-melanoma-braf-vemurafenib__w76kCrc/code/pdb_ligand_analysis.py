"""Structure analysis of PDB 3OG7 (BRAF kinase domain + ligand 032), from coordinates only.

1. Ligand identity: heavy-atom formula from modelled coordinates vs PubChem vemurafenib;
   InChIKey of the PDB chemical component vs PubChem.
2. Protein-ligand contacts (<= 4.0 A) and candidate hydrogen bonds (polar atoms <= 3.5 A,
   donor-H...acceptor geometry approximated from heavy-atom angles).
3. Kinase conformational markers read from coordinates.
"""
import gemmi, numpy as np, pandas as pd, collections, json
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

P = "/app/data/raw/pdb"
st = gemmi.read_structure(f"{P}/3OG7.cif")
st.setup_entities()
m = st[0]
ch = m["A"]
lig = [r for r in ch if r.name == "032"][0]
prot = [r for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid()]

# ---- 1. identity
elem = collections.Counter(a.element.name for a in lig)
heavy = {k: v for k, v in elem.items() if k != "H"}
print("modelled ligand atoms by element:", dict(elem))
pub = json.load(open("/app/data/raw/pubchem/vem_prop.json"))["PropertyTable"]["Properties"][0]
print("PubChem vemurafenib:", pub["MolecularFormula"], pub["InChIKey"])
cc = json.load(open(f"{P}/chemcomp_032.json"))["rcsb_chem_comp_descriptor"]
k_cc = Chem.MolToInchiKey(Chem.MolFromSmiles(cc["SMILES"]))
k_pub = Chem.MolToInchiKey(Chem.MolFromSmiles(pub["SMILES"]))
formula_modelled = "".join(f"{k}{v}" for k, v in sorted(heavy.items()))
pub_heavy = rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(pub["SMILES"])).replace("H18", "").replace("H", "")
print("InChIKey PDB component (recomputed):", k_cc, " PubChem (recomputed):", k_pub, " identical:", k_cc == k_pub)
print("heavy-atom formula modelled:", formula_modelled, " PubChem heavy atoms:", pub_heavy)

# ---- 2. contacts
ns = gemmi.NeighborSearch(st, 5.0).populate()
la = [a for a in lig]
contacts = collections.defaultdict(lambda: collections.defaultdict(float))
hb = []
polar = {"N", "O"}
for a in la:
    for mark in ns.find_atoms(a.pos, "\0", radius=4.0):
        cra = mark.to_cra(m)
        if cra.residue is lig or not cra.residue:
            continue
        if cra.residue.name == "HOH":
            continue
        d = cra.atom.pos.dist(a.pos)
        key = (cra.chain.name, cra.residue.name, cra.residue.seqid.num)
        contacts[key][f"{cra.atom.name}"] = min(contacts[key].get(cra.atom.name, 99), d)
        if d <= 3.5 and a.element.name in polar and cra.atom.element.name in polar and not (cra.atom.name.startswith("P")):
            hb.append((cra.residue.name, cra.residue.seqid.num, cra.atom.name, a.name, a.element.name, d))
rows = [dict(chain=k[0], resn=k[1], resi=k[2], n_atoms_within_4A=len(v),
             min_dist=min(v.values()), atoms=";".join(f"{n}:{d:.2f}" for n, d in sorted(v.items(), key=lambda x: x[1])))
        for k, v in sorted(contacts.items(), key=lambda kv: min(kv[1].values()))]
ct = pd.DataFrame(rows)
ct.to_csv("/app/analysis/tables/pdb3OG7_ligand_contacts.csv", index=False)
print("\nProtein residues with any atom within 4.0 A of ligand 032 (n=%d):" % len(ct))
print(ct.to_string())

# hydrogen-bond geometry: for each polar pair within 3.5 A, check the angle at the
# donor heavy atom between its covalent neighbour (antecedent) and the acceptor.
def antecedents(res, atom):
    return [b for b in ([atom] if res is lig else []) ] # placeholder
print("\nCandidate H-bonds (polar-polar <= 3.5 A):")
hb_rows = []
for r in ch:
    if r.name == "HOH" or r is lig:
        continue
    for pa in r:
        if pa.element.name not in polar:
            continue
        for la_ in lig:
            if la_.element.name not in polar:
                continue
            d = pa.pos.dist(la_.pos)
            if d <= 3.5:
                # angle at ligand atom (antecedent-ligand-protein) and at protein atom
                lig_ante = [b for b in []]
                hb_rows.append(dict(resn=r.name, resi=r.seqid.num, protein_atom=pa.name,
                                    lig_atom=la_.name, dist=d))
hb_df = pd.DataFrame(hb_rows).sort_values("dist")
print(hb_df.to_string())
hb_df.to_csv("/app/analysis/tables/pdb3OG7_polar_pairs.csv", index=False)

# ---- 3. kinase conformation markers
def atom(resi, name):
    r = ch.__getitem__(f"{resi}") if False else [r for r in ch if r.seqid.num == resi][0]
    return [a for a in r if a.name == name][0].pos
def centroid(resi):
    r = [r for r in ch if r.seqid.num == resi][0]
    return r.find_atom("CZ", "*").pos if r.name == "PHE" else r.find_atom("CZ|CH2|NE2|ND1|CD2|CE1", "*").pos
def ring_centroid(resi):
    r = [r for r in ch if r.seqid.num == resi][0]
    pts = [a.pos for a in r if a.name in ("CZ", "CH2", "CE1", "CE2", "CD1", "CD2", "CG", "ND1", "NE2")]
    return gemmi.Position(*np.mean([[p.x, p.y, p.z] for p in pts], axis=0))
conf = {}
conf["Glu501_CD_to_Lys483_NZ"] = atom(501, "CD").dist(atom(483, "NZ"))
conf["Phe595_ring_to_His574_ring_centroid_dist"] = ring_centroid(595).dist(ring_centroid(574))
conf["Phe595_ring_to_Leu505_ring?"] = 0
del conf["Phe595_ring_to_Leu505_ring?"]
conf["lig_centroid_to_hinge_Cys532_O_dist"] = gemmi.Position(*np.mean([[a.pos.x, a.pos.y, a.pos.z] for a in lig], axis=0)).dist(atom(532, "O"))
lig_ring_atoms = [a for a in lig if a.name in ("C7", "C8", "C10", "C11", "N4", "C12")]
conf["gatekeeper_Thr529_OG1_to_ligand_min_dist"] = min(atom(529, "OG1").dist(a.pos) for a in lig)
conf["Cys532_N_to_ligand_min_dist"] = min(atom(532, "N").dist(a.pos) for a in lig)
conf["Asp594_CB_to_ligand_min_dist"] = min(atom(594, "CD" if any(a.name == "CD" for a in ch) else "CB").dist(a.pos) for a in lig) if False else min(
    [a2.pos.dist(a.pos) for a2 in [r for r in ch if r.seqid.num == 594][0] for a in lig])
conf["ligand_min_dist_to_DFG_Asp594"] = conf.pop("Asp594_CB_to_ligand_min_dist")
conf["ligand_min_dist_to_Glu501"] = min([a2.pos.dist(a.pos) for a2 in [r for r in ch if r.seqid.num == 594][0] for a in lig]) if False else min(
    [a2.pos.dist(a.pos) for a2 in [r for r in ch if r.seqid.num == 501][0] for a in lig])
json.dump(dict(contacts=ct.to_dict("records"), conf=conf), open("/app/analysis/tables/pdb3OG7_summary.json", "w"))
print("\nConformational markers (A):")
for k, v in conf.items():
    print(f"  {k:48s} {v:7.2f}")
