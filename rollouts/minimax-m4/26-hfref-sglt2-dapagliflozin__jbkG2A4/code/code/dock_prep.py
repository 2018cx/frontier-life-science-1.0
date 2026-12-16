"""Prepare ligands (PDBQT) and define docking boxes for SGLT2 / SGLT1 / GLUT1."""
import sys, os; sys.path.insert(0,'/app/analysis/code')
import numpy as np, json
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, rdMolDescriptors
from rdkit.Geometry import Point3D
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from struct_tools import load, atoms
from Bio.SVDSuperimposer import SVDSuperimposer

DOCK="/app/analysis/data/dock"
os.makedirs(DOCK, exist_ok=True)

def ccd_mol(ccd_cif, coords_from=None, pdb_id=None):
    """build an RDKit mol (heavy atoms, 3D coords) from a CCD CIF + deposited coordinates"""
    ccd = MMCIF2Dict(open(ccd_cif))
    an = ccd["_chem_comp_atom.atom_id"]; el = ccd["_chem_comp_atom.type_symbol"]; ch = ccd["_chem_comp_atom.charge"]
    a1 = ccd["_chem_comp_bond.atom_id_1"]; a2 = ccd["_chem_comp_bond.atom_id_2"]; bo = ccd["_chem_comp_bond.value_order"]
    heavy=[(a,e,c) for a,e,c in zip(an,el,ch) if e.upper()!="H"]
    rw=Chem.RWMol(); idx={}
    for a,e,c in heavy:
        at=Chem.Atom(e.capitalize() if len(e)>1 else e.upper())
        if c not in ("?",".",None) and int(c)!=0: at.SetFormalCharge(int(c))
        idx[a]=rw.AddAtom(at)
    bmap={"SING":Chem.BondType.SINGLE,"DOUB":Chem.BondType.DOUBLE,"TRIP":Chem.BondType.TRIPLE,"AROM":Chem.BondType.AROMATIC}
    for x,y,b in zip(a1,a2,bo):
        if x in idx and y in idx: rw.AddBond(idx[x],idx[y],bmap[b])
    mol=rw.GetMol(); Chem.SanitizeMol(mol)
    if coords_from is not None:
        s=load(pdb_id); lig=None
        for c in s[0]:
            for r in c.get_residues():
                if r.resname==coords_from: lig=r
        conf=Chem.Conformer(mol.GetNumAtoms())
        for i,(a,e,c) in enumerate(heavy):
            conf.SetAtomPosition(i, Point3D(*[float(x) for x in lig[a].coord]))
        mol.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(mol)
    return mol

def pubchem_mol(cid, name):
    import net, requests
    r=requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/record/SDF?record_type=3d", timeout=60)
    path=f"{DOCK}/{name}_pubchem3d.sdf"; open(path,"w").write(r.text)
    m=Chem.MolFromMolFile(path, removeHs=False)
    return m

def decoy_mol(name):
    import net, requests
    r=requests.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/IsomericSMILES,MolecularWeight,XLogP/JSON", timeout=60)
    j=r.json()["PropertyTable"]["Properties"][0]
    m=Chem.AddHs(Chem.MolFromSmiles(j["SMILES"]))
    AllChem.EmbedMolecule(m, randomSeed=17)
    AllChem.MMFFOptimizeMolecule(m)
    return m, j

LIGANDS={}
# dapagliflozin from PubChem 3D
m = pubchem_mol(9887712, "dapagliflozin")
LIGANDS["dapagliflozin"]=m
# crystal ligands
for name, ccd, pid in [("sotagliflozin","LFL","8HG7"),("canagliflozin","L3R","8HDH"),("empagliflozin","7R3","7VSI"),
                       ("phlorizin","LN9","8HIN"),("TA1887","KZ3","8HB0"),("methyl_glucoside","GYP","7YNJ"),
                       ("5F_glucose","A1EFW","9KKQ")]:
    m = ccd_mol(f"/app/analysis/data/{ccd}.cif", coords_from=ccd, pdb_id=pid)
    m = Chem.AddHs(m, addCoords=True)
    LIGANDS[name]=m
# drug-like decoys
decoys=["atorvastatin","celecoxib","ibuprofen","amlodipine","losartan","omeprazole","simvastatin","valsartan",
        "warfarin","naproxen","carbamazepine","metoprolol","fluconazole","sildenafil","imatinib","caffeine",
        "acetaminophen","metformin","propranolol","diazepam"]
info={}
for d in decoys:
    try:
        m,j = decoy_mol(d)
        LIGANDS[f"decoy_{d}"]=m
        info[d]=j
    except Exception as e:
        print("decoy fail", d, str(e)[:80])
for name,m in LIGANDS.items():
    p=f"{DOCK}/lig_{name}.sdf"
    w=Chem.SDWriter(p); w.write(m); w.close()
    info[name]=dict(mw=rdMolDescriptors.CalcExactMolWt(m), logp=Crippen.MolLogP(m),
                    rot=rdMolDescriptors.CalcNumRotatableBonds(m), ha=rdMolDescriptors.CalcNumHeavyAtoms(m),
                    smiles=Chem.MolToSmiles(Chem.RemoveHs(m)))
    print(f"{name:22s} MW={info[name]['mw']:6.1f} clogP={info[name]['logp']:5.2f} rot={info[name]['rot']} heavy={info[name]['ha']}")
json.dump(info, open("/app/analysis/out/dock_ligand_info.json","w"), indent=1)

# ---- boxes
ref=load("8HEZ"); ref_ca={}
for r in ref[0]["A"]:
    if r.id[0]==" " and "CA" in r: ref_ca[r.id[1]]=np.array(r["CA"].coord,float)
lig=[r for c in ref[0] for r in c.get_residues() if r.resname=="LE6"][0]
lig_coords=np.array([a.coord for a in atoms(lig)])
boxes={}
boxes["SGLT2"]=dict(center=lig_coords.mean(0).tolist(), size=[22,22,22])
# SGLT1: superpose on the 18 shared gliflozin-contact residues mapped to SGLT1 numbering
pairs=[(75,78),(80,83),(83,86),(84,87),(87,90),(98,101),(99,102),(102,105),(157,160),(286,286),(287,287),
       (290,290),(291,291),(321,321),(453,453),(454,454),(457,457),(526,526)]
s1=load("7YNI"); ca1={}
for r in s1[0]["A"]:
    if r.id[0]==" " and "CA" in r: ca1[r.id[1]]=np.array(r["CA"].coord,float)
R=np.array([ref_ca[a] for a,b in pairs]); M=np.array([ca1[b] for a,b in pairs])
sup=SVDSuperimposer(); sup.set(R,M); sup.run(); rot,tran=sup.get_rotran()
print("SGLT1 superposition on 18 pocket residues: RMSD %.2f A" % sup.get_rms())
c1 = np.dot(lig_coords.mean(0), rot)+tran
boxes["SGLT1"]=dict(center=c1.tolist(), size=[22,22,22])
# GLUT1: centre on its own bound ligand (BGC in 4PYP) if present, else on the superposition
g=load("4PYP"); glig=None
for c in g[0]:
    for r in c.get_residues():
        if r.id[0] not in (" ","W") and r.resname not in ("NAG","BMA","MAN","FUC"):
            glig=r
print("GLUT1 ligand:", glig.resname if glig is not None else None)
if glig is not None:
    gc=np.array([a.coord for a in atoms(glig)]).mean(0)
else:
    gc=None
boxes["GLUT1"]=dict(center=(gc if gc is not None else [0,0,0]).tolist(), size=[22,22,22])
json.dump(boxes, open("/app/analysis/out/dock_boxes.json","w"), indent=1)
print(json.dumps(boxes, indent=1))
