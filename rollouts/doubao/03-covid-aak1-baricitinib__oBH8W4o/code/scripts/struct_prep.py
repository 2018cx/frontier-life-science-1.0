import os, json, subprocess, sys
from rdkit import Chem
import numpy as np

CCD="data/ccd"; PDB="data/pdb"; WORK="data/docking"

def get_loop(lines, prefix):
    for i,l in enumerate(lines):
        if l.strip()=="loop_":
            j=i+1; headers=[]
            while j<len(lines) and lines[j].startswith("_"):
                headers.append(lines[j].strip()); j+=1
            if headers and headers[0].startswith(prefix):
                rows=[]
                while j<len(lines) and not (lines[j].startswith(("#","loop_","_","data_"))):
                    if lines[j].strip(): rows.append(lines[j].split())
                    j+=1
                return headers, rows
    raise RuntimeError("loop missing: "+prefix)

def parse_cif_mol(cif_path):
    lines=[l.rstrip("\n") for l in open(cif_path)]
    ah, ar = get_loop(lines, "_chem_comp_atom.")
    bh, br = get_loop(lines, "_chem_comp_bond.")
    ai={h:k for k,h in enumerate(ah)}; bi={h:k for k,h in enumerate(bh)}
    rw=Chem.RWMol(); idx={}; coords=[]; kept=[]
    for r in ar:
        sym=r[ai["_chem_comp_atom.type_symbol"]]
        if sym=="H": continue
        at=Chem.Atom(sym)
        at.SetFormalCharge(int(float(r[ai["_chem_comp_atom.charge"]])))
        at.SetIsAromatic(r[ai["_chem_comp_atom.pdbx_aromatic_flag"]]=="Y")
        name=r[ai["_chem_comp_atom.atom_id"]]
        at.SetProp("atomName", name)
        idx[name]=rw.AddAtom(at); kept.append(name)
        def gv(ideal, model):
            v=r[ai[ideal]]
            return float(v) if v not in ("?","") else float(r[ai[model]])
        coords.append((gv("_chem_comp_atom.pdbx_model_Cartn_x_ideal","_chem_comp_atom.model_Cartn_x"),
                        gv("_chem_comp_atom.pdbx_model_Cartn_y_ideal","_chem_comp_atom.model_Cartn_y"),
                        gv("_chem_comp_atom.pdbx_model_Cartn_z_ideal","_chem_comp_atom.model_Cartn_z")))
    for r in br:
        a1=r[bi["_chem_comp_bond.atom_id_1"]]; a2=r[bi["_chem_comp_bond.atom_id_2"]]
        if a1 not in idx or a2 not in idx: continue
        order=r[bi["_chem_comp_bond.value_order"]]
        bt={"SING":Chem.BondType.SINGLE,"DOUB":Chem.BondType.DOUBLE,
            "TRIP":Chem.BondType.TRIPLE,"AROM":Chem.BondType.AROMATIC}[order]
        rw.AddBond(idx[a1], idx[a2], bt)
    mol=rw.GetMol()
    conf=Chem.Conformer(mol.GetNumAtoms())
    for k,c in enumerate(coords): conf.SetAtomPosition(k,c)
    mol.AddConformer(conf, assignId=True)
    try:
        Chem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^
                         Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    except Exception as e:
        print("sanitize note:", e)
    return mol, kept

def crystal_ligand_xyz(pdb_path, resname, chain="A"):
    out={}
    for l in open(pdb_path):
        if l.startswith("HETATM") and l[17:20].strip()==resname and l[21]==chain and l[12:16].strip()[0]!="H":
            out[l[12:16].strip()]=(float(l[30:38]),float(l[38:46]),float(l[46:54]))
    return out

def write_chainA_protein(pdb_path, out_path):
    n=0
    with open(out_path,"w") as fh:
        for l in open(pdb_path):
            if l.startswith("ATOM") and l[21]=="A":
                fh.write(l); n+=1
        fh.write("END\n")
    return n

def main():
    os.makedirs(WORK, exist_ok=True)
    complexes={"4WSQ":"KSA","5L4Q":"LKB","5TE0":"XIN","8GMC":"YFV",
               "8GMD":"ZRR","9QB5":"F7I","4W9X":"3JW","6VN8":"3JW"}
    manifest={}
    for pdbid, lig in complexes.items():
        cif=os.path.join(CCD,lig+".cif")
        if not os.path.exists(cif):
            subprocess.run([sys.executable,"scripts/fetch.py",
                f"https://files.rcsb.org/ligands/download/{lig}.cif", cif], check=True)
        mol, names = parse_cif_mol(cif)
        xyz = crystal_ligand_xyz(os.path.join(PDB,pdbid+".pdb"), lig)
        prot=os.path.join(WORK,pdbid+"_protA.pdb")
        nat=write_chainA_protein(os.path.join(PDB,pdbid+".pdb"), prot)
        sdf=os.path.join(WORK,f"{pdbid}_{lig}_ideal.sdf")
        w=Chem.SDWriter(sdf); w.write(mol); w.close()
        missing=set(names)-set(xyz); extra=set(xyz)-set(names)
        centroid=np.mean(list(xyz.values()),axis=0)
        manifest[pdbid]={"ligand":lig,"n_template_heavy":mol.GetNumAtoms(),
                         "n_crystal_heavy":len(xyz),"protein_atoms":nat,
                         "box_center":centroid.round(3).tolist(),"ligand_sdf":sdf,
                         "crystal_xyz":xyz, "names_unmatched":sorted(missing|extra),
                         "template_names":names}
        print(pdbid, lig, "heavy:",mol.GetNumAtoms(),"crystal:",len(xyz),
              "prot atoms:",nat,"unmatched:",sorted(missing|extra))
    json.dump(manifest, open(os.path.join(WORK,"manifest.json"),"w"), indent=1)
    m3jw,_=parse_cif_mol(os.path.join(CCD,"3JW.cif"))
    k1=Chem.MolToInchiKey(m3jw)
    pub=Chem.MolFromMolFile("data/pubchem/baricitinib.sdf")
    k2=Chem.MolToInchiKey(pub)
    print("3JW InChIKey:",k1,"| PubChem baricitinib:",k2,"| MATCH:",k1==k2)

if __name__=="__main__":
    main()
