import sys; sys.path.insert(0,'.')
from struct_tools import *
import numpy as np, json
from Bio.PDB.SASA import ShrakeRupley
from Bio.SVDSuperimposer import SVDSuperimposer
import cavity as cv

def ligand_atoms(struct, resname):
    for ch in struct[0]:
        for r in ch.get_residues():
            if r.resname==resname: return r
    return None

def sasa_of(struct, resname):
    """SASA of the ligand in isolation and in the complex"""
    s = load(struct.get_id()) if isinstance(struct,str) else struct
    lig = ligand_atoms(s, resname)
    # free ligand
    import copy
    from Bio.PDB.Structure import Structure
    from Bio.PDB.Model import Model
    s2 = Structure("x"); m = Model(0); s2.add(m)
    ch = copy.deepcopy(list(s[0])[0])
    for r in list(ch.get_residues()):
        if r.resname != resname: ch.detach_child(r.id)
    m.add(ch)
    sr = ShrakeRupley(); sr.compute(s2, level="A")
    free = sum(a.sasa for r in s2.get_residues() for a in r.get_atoms())
    # complex
    sr2 = ShrakeRupley(); sr2.compute(s, level="A")
    comp = sum(a.sasa for r in s.get_residues() for a in r.get_atoms() if r.resname==resname)
    per_atom = {a.get_name(): a.sasa for r in s.get_residues() if r.resname==resname for a in r.get_atoms()}
    return free, comp, per_atom, lig

if __name__=="__main__":
    ref = load("8HEZ")
    ref_ca = cv.ca_dict(ref)
    lig = ligand_atoms(ref,"LE6")
    lig_atoms = np.array([a.coord for a in atoms(lig)])
    core = json.load(open("/app/analysis/out/state_analysis.json"))["core"]
    for pid, resname, gene in [("8HEZ","LE6","SGLT2"),("8HG7","LFL","SGLT2"),("8HDH","L3R","SGLT2"),("7VSI","7R3","SGLT2"),
                              ("8HB0","KZ3","SGLT2"),("8HIN","LN9","SGLT2"),("9KKQ","A1EFW","SGLT2"),
                              ("9KMN","A1EFW","SGLT2"),("7YNJ","GYP","SGLT2"),("7YNI","KQC","SGLT1"),("7WMV","1YI","SGLT1")]:
        s = load(pid); ca = cv.ca_dict(s)
        common=[r for r in core if r in ca and r in ref_ca]
        sup=SVDSuperimposer(); sup.set(np.array([ref_ca[r] for r in common]), np.array([ca[r] for r in common])); sup.run()
        rot,tran=sup.get_rotran()
        free, comp, per_atom, l = sasa_of(s, resname)
        n, pmin, pmax, _ = cv.mem_normal(s, cv.TM2 if gene=="SGLT2" else cv.TM1, cv.TOPO2)
        # projection of ligand atoms along the membrane normal relative to the TM centre
        tm_pts = np.array([ca[p] for a,b,_ in (cv.TM2 if gene=="SGLT2" else cv.TM1) for p in range(a,b+1) if p in ca])
        centre = float(np.mean(tm_pts @ n))
        proj = {a.get_name(): float(a.coord @ n - centre) for a in atoms(l)}
        buried = 1 - comp/free if free>0 else float("nan")
        print(f"{pid} {resname}: ligand SASA free={free:6.1f} complex={comp:6.1f} buried={buried*100:5.1f}%  "
              f"projection along membrane normal (A, + = extracellular): min={min(proj.values()):5.1f} max={max(proj.values()):5.1f} mean={np.mean(list(proj.values())):5.1f}")
