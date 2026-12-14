import sys, json, numpy as np
sys.path.insert(0,"/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, ligand_residues, residue_atoms

aa3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
       "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
       "TYR":"Y","VAL":"V"}
WT = "GPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE"
expected = {"3TCT":[],"6E6Z":[],"4HIS":{122:"I"},"6E72":{30:"M"},"6E77":{38:"A"},
            "6FFT":{52:"P"},"8YQD":{97:"S"}}
summary = {}
for pdb_id in ["3TCT","6E6Z","4HIS","6E72","6E77","6FFT","8YQD"]:
    model = load_tetramer(pdb_id)
    chainA = {r.id[1]: aa3.get(r.get_resname(),"X") for r in protein_residues(model["A"])}
    muts = {pos: aa for pos, aa in chainA.items() if 1 <= pos <= 127 and WT[pos-1] != aa}
    ligs = ligand_residues(model, "3MI")
    p_atoms = [a for r in protein_residues(model) for a in residue_atoms(r) if a.element != "H"]
    P = np.array([a.get_coord() for a in p_atoms])
    pockets, occ = [], []
    for res in ligs:
        lh = [a for a in residue_atoms(res, all_altlocs=True) if a.element != "H"]
        occ += [round(float(a.occupancy),2) for a in lh]
        L = np.array([a.get_coord() for a in lh])
        d = np.linalg.norm(P[:,None,:]-L[None,:,:], axis=2).min(axis=1)
        idx = np.where(d<=4.5)[0]
        pockets.append({"chains": sorted({p_atoms[i].parent.parent.id for i in idx}),
                        "residues": sorted({p_atoms[i].parent.id[1] for i in idx}),
                        "min_distance_A": round(float(d.min()),2)})
    summary[pdb_id] = {"mutations_found": muts, "expected": expected[pdb_id],
                       "mutation_check_ok": muts == expected[pdb_id],
                       "n_ligands": len(ligs),
                       "occupancy_range": [min(occ), max(occ)] if occ else None,
                       "pockets": pockets}
json.dump(summary, open("/app/analysis/results/cross_structure.json","w"), indent=1)
for k,v in summary.items():
    pk = [(p["chains"], p["min_distance_A"], len(p["residues"])) for p in v["pockets"]]
    print(k, "muts:", v["mutations_found"], "ok:", v["mutation_check_ok"],
          "| n_lig:", v["n_ligands"], "occ:", v["occupancy_range"], "| pockets:", pk)
# pocket residue set consistency across tetrameric structures
base = None
for k,v in summary.items():
    for p in v["pockets"]:
        s=set(p["residues"])
        if base is None: base=s
        print(k, "pocket set Jaccard vs reference:", round(len(s&base)/len(s|base),3))
