import numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer
p = PDBParser(QUIET=True)

def get_chain(pdb, ch="A"):
    return PDBParser(QUIET=True).get_structure(pdb, f"data/{pdb}.pdb")[0][ch]

def cas(chain):
    return {r.id[1]: r["CA"] for r in chain if r.id[0]==" " and "CA" in r}

def align(mobile_id, target_id, ch_m="A", ch_t="A"):
    m, t = get_chain(mobile_id, ch_m), get_chain(target_id, ch_t)
    cm, ct = cas(m), cas(t)
    common = sorted(set(cm)&set(ct))
    sup = Superimposer()
    sup.set_atoms([ct[k] for k in common], [cm[k] for k in common])
    sup.apply([m])  # move mobile onto target
    return sup.rms, m, t, common

def rmsd_atoms(atoms1, atoms2):
    return float(np.sqrt(np.mean([np.sum((a.coord-b.coord)**2) for a,b in zip(atoms1,atoms2)])))

pocket = [47,92,93,134,142,143,168,170,203,206,207,227,231,267]
rows, perres = [], {}
pairs = [("3S5Y","3GXN"),("3TV8","3GXN"),("3S5Y","3HG2"),("3TV8","3HG2"),
         ("3S5Y","3TV8"),("3HG5","3S5Y"),("3HG3","3S5Y"),("3HG2","3GXN")]
for mob, tgt in pairs:
    rms, m, t, common = align(mob, tgt)
    # backbone heavy atoms N CA C O
    bm, bt = [], []
    for k in common:
        for an in ("N","CA","C","O"):
            if an in m[k] and an in t[k]:
                bm.append(m[k][an]); bt.append(t[k][an])
    bb = rmsd_atoms(bm, bt)
    # all side-chain heavy in pocket
    sm, st = [], []
    for k in common:
        if k in pocket:
            for an in m[k].child_dict:
                if an in t[k] and an not in ("N","CA","C","O","H"):
                    sm.append(m[k][an]); st.append(t[k][an])
    sc = rmsd_atoms(sm, st)
    rows.append(dict(pair=f"{mob} vs {tgt}", CA_rms=round(rms,3), backbone_rms=round(bb,3), pocket_sidechain_rms=round(sc,3), n_res=len(common)))
    # per-residue CA displacement
    perres[f"{mob}_vs_{tgt}"] = {k: float(np.linalg.norm(m[k]["CA"].coord-t[k]["CA"].coord)) for k in common}

df = pd.DataFrame(rows)
print(df.to_string(index=False))
df.to_csv("results/rmsd_pairs.csv", index=False)

# detailed per-residue for apo vs bound
pr = pd.DataFrame(perres)
pr.to_csv("results/per_residue_ca_displacement.csv")
for col in ["3S5Y_vs_3GXN","3TV8_vs_3GXN"]:
    top = pr[col].sort_values(ascending=False).head(15)
    print(f"\nTop CA displacements {col}:")
    print(top.round(2).to_string())
    pk = pr.loc[pr.index.isin(pocket), col]
    print(f"mean pocket CA disp={pk.mean():.2f} A; whole-chain mean={pr[col].mean():.2f} A; median={pr[col].median():.2f} A")

# ligand pose RMSDs (proteins aligned on CA first, then compare same-named ligand atoms)
def lig_rmsd(pdb1, pdb2, lig1, lig2):
    rms, m, t, common = align(pdb1, pdb2)
    l1 = [r for r in m.get_residues() if r.resname==lig1][0]
    l2 = [r for r in t.get_residues() if r.resname==lig2][0]
    names = sorted(set(a.name for a in l1)&set(a.name for a in l2))
    d = [np.sum((l1[n].coord-l2[n].coord)**2) for n in names]
    return round(float(np.sqrt(np.mean(d))),2), names
for pair, ligs in [(("3TV8","3S5Y"),("DGJ","DGJ")), (("3HG5","3S5Y"),("GAL","DGJ")), (("3HG3","3S5Y"),("2PE","DGJ"))]:
    r, names = lig_rmsd(*pair, *ligs)
    print(f"\nligand RMSD {pair[0]}/{ligs[0]} vs {pair[1]}/{ligs[1]} ({len(names)} matched atoms): {r} A")
