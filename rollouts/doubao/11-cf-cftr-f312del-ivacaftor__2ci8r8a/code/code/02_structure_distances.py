"""Parse 6O2P mmCIF atom_site table; locate Phe312 and VX7 (ivacaftor);
compute binding-pocket composition and F312-VX7 distances from coordinates."""
import numpy as np, pandas as pd

CIF = "/app/analysis/data/6O2P.cif"
rows, cols = [], None
with open(CIF) as fh:
    in_loop, header = False, []
    for line in fh:
        if line.startswith("loop_"):
            in_loop, header = True, []
            continue
        if in_loop and line.startswith("_atom_site."):
            header.append(line.strip()); continue
        if in_loop and header and line.startswith("_atom_site.") is False and line.strip() and not line.startswith("_"):
            vals = line.split()
            if len(vals) == len(header):
                rows.append(vals); continue
            if vals and vals[0] in ("#",):
                in_loop = False
cols = [h.split(".",1)[1] for h in header]
df = pd.DataFrame(rows, columns=cols)
for c in ["Cartn_x","Cartn_y","Cartn_z","occupancy"]:
    df[c] = pd.to_numeric(df[c], errors="coerce")
print("atom_site rows:", len(df), "| columns:", cols)
print("chains (label_asym_id):", sorted(df.label_asym_id.unique()))
print("compounds present:", sorted(df.label_comp_id.unique())[:30])

cftr = df[df.label_comp_id.str.len() == 3].copy()  # amino-acid CCD IDs are 3-letter
cftr["resseq"] = pd.to_numeric(cftr.auth_seq_id, errors="coerce")
f312 = cftr[(cftr.auth_comp_id == "PHE") & (cftr.resseq == 312)]
print("\nPhe312 records: chain(s)=", f312.label_asym_id.unique(), "auth names:", f312.auth_asym_id.unique(),
      "atoms:", sorted(f312.auth_atom_id.unique()), "n=", len(f312))

vx7 = df[df.label_comp_id == "VX7"]
print("\nVX7 instances:", vx7[["label_asym_id","auth_asym_id","label_seq_id","auth_seq_id","occupancy","label_alt_id"]].drop_duplicates().to_dict("records"))
print("VX7 atom count:", len(vx7))

def min_distance(A, B):
    pa = A[["Cartn_x","Cartn_y","Cartn_z"]].to_numpy(float)
    pb = B[["Cartn_x","Cartn_y","Cartn_z"]].to_numpy(float)
    d = np.sqrt(((pa[:,None,:]-pb[None,:,:])**2).sum(-1))
    i, j = np.unravel_index(d.argmin(), d.shape)
    return d.min(), A.iloc[i].auth_atom_id, B.iloc[j].auth_atom_id, d

for _, lig in vx7.drop_duplicates(subset=["label_asym_id","label_seq_id"]).iterrows():
    lig_atoms = vx7[vx7.label_asym_id == lig.label_asym_id]
    dmin, a1, a2, dmat = min_distance(f312, lig_atoms)
    print(f"\nF312 -> VX7 (chain {lig.label_asym_id}): min distance {dmin:.2f} A between {a1} and {a2}")
    # side-chain-only distance
    sc = f312[f312.auth_atom_id.isin(["CG","CD1","CD2","CE1","CE2","CZ"])]
    dsc, s1, s2, _ = min_distance(sc, lig_atoms)
    print(f"F312 sidechain-only -> VX7: {dsc:.2f} A ({s1}-{s2})")
    # nearest 12 protein residues to this VX7 (any atom), using CFTR chain of F312
    chain = f312.label_asym_id.iloc[0]
    prot = cftr[cftr.label_asym_id == chain]
    pp = prot[["Cartn_x","Cartn_y","Cartn_z"]].to_numpy(float)
    lp = lig_atoms[["Cartn_x","Cartn_y","Cartn_z"]].to_numpy(float)
    dd = np.sqrt(((pp[:,None,:]-lp[None,:,:])**2).sum(-1)).min(1)
    prot = prot.assign(mind=dd)
    near = prot.groupby(["resseq","auth_comp_id"]).mind.min().sort_values().head(14)
    print("Nearest CFTR residues to VX7 (min atom distance, A):")
    for (rn, aa), v in near.items():
        flag = " <== F312" if rn == 312 else ""
        print(f"   {aa:>3s} {int(rn):4d}  {v:5.2f}{flag}")
# also locate F508 for orientation
f508 = cftr[(cftr.auth_comp_id=="PHE") & (cftr.resseq==508)]
if len(f508):
    d508,_,_,_ = min_distance(f508, vx7)
    print("\nF508 -> VX7 min distance: %.2f A" % d508)
