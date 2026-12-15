import numpy as np, pandas as pd
from Bio.PDB import PDBParser, ShrakeRupley, NeighborSearch
p = PDBParser(QUIET=True)

MAX_SASA = {"ALA":129,"ARG":274,"ASN":195,"ASP":193,"CYS":167,"GLU":223,"GLN":225,
"GLY":104,"HIS":224,"ILE":197,"LEU":201,"LYS":236,"MET":224,"PHE":240,"PRO":159,
"SER":155,"THR":172,"TRP":285,"TYR":263,"VAL":174}

def features(pdb, ch, lig=None):
    s = p.get_structure(pdb, f"data/{pdb}.pdb")
    chain = s[0][ch]
    sr = ShrakeRupley(n_points=200)
    sr.compute(chain, level="R")
    rows=[]
    lig_atoms=[]
    if lig:
        lig_atoms = [a for r in chain.get_residues() if r.resname==lig for a in r]
    cat = {r.id[1]:r for r in chain if r.id[0]==" " and r.id[1] in (170,231)}
    for r in chain:
        if r.id[0]!=" ": continue
        rn = r.id[1]
        sasa = r.sasa
        rel = sasa/MAX_SASA[r.resname]
        dlig = np.nan
        if lig_atoms:
            dlig = min(float(np.linalg.norm(a.coord-b.coord)) for a in r for b in lig_atoms)
        dcat = min(min(np.linalg.norm(a.coord-c[an].coord) for a in r for an in ("OD1","OD2") if an in c) for c in cat.values()) if cat else np.nan
        rows.append(dict(res=rn, resname=r.resname, sasa=round(sasa,1), rel_sasa=round(rel,3),
                         dist_DGJ=round(dlig,2) if not np.isnan(dlig) else np.nan,
                         dist_catalytic=round(float(dcat),2),
                         plddt=round(r["CA"].bfactor,1) if pdb.startswith("AF") else np.nan))
    df = pd.DataFrame(rows)
    # secondary structure from PDB header records
    ss = {}
    hdr = s.header
    for h in hdr.get("helix",[]):
        for i in range(h["helInit"], h["helEnd"]+1): ss[i]="H"
    for sh in hdr.get("sheet",[]):
        for i in range(sh["sheetInit"], sh["sheetEnd"]+1): ss.setdefault(i,"E")
    df["ss"] = df.res.map(lambda x: ss.get(x,"C"))
    return df

exp = features("3S5Y","A","DGJ")
af  = features("AF-P06280","A")
af = af[["res","rel_sasa","plddt"]].rename(columns={"rel_sasa":"rel_sasa_AF"})
feat = exp.merge(af, on="res", how="outer").sort_values("res")
feat.to_csv("results/residue_features.csv", index=False)
print(feat.head(3).to_string(index=False))
print("rows:", len(feat), "| buried (relSASA<0.10):", (feat.rel_sasa<0.10).sum(),
      "| within 8A of DGJ:", (feat.dist_DGJ<=8).sum(), "| within 4.5A:", (feat.dist_DGJ<=4.5).sum())

# join ClinVar
cv = pd.read_csv("results/gla_clinvar_annotated.tsv", sep="\t", dtype=str)
cv["pos"] = cv.prot.str.extract(r"[A-Z][a-z]{2}(\d+)[A-Z][a-z]{2}").astype("Int64")
mis = cv[cv.consequence=="missense"].copy()
plp_pos = set(mis[mis.bucket.isin(["Pathogenic","Likely pathogenic"])].pos.dropna().astype(int))
ben_pos = set(mis[mis.bucket.isin(["Benign","Likely benign"])].pos.dropna().astype(int))
vus_pos = set(mis[mis.bucket=="VUS"].pos.dropna().astype(int))
feat["has_PLP_missense"] = feat.res.isin(plp_pos)
feat["has_benign_missense"] = feat.res.isin(ben_pos)
feat["has_VUS_missense"] = feat.res.isin(vus_pos)
feat.to_csv("results/residue_features_labeled.csv", index=False)
print("\nP/LP missense residues mappable to 3S5Y (32-421):", sum(1 for x in plp_pos if 32<=x<=421), "of", len(plp_pos))
print("benign missense residues:", sorted(ben_pos))
# catalytic / pocket residue labels
pocket45 = set(feat[feat.dist_DGJ<=4.5].res)
print("\npocket <=4.5A residues:", sorted(pocket45))
print("pathogenic at catalytic residues:", sorted(plp_pos & {170,231}))
print("pathogenic pocket residues:", sorted(plp_pos & pocket45))
print("benign pocket residues:", sorted(ben_pos & pocket45))
