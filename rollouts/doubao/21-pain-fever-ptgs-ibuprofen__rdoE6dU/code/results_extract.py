import pandas as pd, numpy as np, gzip, json
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, rdMolDescriptors

# ---------- ibuprofen chemistry, self-computed ----------
m=Chem.MolFromMolFile("data/ibuprofen_3d.sdf")
Chem.AssignStereochemistry(m, force=True, cleanIt=True)
props={"smiles":Chem.MolToSmiles(m),"formula":rdMolDescriptors.CalcMolFormula(m),
 "MW":round(Descriptors.MolWt(m),2),"logP_Crippen":round(Descriptors.MolLogP(m),2),
 "TPSA":round(Descriptors.TPSA(m),2),"HBD":Descriptors.NumHDonors(m),"HBA":Descriptors.NumHAcceptors(m),
 "rotatable_bonds":Descriptors.NumRotatableBonds(m),
 "chiral_centers":Chem.FindMolChiralCenters(m,includeUnassigned=True)}
print(json.dumps(props,indent=1)); json.dump(props,open("results/ibuprofen_props.json","w"),indent=1)

# ---------- GSE281503 hypothalamus Ptgs per-sample counts ----------
g=pd.read_csv("geo/gse281503_per_gene.tsv",sep="\t").set_index("feature")
cc=[c for c in g.columns if c.endswith("__counts")]
sub=g.loc[["Ptgs1","Ptgs2","Actb","Gapdh"],cc].rename(columns=lambda c:c.replace("__counts",""))
sub.to_csv("results/GSE281503_persample_counts.tsv",sep="\t")
print("\nGSE281503 per-sample counts:\n",sub.to_string())

# ---------- GSE333270 PTGS per-sample log2 counts ----------
d=pd.read_csv("geo/GSE333270_log2_gene_count.tsv.gz",sep="\t").rename(columns={"gene":"entrez"})
hm={}
with gzip.open("geo/Homo_sapiens.gene_info.gz","rt") as f:
    next(f)
    for line in f:
        p=line.rstrip("\n").split("\t"); hm[p[1]]=p[2]
d["sym"]=d.entrez.astype(str).map(hm); d=d.dropna(subset=["sym"]).drop_duplicates("sym").set_index("sym")
cols=[c for c in d.columns if "WT-LPS-DMSO" in c or "WT-control" in c or "WT-DMSO" in c]
d.loc[["PTGS1","PTGS2","PTGES","IL6"],cols].to_csv("results/GSE333270_persample.tsv",sep="\t")
print("\nGSE333270 (log2 gene counts):\n",d.loc[["PTGS1","PTGS2","PTGES"],cols].round(2).to_string())
