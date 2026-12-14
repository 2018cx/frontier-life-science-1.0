"""Davis et al. 2011 KINOMEscan Kd panel (raw matrix re-analysis). Imatinib = CID 5291."""
import numpy as np, pandas as pd, json
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from scipy.stats import spearmanr
D="/app/analysis/data/davis"
lig=json.load(open(f"{D}/ligands.json")); pro=json.load(open(f"{D}/proteins.json"))
K=pd.read_csv(f"{D}/kd_matrix.txt",sep=r"\s+",header=None).T
targets=list(pro.keys())
assert K.shape==(len(targets),len(lig)), K.shape
K.columns=list(lig.keys()); K.index=targets
# identity check
smi=lig["5291"]
mol=Chem.MolFromSmiles(smi)
print("CID 5291 InChIKey:",Chem.MolToInchiKey(mol),"| formula:",rdMolDescriptors.CalcMolFormula(mol))
print("matches RCSB STI key KTUFNOKKBVMGRW-UHFFFAOYSA-N:",Chem.MolToInchiKey(mol)=="KTUFNOKKBVMGRW-UHFFFAOYSA-N")
ima=K["5291"].astype(float)
CENSORED=10000.0
meas=ima[ima<CENSORED]
print(f"\ntargets in panel: {len(ima)} | quantified Kd<10uM: {len(meas)} ({len(meas)/len(ima)*100:.1f}%)")
print("ABL1 wild-type Kd =",ima.get("ABL1"),"nM")
abl=ima["ABL1"]
print("\n=== ABL1 variants (measured resistance from raw Kd) ===")
for t in targets:
    if t.startswith("ABL1"):
        v=ima[t]; print(f"{t:16s} Kd={v:8.0f} nM {'(censored, >=10uM)' if v>=CENSORED else ''} fold vs WT={v/abl:7.1f}")
print("\n=== 20 tightest imatinib targets (Davis Kd, nM) ===")
top=ima.sort_values().head(20)
for t,v in top.items(): print(f"{t:18s} {v:8.0f}")
rank=int((ima<abl).sum())+1
print(f"\nABL1 WT rank: {rank} of {len(ima)} targets | targets tighter than ABL1: {rank-1}")
# thresholds
for thr in (100,300,1000):
    print(f"targets with Kd <= {thr} nM: {(ima<=thr).sum()}")
# named comparators
print("\n=== named comparators ===")
for t in ["ABL1","ABL2","KIT","PDGFRA","PDGFRB","DDR1","DDR2","SRC","EGFR","BRAF","MAP4K5"]:
    if t in ima.index: print(f"{t:8s} Kd={ima[t]:8.0f} nM")
# orthogonal agreement with Klaeger
kl=pd.read_csv("/app/analysis/output/klaeger_refit_all.csv")
shared=pd.DataFrame({"davis":ima}).join(kl.set_index("gene")[["ec50","their_appKd"]],how="inner").dropna()
shared=shared[shared.davis<CENSORED]
rho=spearmanr(np.log(shared.davis),np.log(shared.their_appKd))
print(f"\nDavis Kd vs Klaeger appKd agreement (n={len(shared)} shared targets): Spearman rho={rho.statistic:.3f} p={rho.pvalue:.1e}")
print(shared.reindex(["ABL1","ABL2","DDR1","DDR2","SRC","EGFR"]).dropna().to_string())
ima.to_csv("/app/analysis/output/davis_imatinib_kd.csv",header=["Kd_nM"])
