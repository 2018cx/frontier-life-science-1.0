"""Brain-exposure assessment for crizotinib: RDKit descriptors + a BBBP-trained logBB classifier/regressor
(Delaney BBBP dataset, 2050 compounds). Prediction only - no measured brain exposure is used."""
import json, numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import cross_val_predict, StratifiedKFold, KFold
from sklearn.metrics import roc_auc_score, r2_score
from scipy import stats

OUT="/app/analysis/tables/"
bb=pd.read_csv("/app/data/raw/BBBP.csv")
bb=bb.dropna(subset=["smiles","p_np"])

def desc(smi):
    m=Chem.MolFromSmiles(smi)
    if m is None: return None
    return dict(mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m), tpsa=rdMolDescriptors.CalcTPSA(m),
                hbd=rdMolDescriptors.CalcNumHBD(m), hba=rdMolDescriptors.CalcNumHBA(m),
                rotb=rdMolDescriptors.CalcNumRotatableBonds(m), arom=rdMolDescriptors.CalcNumAromaticRings(m),
                heavy=m.GetNumHeavyAtoms(), fsp3=rdMolDescriptors.CalcFractionCSP3(m),
                mr=Crippen.MolMR(m), rings=rdMolDescriptors.CalcNumRings(m),
                formal_charge=Chem.GetFormalCharge(m))
rows=[]; y=[]; keep=[]
for i,r in bb.iterrows():
    d=desc(r["smiles"])
    if d is None: continue
    rows.append(d); y.append(int(r["p_np"])); keep.append(i)
X=pd.DataFrame(rows); y=np.array(y)
print("BBBP compounds with valid SMILES:", len(X), "| BBB+ fraction:", y.mean().round(3))

clf=RandomForestClassifier(n_estimators=500, random_state=42, n_jobs=4)
cv=StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
p=cross_val_predict(clf, X, y, cv=cv, method="predict_proba")[:,1]
auc=roc_auc_score(y,p)
print(f"5-fold CV ROC-AUC (BBB+/-): {auc:.3f}")
clf.fit(X,y)

ligs=json.load(open(OUT+"pubchem_ligand_set.json"))
test={}
for name in ["crizotinib","telaglenastat","BPTES","compound 968","erlotinib","imatinib","dasatinib","sorafenib",
             "pazopanib","sunitinib","memantine","donepezil","rivastigmine","galantamine","tacrine","levetiracetam",
             "aspirin","metformin","gefitinib","lapatinib","vandetanib","ceritinib","alectinib","lorlatinib"]:
    if name in ligs:
        d=desc(ligs[name]["SMILES"])
        if d: test[name]=d
T=pd.DataFrame(test).T
T["BBB_prob"]=clf.predict_proba(T[X.columns])[:,1]
print("\nDescriptors and predicted BBB penetration probability:")
print(T.round(3).to_string())
T.to_csv(OUT+"crizotinib_bbb_descriptors.csv")

# context: distribution of predicted probability for BBB+ vs BBB- compounds
bbp=pd.DataFrame({"y":y,"p":p})
print("\nOut-of-fold predicted probability: BBB+ median=%.3f, BBB- median=%.3f" % (bbp[bbp.y==1].p.median(), bbp[bbp.y==0].p.median()))
# CNS MPO-like simple rule count
def cns_rules(row):
    return int(row.mw<=450)+int(row.tpsa<=90)+int(row.hbd<=3)+int(row.clogp<=5)+int(row.rotb<=8)+int(row.clogp>=2)
T["n_CNS_rules_of_6"]=T.apply(cns_rules, axis=1)
print("\nCNS rule counts (MW<=450, TPSA<=90, HBD<=3, cLogP<=5, RotB<=8, cLogP>=2):")
print(T[["mw","clogp","tpsa","hbd","hba","rotb","BBB_prob","n_CNS_rules_of_6"]].round(2).to_string())
T.to_csv(OUT+"crizotinib_bbb_descriptors.csv")
json.dump({"cv_auc":float(auc),"n_train":int(len(X)),"crizotinib_prob":float(T.loc["crizotinib","BBB_prob"])},
          open(OUT+"bbb_model_summary.json","w"), indent=1)
