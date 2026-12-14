import pandas as pd, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, average_precision_score

bb=pd.read_csv('/app/data/raw/BBBP.csv')
bb['mol']=bb['smiles'].apply(Chem.MolFromSmiles)
bb=bb[bb['mol'].notna()].reset_index(drop=True)
print('BBBP n=',len(bb),'permeable frac=%.3f'%bb.p_np.mean())
def fp(m): return AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048)
X=np.array([fp(m) for m in bb.mol]); y=bb.p_np.values

queries={'crizotinib':'C[C@@H](Oc1cc(-c2cnn(C3CCNCC3)c2)cnc1N)c1c(Cl)ccc(F)c4Cl'.replace('c4Cl','c1Cl'),
 'CB-839 (telaglenastat)':'O=C(Cc1cccc(OC(F)(F)F)c1)Nc1ccc(CCCCc2nnc(NC(=O)Cc3ccccn3)s2)nn1',
 'BPTES':'O=C(Cc1ccccc1)Nc1nnc(CCSCCc2nnc(NC(=O)Cc3ccccc3)s2)s1',
 'DON':'CC(=O)CC[C@H](N)C(=O)O',
 'donepezil (CNS ref)':'COc1cc2c(cc1OC)C(c1ccccc1)C1(CCN(C)CC1)CC2',
 'memantine (CNS ref)':'NC12CC3CC(CC(C3)C1)C2',
 'fluoxetine (CNS ref)':'CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1',
 'loperamide (P-gp, low BBB)':'CN(C)CC[C@H](C(c1ccc(Cl)cc1)(c1ccccc1)OC(=O)N1CCC(C#N)(c2ccccc2)CC1)OC',
 'paclitaxel (no BBB)':'CC1=C2C(C(=O)C3(C)CCC4C(C)C(OC(=O)C5=CC=CC=C5)C4(C)CC3C2OC(=O)C2=CC=CC=C2)C(C)(C(=O)O)C1OC(=O)C(O)C(NC(=O)C(O)C(N(C)C(=O)OC(C)(C)C)C)C',
 'imatinib (P-gp substrate)':'Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1NC(=O)c1ccc(NC)cc1',
 'vincristine (no BBB)':'CC[C@]1(C(=O)OC)C[C@@H]2C[C@@H]([C@H](C(=O)OC)[C@@](C[C@@H](C3=CC(=C(C=C3)OC)OC)[C@]2(CCN2CCC=CC2)C1)(C)O)OC(=O)[C@H](C(C)C)N(C)C=O'}
qm={k:Chem.MolFromSmiles(v) for k,v in queries.items()}
for k,m in qm.items():
    if m is None: print('BAD SMILES',k)
# hold out exact structural matches (tanimoto=1) just in case
qfps={k:fp(m) for k,m in qm.items()}
from rdkit import DataStructs
hold=set()
for i,m in enumerate(bb.mol):
    b=fp(m)
    for k,q in qfps.items():
        if DataStructs.TanimotoSimilarity(b,q)>=0.95: hold.add(i); print('near-dup in BBBP:',k,'~',bb.name.iloc[i],DataStructs.TanimotoSimilarity(b,q))
keep=[i for i in range(len(bb)) if i not in hold]
Xtr,ytr=X[keep],y[keep]
clf=RandomForestClassifier(n_estimators=400,random_state=7,n_jobs=4,class_weight='balanced')
skf=StratifiedKFold(5,shuffle=True,random_state=7)
oof=cross_val_predict(clf,Xtr,ytr,cv=skf,method='predict_proba',n_jobs=1)[:,1]
print('5-fold CV AUC=%.3f  AP=%.3f  balanced-acc=%.3f'%(roc_auc_score(ytr,oof),average_precision_score(ytr,oof),balanced_accuracy_score(ytr,(oof>0.5).astype(int))))
clf.fit(Xtr,ytr)
rows=[]
for k,m in qm.items():
    prob=clf.predict_proba(np.array(fp(m)).reshape(1,-1))[0,1]
    rows.append(dict(compound=k, BBB_permeable_prob=round(prob,3),
        MW=Descriptors.MolWt(m), logP=Crippen.MolLogP(m), TPSA=rdMolDescriptors.CalcTPSA(m),
        HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m),
        rotB=rdMolDescriptors.CalcNumRotatableBonds(m)))
res=pd.DataFrame(rows)
# simple CNS MPO-lite (Bickerton-style clipped desirability on MW, logP, TPSA, HBD)
def mpo(r):
    dMW=max(0,1-abs(r.MW-400)/180); dLogP=max(0,1-abs(r.logP-2.5)/2.5)
    dTPSA=max(0,1-abs(r.TPSA-50)/70); dHBD=max(0,1-abs(r.HBD-1)/3)
    return round(100*(dMW+dLogP+dTPSA+dHBD)/4,1)
res['CNS_MPO_lite']=res.apply(mpo,axis=1)
res.to_csv('/app/analysis/link2/results/bbb_predictions.csv',index=False)
print(res.to_string(index=False))
