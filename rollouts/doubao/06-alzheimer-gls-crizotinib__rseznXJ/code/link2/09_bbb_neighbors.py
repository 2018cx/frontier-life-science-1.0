import pandas as pd, numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem import AllChem
from rdkit import DataStructs
bb=pd.read_csv('/app/data/raw/BBBP.csv'); bb['mol']=bb.smiles.apply(Chem.MolFromSmiles); bb=bb[bb.mol.notna()].reset_index(drop=True)
def fp(m): return AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048)
fps=[fp(m) for m in bb.mol]
crz=Chem.MolFromSmiles('C[C@@H](Oc1cc(-c2cnn(C3CCNCC3)c2)cnc1N)c1c(Cl)ccc(F)c1Cl')
q=fp(crz)
sims=np.array([DataStructs.TanimotoSimilarity(q,f) for f in fps])
idx=np.argsort(sims)[::-1][:15]
print('15 nearest BBBP neighbors of crizotinib (Tanimoto, label 1=permeable):')
for i in idx:
    print(f'{sims[i]:.3f}  p_np={bb.p_np.iloc[i]}  {bb.name.iloc[i][:45]}')
nb=bb.iloc[idx[:15]]
print('\nneighbor permeable fraction: %.2f (dataset baseline %.3f)'%(nb.p_np.mean(), bb.p_np.mean()))
# descriptor distributions among classes
for col,fn in [('MW',lambda m:Descriptors.MolWt(m)),('logP',lambda m:Crippen.MolLogP(m)),('TPSA',lambda m:rdMolDescriptors.CalcTPSA(m))]:
    bb[col]=bb.mol.apply(fn)
print('\nBBBP class descriptor medians:')
print(bb.groupby('p_np')[['MW','logP','TPSA']].median().round(2))
print('\ncrizotinib: MW=450.3 logP=5.04 TPSA=78.0; percentiles among permeable class:')
perm=bb[bb.p_np==1]
for col,val in [('MW',450.345),('logP',5.038),('TPSA',77.99)]:
    print(f'{col}: {(perm[col]<val).mean()*100:.0f}th pct of permeable compounds')
