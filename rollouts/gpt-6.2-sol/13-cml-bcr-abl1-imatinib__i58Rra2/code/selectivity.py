from pathlib import Path
import json,pickle
import numpy as np,pandas as pd
p=Path('analysis/raw'); pub=json.loads((p/'imatinib.json').read_text())['PropertyTable']['Properties'][0]; d=json.loads((p/'ligands_can.txt').read_text()); names=list(json.loads((p/'proteins.txt').read_text())); k=str(pub['CID']); assert d[k]==pub['ConnectivitySMILES'];
# This public matrix is an old protocol-2 NumPy pickle; block any unrelated globals.
class NumericUnpickler(pickle.Unpickler):
 def find_class(self,m,n):
  if (m,n) not in {('numpy.core.multiarray','_reconstruct'),('numpy','ndarray'),('numpy','dtype'),('_codecs','encode')}: raise ValueError((m,n))
  return super().find_class(m,n)
with (p/'Y').open('rb') as f: y=NumericUnpickler(f,encoding='latin1').load()
assert y.shape==(len(d),len(names)); i=list(d).index(k); q=pd.Series(y[i],index=names,name='Kd_nM_encoded').sort_values(); q.to_csv('analysis/tables/imatinib_kinase_panel.csv',index_label='construct')
print('shape/CID/row0',y.shape,k,i); print('fusion labels',[n for n in names if 'BCR' in n]);print('matrix maximum',np.nanmax(y),'number rows with max',sum(np.any(y==10000,axis=1)));print('imatinib results',len(q),'encoded ceiling',sum(q==10000),'median encoded (not estimated)',np.median(q));
for t in (10,30,100,1000):
 print('Kd <=',t, int((q<=t).sum()), 'fraction',float((q<=t).mean()),q[q<=t].index.tolist() if t<=100 else '')
print(q[q.index.isin(['DDR1','ABL1','ABL1p','ABL2','DDR2','KIT','PDGFRA','PDGFRB','CSF1R','LCK','SRC','ABL1(T315I)','ABL1(T315I)p'])].to_string()); print('p/nonp',q.ABL1p/q.ABL1,'ceiling/WT',1e4/q.ABL1)
