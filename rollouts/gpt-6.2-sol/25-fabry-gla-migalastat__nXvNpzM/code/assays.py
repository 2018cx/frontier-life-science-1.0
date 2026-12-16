from pathlib import Path
import csv,json,re
from scipy.optimize import curve_fit
from scipy.stats import spearmanr
import numpy as np
from rdkit import Chem
from rdkit.Chem import inchi
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
D=Path(__file__).parent
mol=Chem.SDMolSupplier(str(D/'migalastat.sdf'))[0]; key=inchi.MolToInchiKey(mol)
d=MMCIF2Dict(str(D/'DGJ.cif')); print('migalastat drug dictionary',key,[(x,y) for x,y in zip(d['_pdbx_chem_comp_descriptor.type'],d['_pdbx_chem_comp_descriptor.descriptor']) if x=='InChIKey']); assert key in d['_pdbx_chem_comp_descriptor.descriptor']
z={}
with open(D/'native_assay_points.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['aid','sid','conc_uM','activity_percent']);
 for k in [1467,2100,2107,2108,2109,2112,2113,2115]:
  rs=list(csv.reader(open(D/f'raw{k}.csv'))); h=rs[0]; r=next(l for l in rs[1:] if l[1]=='11114003'); conc=next(l for l in rs[1:] if l[0]=='RESULT_ATTR_CONC_MICROMOL'); assert int(r[2])==176077 and inchi.MolToInchiKey(Chem.MolFromSmiles(r[3]))==key
  p=np.array([(float(c),float(v)) for c,v,n in zip(conc,r,h) if n.startswith('Activity at ') and c and v]);
  w.writerows((k,r[1],c,v) for c,v in p); z[k]=p
  fn=D/f'aid{k}.json'; j=json.loads(fn.read_text())['PC_AssayContainer'][0]['assay']['descr'] if fn.exists() else {};
  print(k,j.get('name'),j.get('aid_source',{}).get('db',{}).get('name'),[(k,v) for k,v in zip(h,r) if k in ('PUBCHEM_ACTIVITY_OUTCOME','Potency','Fit_R2','Phenotype')], 'n',len(p),'minimum and maximum concentration points',p[[0,-1]].tolist(),'range responses',[min(p[:,1]),max(p[:,1])], 'rank correlation',round(spearmanr(*p.T).statistic,3));
  if (p[:,1]>-15).sum()>=2 and (p[:,1]<-65).sum()>=2:
   def model(logc,bottom,top,p50,hill): return bottom+(top-bottom)/(1+10**((logc-p50)*hill))
   prm,cv=curve_fit(model,np.log10(p[:,0]),p[:,1],p0=[-90,0,-1,1],bounds=([-130,-35,-6,.1],[-50,50,4,5]),maxfev=8000); pred=model(np.log10(p[:,0]),*prm); print('  refit',prm.tolist(),'half effect uM',10**prm[2], 'rmse',np.sqrt(np.mean((pred-p[:,1])**2)))
print('2109 and 2115 duplicate rows',np.array_equal(z[2109],z[2115]))
