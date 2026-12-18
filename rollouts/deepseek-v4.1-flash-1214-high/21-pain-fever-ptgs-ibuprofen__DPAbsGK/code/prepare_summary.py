import pandas as pd, numpy as np, json, gzip, re
from scipy import stats
from pathlib import Path
# 1) PubChem direct target binding/inhibition summary
pub=pd.read_csv('/app/analysis/pubchem_ibuprofen_assaysummary.csv',comment='#')
mp={'P23219':'PTGS1_human','P05979':'PTGS1_animal','O62664':'PTGS1_animal','Q63921':'PTGS1_animal','P35354':'PTGS2_human','P79208':'PTGS2_animal','Q05769':'PTGS2_animal'}
x=pub[pub['Target Accession'].isin(mp)].copy(); x['group']=x['Target Accession'].map(mp); x['uM']=pd.to_numeric(x['Activity Value [uM]'],errors='coerce')
ic=x[(x['Activity Name']=='IC50')&x['uM'].notna()]
u=ic.groupby(['group','AID'],as_index=False).agg(uM=('uM','median'),assay=('Assay Name','first'))
u.to_csv('/app/analysis/pubchem_direct_IC50_assay_level.csv',index=False)
print('PubChem numeric IC50 rows:',len(ic),'unique assay-target rows:',len(u))
print(u.groupby('group').uM.agg(['count','median','min','max']).round(3).to_string())
print('Same AID paired:')
for aid,g in u.groupby('AID'):
 if g.group.nunique()==2: print(aid,g[['group','uM']].to_dict('records'))
# 2) Fever hypothalamus GSE34673 summary output exists, print
print('\nGSE34673')
print(pd.read_csv('/app/analysis/GSE34673_PTGS_stats.csv').to_string(index=False))
# 3) Rat hypothalamus GSE199231: load complete matrix + metadata
lines=open('/app/analysis/geo199/GSE199231_series_matrix2.txt').read().splitlines()
titles=[v.strip('"') for v in next(l for l in lines if l.startswith('!Sample_title')).split('\t')[1:]]
# map titles to injection and procedure from GSM files
mrow=[]
for i,t in enumerate(titles):
 p=f'/app/analysis/rat_gsm/GSM{5967180+i}.txt'; s=open(p).read()
 gsm=re.search(r'^!Sample_geo_accession = (.+)$',s,re.M).group(1)
 inj=re.search(r'^!Sample_characteristics_ch1 = injection: (.+)$',s,re.M).group(1)
 proc=re.search(r'^!Sample_characteristics_ch1 = procedure: (.+)$',s,re.M).group(1)
 mrow.append((i,gsm,t,inj,proc))
# matrix values
mat={}
start=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin'))
for l in lines[start+1:]:
 if l.startswith('!series_matrix_table_end'): break
 z=l.split('\t');
 if z[0] in ('17761738','17680795'): mat[z[0]]=np.array([float(q) for q in z[1:]])
for g,pid in [('Ptgs1','17761738'),('Ptgs2','17680795')]:
 print('\nRat',g)
 for inj in ['LPS','NaCl']:
  for proc in ['NaCl_injection','celecoxib_injection','SC-560_injection','indometacin_injection','vagotomy','sham_operation']:
   a=mat[pid][[i for i,_,_,j,p in mrow if inj==j and proc==p]]
   if len(a): print(inj,proc,len(a),round(np.log2(a).mean(),3))
