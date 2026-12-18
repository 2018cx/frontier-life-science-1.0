import json,gzip,re,numpy as np,pandas as pd
from scipy import stats
# GTEx
print('GTEx v8 medians TPM')
d1=json.load(open('/app/analysis/GTEx_PTGS1_expression_medianGeneExpression.json'))['data']
d2=json.load(open('/app/analysis/GTEx_PTGS2_expression_medianGeneExpression.json'))['data']
for g,d in [('PTGS1',d1),('PTGS2',d2)]:
 vals={x['tissueSiteDetailId']:x['median'] for x in d}; arr=np.array(list(vals.values())); h=vals['Brain_Hypothalamus']; print(g,'hypothalamus',h,'rank_low',int((arr<h).sum())+1,'of',len(arr))
# GSE34673 values
print('\nGSE34673'); print(pd.read_csv('/app/analysis/GSE34673_PTGS_stats.csv').to_string(index=False))
# GSE199231 summary contrasts
lines=open('/app/analysis/geo199/GSE199231_series_matrix2.txt').read().splitlines(); titles=[v.strip('"') for v in next(l for l in lines if l.startswith('!Sample_title')).split('\t')[1:]]
rows=[]
for i,t in enumerate(titles):
 s=open(f'/app/analysis/rat_gsm/GSM{5967180+i}.txt').read(); inj=re.search(r'injection: (.+)',s).group(1); proc=re.search(r'procedure: (.+)',s).group(1); rows.append((i,inj,proc))
start=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')); mat={}
for l in lines[start+1:]:
 if l.startswith('!series_matrix_table_end'): break
 z=l.split('\t');
 if z[0] in ('17761738','17680795'): mat[z[0]]=np.array([float(x) for x in z[1:]])
print('\nGSE199231 LPS vs NaCl within procedure')
for name,pid in [('Ptgs1','17761738'),('Ptgs2','17680795')]:
 y=np.log2(mat[pid])
 for proc in ['NaCl_injection','celecoxib_injection','SC-560_injection','indometacin_injection']:
  a=y[[i for i,j,p in rows if j=='LPS' and p==proc]]; b=y[[i for i,j,p in rows if j=='NaCl' and p==proc]]
  print(name,proc,len(a),len(b),round(a.mean()-b.mean(),3),stats.ttest_ind(a,b,equal_var=False).pvalue)
 print(' vs NaCl+LPS')
 a=y[[i for i,j,p in rows if j=='LPS' and p=='NaCl_injection']]
 for proc in ['celecoxib_injection','SC-560_injection','indometacin_injection']:
  b=y[[i for i,j,p in rows if j=='LPS' and p==proc]]
  print(name,proc,len(b),len(a),round(b.mean()-a.mean(),3),stats.ttest_ind(b,a,equal_var=False).pvalue)
# PubChem
print('\nPubChem'); pub=pd.read_csv('/app/analysis/pubchem_ibuprofen_assaysummary.csv',comment='#'); mp={'P23219':'PTGS1_human','P05979':'PTGS1_animal','O62664':'PTGS1_animal','Q63921':'PTGS1_animal','P35354':'PTGS2_human','P79208':'PTGS2_animal','Q05769':'PTGS2_animal'}
x=pub[pub['Target Accession'].isin(mp)].copy(); x['group']=x['Target Accession'].map(mp); x['uM']=pd.to_numeric(x['Activity Value [uM]'],errors='coerce'); ic=x[(x['Activity Name']=='IC50')&x['uM'].notna()]
print('IC50 rows',len(ic)); print(ic.groupby('group').uM.agg(['count','median','min','max']).round(3))
print('Same-AID pairs'); u=ic.groupby(['group','AID'],as_index=False).uM.median()
for aid,g in u.groupby('AID'):
 if g.group.nunique()==2: print(aid,g[['group','uM']].values.tolist())
# GSE268606 exact
print('\nGSE268606')
df=pd.read_excel('/app/analysis/GSE268606_FPKM.xlsx'); df.columns=['gene']+list(df.columns[1:])
for g in ['Ptgs1','Ptgs2']:
 row=df[df.gene.astype(str).str.strip()==g].iloc[0]; a=np.array([float(row[c]) for c in df.columns if c.startswith('DRGs_Untreated_')]);b=np.array([float(row[c]) for c in df.columns if c.startswith('DRGs_PGE2_Treated_')]);
 print(g,len(a),len(b),a.mean(),b.mean(),np.log2(b.mean()+0.1)-np.log2(a.mean()+0.1),stats.ttest_ind(np.log2(b+0.1),np.log2(a+0.1),equal_var=False).pvalue)
# GSE155676
print('\nGSE155676')
exec(open('/app/analysis/analyze_drg155.py').read().split("# compare transcript")[0])
# GSE108369 and GSE67306
print('\nIbuprofen transcriptomes'); exec(open('/app/analysis/analyze_ibuprofen_geo.py').read())
# GSE120596
print('\nGSE120596 paired change')
p='/app/analysis/GSE120596_Gene_quant.txt.gz'
with gzip.open(p,'rt',errors='ignore') as f:
 h=f.readline().rstrip().split('\t'); r={}
 for l in f:
  z=l.rstrip().split('\t')
  if len(z)==len(h) and z[1] in ('PTGS1','PTGS2'): r[z[1]]=z
for g in ['PTGS1','PTGS2']:
 for grp in ['Partial_responder','Full_responder','Placebo']:
  subs=sorted(set(k.split('.')[1] for k in h[2:] if k.startswith(grp+'.'))); diffs=[]
  for sub in subs:
   try:
    a=float(r[g][h.index(f'{grp}.{sub}.baseline')]); b=float(r[g][h.index(f'{grp}.{sub}.post-surgery_1')]);
    if a>0 and b>0:diffs.append(np.log2(b/a))
   except:pass
  print(g,grp,'post1',len(diffs),round(np.mean(diffs),3),stats.ttest_1samp(diffs,0).pvalue)
