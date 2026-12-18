import json,gzip,numpy as np,math
from scipy import stats
# Summary of GSE58434 output
r=json.load(open('/app/analysis/output/GSE58434_albuterol_gene_stats.json'))
print('GSE58434 tested',len(r),'FDR<0.05',sum(x['fdr']<0.05 for x in r),'p<0.05',sum(x['p']<0.05 for x in r))
print('GSE58434 direction FDR<0.05 up',sum(x['fdr']<0.05 and x['mean_log2fc']>0 for x in r),'down',sum(x['fdr']<0.05 and x['mean_log2fc']<0 for x in r))
print('GSE58434 top sig',[(x['gene'],round(x['mean_log2fc'],3),x['fdr']) for x in r if x['fdr']<0.05][:10])
# GSE52778 summary from saved file
r2=json.load(open('/app/analysis/output/GSE52778_albuterol_gene_stats.json'))
print('GSE52778 tested',len(r2),'FDR<0.05',sum(x['fdr']<0.05 for x in r2),'p<0.05',sum(x['p']<0.05 for x in r2))
print('GSE52778 nominal up',sum(x['p']<0.05 and x['mean_log2fc']>0 for x in r2),'down',sum(x['p']<0.05 and x['mean_log2fc']<0 for x in r2))
# Correlate albuterol and dexamethasone responses in GSE52778 same donors.
f='/app/analysis/data/GSE52778_fpkm.gz'
with gzip.open(f,'rt') as h:
 hdr=h.readline().split(); genes=[]; E=[]
 for l in h:
  a=l.split()
  if len(a)!=41: continue
  vals=[]
  for x in a[9:]:
   try: vals.append(float(x))
   except: vals.append(np.nan)
  genes.append(a[4]); E.append(vals)
E=np.array(E); hdr=np.array(hdr)
cols={pref:[i-9 for i,c in enumerate(hdr) if i>=9 and c.startswith(pref+'_LL')] for pref in ['Dex','Alb','Untreated','Alb_Dex']}
B=E[:,cols['Untreated']]; A=E[:,cols['Alb']]; D=E[:,cols['Dex']]
mask=np.isfinite(B).all(1)&np.isfinite(A).all(1)&np.isfinite(D).all(1)&(np.sum(B>=0.1,1)>=3)&(np.sum(A>=0.1,1)>=3)&(np.sum(D>=0.1,1)>=3)
la=np.log2(A[mask]+0.1)-np.log2(B[mask]+0.1); ld=np.log2(D[mask]+0.1)-np.log2(B[mask]+0.1)
print('GSE52778 alb vs dex gene response corr',np.corrcoef(la.mean(1),ld.mean(1))[0,1],'n',len(la))
# Correlation of ADRB2 response with dex response and distribution
sym=np.array(genes)
for g in ['ADRB2','RGS2','PDE4D','FKBP5','DUSP1']:
 i=np.where(sym[mask]==g)[0]
 if len(i): print(g,'alb lfc',la[i[0]].mean(),'dex lfc',ld[i[0]].mean())
# GSE58434 counts of nominal/FDR and VitD top200 permutation expectation (already saved overlap)
s=json.load(open('/app/analysis/output/GSE58434_specific_genes.json'))
print('GSE58434 vitD_corr',s['vitD_corr'],'top200 overlap',s['top200_overlap'])
# PDB constants and gnomAD
print('PDB contacts',json.load(open('/app/analysis/output/pdb_compound_contacts.json'))['7DHI']['n_contacts_4p5A'])
print('gnomAD',json.load(open('/app/analysis/output/gnomad_constraint.json'))['ADRB2'])
