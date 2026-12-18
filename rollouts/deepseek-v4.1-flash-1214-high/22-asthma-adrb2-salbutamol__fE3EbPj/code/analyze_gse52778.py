import gzip,numpy as np,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
f='/app/analysis/data/GSE52778_fpkm.gz'
with gzip.open(f,'rt') as h:
 hdr=h.readline().split(); genes=[]; E=[]
 for line in h:
  a=line.split()
  if len(a)!=41: continue
  vals=[]
  for x in a[9:]:
   try: vals.append(float(x))
   except: vals.append(np.nan)
  genes.append(a[4]); E.append(vals)
E=np.array(E); hdr=np.array(hdr); genes=np.array(genes)
# The 16 sample-level columns are four groups x four independent biological replicates (distinct donor suffixes), not paired across groups.
cols={pref:[i-9 for i,c in enumerate(hdr) if i>=9 and c.startswith(pref+'_LL')] for pref in ['Dex','Alb','Untreated','Alb_Dex']}
B=E[:,cols['Untreated']]; A=E[:,cols['Alb']]
mask=np.isfinite(B).all(1)&np.isfinite(A).all(1)&(np.sum(B>=0.1,1)>=3)&(np.sum(A>=0.1,1)>=3)
idx=np.where(mask)[0]
d=np.log2(A[idx]+0.1)-np.log2(B[idx]+0.1)
t,p=stats.ttest_ind(A[idx],B[idx],axis=1) # unpaired samples; same as logFC scale differences aside from pseudocount
fdr=multipletests(p,method='fdr_bh')[1]
res=[]
for k,i in enumerate(idx):
 res.append({'gene':genes[i],'mean_log2fc':float(d[k].mean()),'median_log2fc':float(np.median(d[k])),'t':float(t[k]),'p':float(p[k]),'fdr':float(fdr[k]),'untreated_median':float(np.median(B[i])),'alb_median':float(np.median(A[i])),'n_up':int((A[i]>B[i]).sum()),'n_down':int((A[i]<B[i]).sum())})
res.sort(key=lambda x:x['p'])
print('tested',len(idx),'FDR<0.05',sum(x['fdr']<0.05 for x in res),'p<0.05',sum(x['p']<0.05 for x in res))
print('top by p',res[:10])
print('specific')
for g in ['ADRB2','ADRB1','ADRB3','CHRM3','ADRA1A','ADRA1B','ADRA1D','RGS2','PDE4B','PDE4D','DUSP1','SPRY2','NR4A1','NR4A2','NR4A3','ACTA2','MYH11','MYLK','KCNMA1','PTGS2']:
 z=[x for x in res if x['gene']==g]
 if z: print(g,z[0])
json.dump(res,open('/app/analysis/output/GSE52778_albuterol_gene_stats.json','w'),indent=2)
