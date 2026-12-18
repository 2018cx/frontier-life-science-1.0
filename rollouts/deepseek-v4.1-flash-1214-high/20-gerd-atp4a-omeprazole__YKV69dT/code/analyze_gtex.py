import json,math
from scipy.stats import spearmanr,pearsonr
files={'ATP4A':'/app/analysis/GTEx_ENSG00000105675.8.json','ATP4B':'/app/analysis/GTEx_ATP4B.json'}
D={}
for g,f in files.items():
 r=json.load(open(f))['data']; D[g]={x['tissueSiteDetailId']:x['median'] for x in r}
with open('/app/analysis/gtex_stomach_rank.tsv','w') as o:
 o.write('gene\tstomach_tpm\trank\tnext_tissue\tnext_tpm\tstomach_vs_next_multiplicity\tstomach_vs_median_other\n')
 for g,d in D.items():
  s=sorted(d.items(),key=lambda z:z[1],reverse=True); nxt=s[1]; oth=[v for k,v in s if k!='Stomach']
  from statistics import median
  print(g, d['Stomach'],1,nxt[0],nxt[1],d['Stomach']/nxt[1],d['Stomach']/median(oth),sep='\t',file=o)
tissues=sorted(set(D['ATP4A'])&set(D['ATP4B']))
x=[D['ATP4A'][t] for t in tissues]; y=[D['ATP4B'][t] for t in tissues]
print('tissues',len(tissues),'spearman',spearmanr(x,y),'pearson_log1p',pearsonr([math.log1p(v) for v in x],[math.log1p(v) for v in y]))
for g,d in D.items():
 print(g,'stomach',d['Stomach'],'second',sorted(d.items(),key=lambda z:z[1],reverse=True)[1])
