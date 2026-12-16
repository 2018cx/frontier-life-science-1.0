import numpy as np,json
from scipy.stats import wilcoxon
T=['artery_aorta','artery_coronary','artery_tibial','heart_left_ventricle','heart_atrial_appendage']
data={};out={}
for t in T:
 ls=[x.rstrip('\n').split('\t') for x in open(f'/app/analysis/data/tpm_rows_{t}.tsv')]
 samples=ls[2][3:]; rows={r[0].split('.')[0]:np.array(r[1:],float) for r in ls[3:]};data[t]=(samples,rows)
 out[t]={}
 for gene,y in rows.items():
  out[t][gene]={'n':len(y),'median_tpm':float(np.median(y)),'q1':float(np.quantile(y,.25)),'q3':float(np.quantile(y,.75)),'nonzero_fraction':float(np.mean(y>0))}
 a,b=rows['ENSG00000151067'],rows['ENSG00000157388']
 out[t]['paired_CACNA1C_minus_CACNA1D_log2']={'median_difference':float(np.median(np.log2(a+.1)-np.log2(b+.1))),'wilcoxon_p':float(wilcoxon(np.log2(a+.1),np.log2(b+.1)).pvalue)}
print(json.dumps(out,indent=2))
# donor paired artery-vs-heart expression for CACNA1C
for art in T[:3]:
 for heart in T[3:]:
  sa,ra=data[art];sh,rh=data[heart]; da={s.split('-')[1]:v for s,v in zip(sa,ra['ENSG00000151067'])};dh={s.split('-')[1]:v for s,v in zip(sh,rh['ENSG00000151067'])};common=sorted(set(da)&set(dh))
  dif=np.log2(ra['ENSG00000151067'][[i for i,s in enumerate(sa) if s.split('-')[1] in common]] +.1)-np.log2(rh['ENSG00000151067'][[i for i,s in enumerate(sh) if s.split('-')[1] in common]] +.1)
  print('PAIR',art,heart,len(common),'median_log2diff',np.median(dif),'p',wilcoxon(dif).pvalue)
