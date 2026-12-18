import gzip,numpy as np,json,math
from scipy import stats
from statsmodels.stats.multitest import multipletests
# GSE63744 corrected group order
with gzip.open('/app/analysis/data/GSE63744_expr.gz','rt') as h:
 lines=[l.rstrip('\n') for l in h]
for i,l in enumerate(lines):
 if l.startswith('Gene symbol'): hi=i; break
hdr=lines[hi].split('\t'); cols=hdr[1:]
for l in lines[hi+1:]:
 a=l.split('\t')
 if a[0] in ['ADRB2','ADRB1','CHRM3','ACTA2','RGS2','PDE4D']:
  v=np.array([float(x) for x in a[1:]])
  ast=np.array([x for c,x in zip(cols,v) if c.startswith('Asthma_')]); ctl=np.array([x for c,x in zip(cols,v) if c.startswith('Control_')])
  print('GSE63744',a[0],'n',len(ast),len(ctl),'asthma median',round(float(np.median(ast)),4),'control median',round(float(np.median(ctl)),4),'MW p',round(float(stats.mannwhitneyu(ast,ctl).pvalue),5))
# GSE58434 baseline disease contrast and FDR lookup
r=json.load(open('/app/analysis/output/GSE58434_albuterol_gene_stats.json'))
for g in ['ADRB2','ADRB1','RGS2','PDE4D','DUSP1','ADRA1B','ADRA1D','ACTA2','MYLK','KCNMA1','ROCK1']:
 z=[x for x in r if x['gene']==g]
 if z: print('GSE58434',g,'mean_lfc',round(z[0]['mean_log2fc'],4),'p',f"{z[0]['p']:.4g}",'FDR',f"{z[0]['fdr']:.4g}",'up/down',z[0]['n_up'],z[0]['n_down'])
# Compare 1uM exposure to key ADRB2_ADRB1 measurements
print('1uM / EC50 values: CHO ADRB2 251nM=',round(1000/251,2),'CHO ADRB1 1170nM=',round(1000/1170,2),'HEK ADRB2 0.11nM=',round(1000/0.11,2),'HEK ADRB1 1.53nM=',round(1000/1.53,2),'Tox21 potencies 75/76.4nM:',round(1000/76.4,2),round(1000/75,2),'ADRB2 Ki 510/1828nM:',round(1000/510,2),round(1000/1828,2))
