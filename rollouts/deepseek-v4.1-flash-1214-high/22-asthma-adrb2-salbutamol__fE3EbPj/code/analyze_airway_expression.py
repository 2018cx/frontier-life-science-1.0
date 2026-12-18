import gzip, numpy as np, json, math
from scipy import stats
# Analyze cell-type specificity of ADRB2/ADRB1 and disease association across GSE119578 and GSE119579.
sets=[]
for gse,f,off in [('GSE119578','/app/analysis/data/GSE119578_count.gz',6),('GSE119579','/app/analysis/data/GSE119579_count.gz',7)]:
 with gzip.open(f'/app/analysis/data/{gse}_series_matrix.txt.gz','rt') as z:
  for l in z:
   if l.startswith('!Sample_title'): titles=[x.strip('"') for x in l.rstrip().split('\t')[1:]]
   if l.startswith('!Sample_characteristics_ch1') and 'disease:' in l: disease=[x.split('disease:')[1].strip('"').strip() for x in l.rstrip().split('\t')[1:]]
 with gzip.open(f,'rt') as h:
  hdr=h.readline().rstrip('\n').split('\t'); row={}
  for l in h:
   a=l.rstrip('\n').split('\t')
   if a[5] in ['ADRB2','ADRB1','ADRB3','CHRM3','ADRA1A','ADRA1B','ADRA1D','ACTA2','MYH11','MYLK','CALD1','KCNMA1','RGS2','PDE4D','NOS2'] and a[5] not in row:
    row[a[5]]=np.array([float(x) for x in a[off:]])
 sets.append((gse,titles,np.array(disease),row))
 genes=['ADRB2','ADRB1','ADRB3','CHRM3','ADRA1A','ADRA1B','ADRA1D','ACTA2','MYH11','MYLK','CALD1','KCNMA1','RGS2','PDE4D','NOS2']
 out={'series':[]}
 for gse,titles,disease,row in sets:
  entry={'gse':gse,'n':len(titles),'n_asthma':int((disease=='Asthmatic').sum()),'n_nonasthma':int((disease=='Nonasthmatic').sum()),'genes':{},'upsets':{}}
  for g in genes:
   if g in row:
    v=row[g]; mast=float(np.median(v[disease=='Asthmatic'])); mnon=float(np.median(v[disease=='Nonasthmatic']))
    p=float(stats.mannwhitneyu(v[disease=='Asthmatic'],v[disease=='Nonasthmatic']).pvalue)
    entry['genes'][g]={'median_all':float(np.median(v)),'nz':int((v>0).sum()),'asthma_median':mast,'nonasthma_median':mnon,'log2fc_medians':float(np.log2((mast+.01)/(mnon+.01))),'MW_p':p}
  for dom in ['ADRB1','ADRB3','CHRM3']:
   entry['upsets'][f'ADRB2>gt_{dom}']=int(np.sum(row['ADRB2']>row[dom]))
  out['series'].append(entry)
 json.dump(out,open('/app/analysis/output/airway_expression_summary.json','w'),indent=2)
print(json.dumps(out,indent=2))
