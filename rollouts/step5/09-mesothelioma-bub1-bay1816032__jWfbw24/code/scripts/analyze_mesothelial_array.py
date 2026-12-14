import json, glob, os
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
D='/app/data/mesothelial_array'; R='/app/analysis/results'
adf=pd.read_csv(D+'/A-AGIL-11.adf.txt',sep='\t',skiprows=17,dtype=str)
adf.columns=[c.strip() for c in adf.columns]
locus_col=[c for c in adf.columns if 'Database Entry[locus]' in c][0]
reporter_col='Reporter Name'
genes=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','TTK','AURKA','AURKB','PLK1','CENPE','KIF2C','CDC20','PSRC1','ZWINT','SKA1','NDC80','GAPDH','ACTB','PPIA']
probe_map=adf[adf[locus_col].isin(genes)][[reporter_col,locus_col]].drop_duplicates()
print('probe counts',probe_map.groupby(locus_col).size().to_dict())
sdrf=pd.read_csv(D+'/E-GEOD-34499.sdrf.txt',sep='\t')
arrays=sdrf[['Array Data File','Derived Array Data File','Comment [Sample_title]']].drop_duplicates().copy()
arrays['GSM']=arrays['Derived Array Data File'].str.extract(r'(GSM\d+)')[0]
records=[]
for _,a in arrays.iterrows():
 f=f"{D}/{a['Derived Array Data File']}"
 d=pd.read_csv(f,sep='\t')
 d=d.groupby('Reporter Identifier',as_index=False).VALUE.median()
 d=d.merge(probe_map,left_on='Reporter Identifier',right_on=reporter_col,how='inner')
 for gene,g in d.groupby(locus_col):
  records.append({'GSM':a['GSM'],'sample':a['Comment [Sample_title]'],'gene':gene,'n_probes':len(g),'median_log10_test_over_reference':g.VALUE.median()})
long=pd.DataFrame(records)
wide=long.pivot(index=['GSM','sample'],columns='gene',values='median_log10_test_over_reference').reset_index()
print('arrays',wide.shape); print(wide.to_string(index=False))
res=[]
for gene in genes:
 if gene not in wide.columns: continue
 x=wide[gene].dropna().to_numpy()
 if len(x)<3: continue
 wil=stats.wilcoxon(x,alternative='two-sided',zero_method='wilcox')
 tt=stats.ttest_1samp(x,0)
 res.append({'gene':gene,'n_arrays':len(x),'median_log10_ratio':float(np.median(x)),'mean_log10_ratio':float(np.mean(x)),'median_log2FC':float(np.median(x)*np.log2(10)),'wilcoxon_stat':float(wil.statistic),'wilcoxon_p':float(wil.pvalue),'t':float(tt.statistic),'t_p':float(tt.pvalue),'n_positive':int((x>0).sum())})
r=pd.DataFrame(res); r['wilcoxon_fdr']=multipletests(r.wilcoxon_p,method='fdr_bh')[1]
print('RESULTS'); print(r.to_string(index=False))
long.to_csv(R+'/mesothelial_array_probe_level.csv',index=False)
wide.to_csv(R+'/mesothelial_array_gene_ratios.csv',index=False)
r.to_csv(R+'/mesothelial_array_differential_expression.csv',index=False)
summary={'dataset':'E-GEOD-34499','platform':'Agilent Whole Human Genome Oligo Microarray 012391 G4112A','value_definition':'normalized log10 ratio (Cy5/Cy3), malignant mesothelioma test / normal mesothelial reference','n_arrays':int(wide.shape[0]),'probe_counts':{k:int(v) for k,v in probe_map.groupby(locus_col).size().items()},'results':r.to_dict(orient='records')}
open(R+'/mesothelial_array_summary.json','w').write(json.dumps(summary,indent=2))
