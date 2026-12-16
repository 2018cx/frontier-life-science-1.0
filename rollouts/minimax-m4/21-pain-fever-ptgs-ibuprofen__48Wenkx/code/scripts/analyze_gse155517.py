import sys,glob,os,json,gzip,re
sys.path.insert(0,'/app/analysis/scripts')
from parse_geo_matrix import parse
import pandas as pd,numpy as np
from scipy import stats
base='/app/analysis/raw/geo/GSE155517'
M,E=parse('/app/analysis/raw/geo/GSE155517_matrix_GSE155517_series_matrix.txt.gz')
# series matrix descriptions map GSM order to N labels
with gzip.open('/app/analysis/raw/geo/GSE155517_matrix_GSE155517_series_matrix.txt.gz','rt',errors='replace') as f:
    for line in f:
        if line.startswith('!Sample_description'):
            desc=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
        if line.startswith('!Sample_geo_accession'):
            gsm=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
        if line.startswith('!Sample_title'):
            title=[x.strip('"') for x in line.rstrip('\n').split('\t')[1:]]
        if line.startswith('!series_matrix_table_begin'): break
meta=pd.DataFrame({'gsm':gsm,'N':desc,'title':title}).set_index('N')
lookup=json.load(open('/app/analysis/raw/ensembl_mouse_ptgs_ptger_lookup.json'))
tx_to_gene={}
for g,d in lookup.items():
    for t in d['transcripts']: tx_to_gene[t['id']]=g
rows=[]
for f in sorted(glob.glob(base+'/*_quant.sf.txt.gz')):
    n=re.search(r'_(N\d+)_quant',f).group(1)
    q=pd.read_csv(f,sep='\t')
    q['base']=q.Name.str.replace(r'\.\d+$','',regex=True)
    q['gene']=q.base.map(tx_to_gene)
    total=q.NumReads.sum()
    r={'N':n,'total_est_reads':total}
    for g in lookup:
        r[g+'_reads']=q.loc[q.gene==g,'NumReads'].sum()
        r[g+'_cpm']=1e6*r[g+'_reads']/total
    rows.append(r)
df=pd.DataFrame(rows).set_index('N').join(meta)
df['cell_type']=df.title.str.split('_').str[0].map({'CECs':'cerebral_endothelial','Microglia':'microglia'})
df['condition']=df.title.str.extract(r'_(PBS_Control|LPS_30min|LPS_1Hr|LPS_2Hr)')[0]
df['time']=df.condition.map({'PBS_Control':'0','LPS_30min':'0.5h','LPS_1Hr':'1h','LPS_2Hr':'2h'})
df.to_csv('/app/analysis/out/gse155517_ptgs_ptger_counts.csv',index=False)
print(df[['title','cell_type','condition','total_est_reads']+[g+'_cpm' for g in lookup]].to_string(index=False,float_format=lambda x:f'{x:.3f}'))
# Welch comparisons of each LPS time against PBS within cell type, on log2(CPM+1).
out=[]
for ct,sub in df.groupby('cell_type'):
    ref=sub[sub.condition=='PBS_Control']
    for cond in ['LPS_30min','LPS_1Hr','LPS_2Hr']:
        x=sub[sub.condition==cond]
        for g in lookup:
            a=np.log2(x[g+'_cpm']+1); b=np.log2(ref[g+'_cpm']+1)
            t,p=stats.ttest_ind(a,b,equal_var=False)
            out.append({'cell_type':ct,'condition':cond,'gene':g,'n_LPS':len(a),'n_PBS':len(b),'mean_log2_CPM_LPS':a.mean(),'mean_log2_CPM_PBS':b.mean(),'log2FC':a.mean()-b.mean(),'Welch_t':t,'p':p})
out=pd.DataFrame(out)
# BH across all tests in this targeted panel.
from statsmodels.stats.multitest import multipletests
out['p_for_FDR']=out.p.fillna(1.0)
out['FDR']=multipletests(out.p_for_FDR,method='fdr_bh')[1]
out.to_csv('/app/analysis/out/gse155517_ptgs_ptger_contrasts.csv',index=False)
print('\nPTGS CONTRASTS')
print(out[out.gene.isin(['Ptgs1','Ptgs2'])].to_string(index=False,float_format=lambda x:f'{x:.4g}'))
