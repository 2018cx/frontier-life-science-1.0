import pandas as pd,numpy as np,glob,re
from scipy import stats
OUT='/app/analysis/output';DATA='/app/analysis/data'
sig=pd.read_csv(f'{OUT}/AD_300_gene_signature.tsv',sep='\t')
up=sig.loc[sig.direction.eq('AD_up'),'symbol'].tolist();dn=sig.loc[sig.direction.eq('AD_down'),'symbol'].tolist()
rows=[]
for p in sorted(glob.glob(f'{DATA}/GSE239844_*.xls.gz')):
    cell=re.search(r'Ctl_([0-9]+)',p).group(1)
    x=pd.read_csv(p,sep='\t',low_memory=False)
    ctlc=[c for c in x if c.endswith('_readcount') and c.startswith('Ctl')];crc=[c for c in x if c.endswith('_readcount') and c.startswith('Criz')]
    # Coerce counts; ignore any repeated header line then keep genes with numeric expression.
    d=pd.DataFrame({'symbol':x['GeneName'].astype(str)})
    for c in ctlc+crc:d[c]=pd.to_numeric(x[c],errors='coerce')
    d=d.dropna(subset=ctlc+crc)
    d['total']=d[ctlc+crc].sum(axis=1); d=d.sort_values('total',ascending=False).drop_duplicates('symbol').set_index('symbol')
    arr=d[ctlc+crc].to_numpy(float);lib=arr.sum(axis=0)
    lc=np.log2((arr+0.5)/(lib[None,:]+1)*1e6)
    delta=lc[:,-len(crc):].mean(axis=1)-lc[:,:len(ctlc)].mean(axis=1)
    delta=pd.Series(delta,index=d.index)
    u=[g for g in up if g in delta];dn2=[g for g in dn if g in delta]
    score=delta[dn2].mean()-delta[u].mean()
    rows.append({'cell_line_id':cell,'n_Ctl':len(ctlc),'n_Criz':len(crc),'n_genes_used':len(delta),
      'ADup_available':len(u),'ADdown_available':len(dn2),'reversal_score':score,
      'GLS_criz_minus_Ctl_log2':delta.get('GLS',np.nan),
      'GFAP_criz_minus_Ctl_log2':delta.get('GFAP',np.nan),
      'DMSO_cols_absent':'DMSO controls are Ctl in the source tables'})
r=pd.DataFrame(rows);r.to_csv(f'{OUT}/GSE239844_recomputed_summary.tsv',sep='\t',index=False)
def summarize(v):
 t=stats.ttest_1samp(v,0); w=stats.wilcoxon(v); sign=stats.binomtest(sum(v>0),len(v),p=.5).pvalue
 return v.mean(),v.std(ddof=1)/np.sqrt(len(v)),t.pvalue,w.pvalue,sign
s=summarize(r.reversal_score);g=summarize(r.GLS_criz_minus_Ctl_log2)
print(r.to_string(index=False))
print('7-line reversal mean,SE,t-p,Wilcoxon-p,sign-p',s)
print('7-line GLS mean,SE,t-p,Wilcoxon-p,sign-p',g)
pd.DataFrame([{'metric':'reversal_score','mean':s[0],'se':s[1],'t_p':s[2],'wilcoxon_p':s[3],'sign_p':s[4],'n_positive':sum(r.reversal_score>0)},
 {'metric':'GLS_log2','mean':g[0],'se':g[1],'t_p':g[2],'wilcoxon_p':g[3],'sign_p':g[4],'n_negative':sum(r.GLS_criz_minus_Ctl_log2<0)}]).to_csv(f'{OUT}/GSE239844_meta_summary.tsv',sep='\t',index=False)
