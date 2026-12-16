import gzip,csv,json
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
# GSE132903 metadata and annotation
rows=[]
with gzip.open('/app/analysis/GPL10558_annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):cols=l.rstrip().split('\t');break
 for l in f:
  p=l.rstrip('\n').split('\t')
  if len(p)>=len(cols):rows.append(p[:len(cols)])
ann=pd.DataFrame(rows,columns=cols).set_index('ID')
lines=[l for l in gzip.open('/app/analysis/GSE132903_matrix.gz','rt').read().splitlines() if l.startswith('!')]
def vals(pre):
 for l in lines:
  if l.startswith(pre):return next(csv.reader([l],delimiter='\t'))[1:]
g=vals('!Sample_geo_accession');meta=pd.DataFrame({'GSM':g},index=g)
chars={}
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  for gsm,x in zip(g,next(csv.reader([l],delimiter='\t'))[1:]):
   if ': ' in x:
    k,v=x.split(': ',1);chars.setdefault(k,{})[gsm]=v
for k,v in chars.items():meta[k]=pd.Series(v)
expr=pd.read_csv('/app/analysis/GSE132903_matrix.gz',sep='\t',comment='!',skip_blank_lines=True,index_col=0).apply(pd.to_numeric,errors='coerce');meta=meta.loc[expr.columns]
y=(meta['diagnosis']=='AD').astype(float).to_numpy();age=pd.to_numeric(meta['expired_age (years)'].astype(str).str.replace('+','',regex=False),errors='coerce').to_numpy();sex=(meta['Sex']=='male').astype(float).to_numpy();X=np.column_stack([np.ones(len(y)),y,age,sex]);pinv=np.linalg.pinv(X);B=expr.to_numpy()@pinv.T;R=expr.to_numpy()-B@X.T;dfres=X.shape[0]-X.shape[1];s2=(R**2).sum(1)/dfres;XtXinv=pinv@pinv.T;se=np.sqrt(s2*XtXinv[1,1]);t=B[:,1]/se;p=2*stats.t.sf(abs(t),dfres)
A=pd.DataFrame({'entrez':ann.reindex(expr.index)['Gene ID'].astype(str).values,'mean':expr.mean(1).to_numpy(),'ad_effect':B[:,1],'ad_t':t,'ad_p':p},index=expr.index)
A['entrez']=A.entrez.str.replace(r'\.0$','',regex=True);A=A[A.entrez.str.fullmatch(r'\d+',na=False)].sort_values('mean',ascending=False).drop_duplicates('entrez').set_index('entrez');A['ad_q']=multipletests(A.ad_p,method='fdr_bh')[1]
P=pd.read_csv('/app/analysis/perturbation_signatures.tsv',sep='\t',dtype={'entrez':str}).set_index('entrez');J=A.join(P[['criz_effect','tgf_effect','kd_effect','kd_q','criz_q']],how='inner')
def corr(a,b):
 z=J[[a,b]].dropna();s=stats.spearmanr(z[a],z[b]);p=stats.pearsonr(z[a],z[b]);return {'n':len(z),'spearman_rho':s.statistic,'spearman_p':s.pvalue,'pearson_r':p.statistic,'pearson_p':p.pvalue}
out={'n_genes':len(J),'AD_q05':int((A.ad_q<.05).sum()),'correlations':{'AD_effect_vs_criz_effect':corr('ad_effect','criz_effect'),'AD_effect_vs_TGFb_effect':corr('ad_effect','tgf_effect'),'AD_effect_vs_GLS_knockdown':corr('ad_effect','kd_effect')},'sign_concordance':{}}
for col in ['criz_effect','tgf_effect','kd_effect']:
 z=J[['ad_effect',col]].dropna();out['sign_concordance'][col]={'same_sign':int((z.ad_effect*z[col]>0).sum()),'total':len(z)}
# overlaps of FDR significant sets: AD vs A549 criz
adset=set(A.index[A.ad_q<.05]);crset=set(P.index[P.criz_q<.05]);out['fdr_overlap']={'AD_q05':len(adset),'criz_q05':len(crset),'universe':len(set(A.index)&set(P.index)),'overlap':len(adset&crset)}
J.to_csv('/app/analysis/ad_vs_drug_signatures.tsv',sep='\t');json.dump(out,open('/app/analysis/signature_reversal_results.json','w'),indent=2);print(json.dumps(out,indent=2))
