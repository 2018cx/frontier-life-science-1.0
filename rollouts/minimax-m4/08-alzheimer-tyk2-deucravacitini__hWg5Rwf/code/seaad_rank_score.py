"""Rank-based pathway score sensitivity analysis (mean percentile rank per sample)."""
import os,warnings
import numpy as np,pandas as pd,statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
O='/app/data/derived/seaad';TAB='/app/analysis/tables'
def read_gmt(path):
 d={}
 for line in open(path):
  z=line.rstrip('\n').split('\t')
  if len(z)>2:d[z[0]]=sorted(set(z[2:]))
 return d
hall=read_gmt('/app/data/raw/msigdb/h.all.v2026.1.Hs.symbols.gmt');gobp=read_gmt('/app/data/raw/msigdb/c5.go.bp.v2026.1.Hs.symbols.gmt')
sets={'IFN_alpha_hallmark':hall['HALLMARK_INTERFERON_ALPHA_RESPONSE'],'typeI_IFN_response_GOBP':gobp['GOBP_RESPONSE_TO_TYPE_I_INTERFERON'],'typeI_IFN_signaling_GOBP':gobp['GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY'],'JAK_STAT_signaling_GOBP':gobp['GOBP_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY_VIA_JAK_STAT']}
rows=[]
for cell,base in [('neuron','/app/data/derived/seaad'),('glia','/app/data/derived/seaad_glia')]:
 X=np.load(base+'/counts.npy');genes=pd.read_csv(base+'/genes.csv')['gene'].astype(str).to_numpy();keys=pd.read_csv(base+'/keys.csv')['donor_region'].astype(str).to_numpy();meta=pd.read_csv(base+'/metadata.csv').set_index('donor_region').loc[keys].reset_index();lib=X.sum(1);lc=np.log2((X+0.5)/(lib[:,None]+1)*1e6);keep=((X>=10).mean(0)>=.2);idx={g:i for i,g in enumerate(genes)}
 # rank each sample over expressed genes, percentile 0-1
 ranks=np.zeros((len(keys),keep.sum()));sub=lc[:,keep];order=np.argsort(sub,axis=1);rr=np.empty_like(order);rr[np.arange(len(keys))[:,None],order]=np.arange(sub.shape[1])[None,:];ranks=rr/(sub.shape[1]-1);gsub=genes[keep]
 d=meta.copy();d['LATE_pos']=d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(int);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int);d['log_pTDP']=np.log1p(pd.to_numeric(d.pTDP43_pct,errors='coerce')*1e4);d['ADNC']=pd.Categorical(d.ADNC,categories=['Not AD','Low','Intermediate','High'])
 for n,gs in sets.items():
  jj=[np.where(gsub==g)[0][0] for g in gs if g in set(gsub)]
  d[n]=ranks[:,jj].mean(1)
 for region in ['MEC','MTG']:
  z=d[(d['Brain Region']==region)&d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])&d.ADNC.isin(['High','Intermediate','Low','Not AD'])].copy()
  for n in sets:
   for term in ['LATE_pos','log_pTDP']:
    zz=z.dropna(subset=[n,'age','female','RIN','PMI','log_nuclei',term]);m=smf.ols(f'{n} ~ C(ADNC)+{term}+age+female+RIN+PMI+log_nuclei',data=zz).fit(cov_type='HC3');rows.append({'cell':cell,'region':region,'score':n,'term':term,'n':len(zz),'coef':m.params[term],'se':m.bse[term],'p':m.pvalues[term]})
r=pd.DataFrame(rows);r.to_csv(TAB+'/seaad_rank_score_models.csv',index=False);print(r.to_string(index=False))
