"""Cell-subclass-specific SEA-AD pathway analysis (each public pseudobulk h5ad separately)."""
import os,glob,warnings,json,time
import numpy as np,pandas as pd,statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
sys_path='/app/analysis';import sys;sys.path.insert(0,sys_path)
from h5ad_lite import read_h5ad
TAB='/app/analysis/tables';os.makedirs(TAB,exist_ok=True)
meta=pd.read_csv('/app/data/derived/seaad/metadata.csv')
# gene sets
def read_gmt(path):
 d={}
 for line in open(path):
  z=line.rstrip('\n').split('\t')
  if len(z)>2:d[z[0]]=sorted(set(z[2:]))
 return d
hall=read_gmt('/app/data/raw/msigdb/h.all.v2026.1.Hs.symbols.gmt');gobp=read_gmt('/app/data/raw/msigdb/c5.go.bp.v2026.1.Hs.symbols.gmt')
sets={'IFN_alpha_hallmark':hall['HALLMARK_INTERFERON_ALPHA_RESPONSE'],'typeI_IFN_response_GOBP':gobp['GOBP_RESPONSE_TO_TYPE_I_INTERFERON'],'typeI_IFN_signaling_GOBP':gobp['GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY'],'JAK_STAT_signaling_GOBP':gobp['GOBP_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY_VIA_JAK_STAT'],'TYK2_ISG_panel':['TYK2','JAK1','IFNAR1','IFNAR2','STAT1','STAT2','IRF7','IRF9','ISG15','MX1','IFIT1','IFIT2','IFIT3','IFI44','IFI44L','OAS1','OAS2','OAS3','RSAD2','CXCL10','DDX58','IFIH1','USP18','B2M','TAP1','PSMB8','PSMB9']}
files=sorted(glob.glob('/app/data/raw/seaad/*.h5ad'))+sorted(glob.glob('/app/data/raw/seaad_glia/*.h5ad'))
rows=[]; score_rows=[]
for p in files:
 sub=os.path.basename(p).replace('.h5ad','');t=time.time();X,o,v,f=read_h5ad(p);genes=v['_index'].astype(str).to_numpy();idx={g:i for i,g in enumerate(genes)}
 mask=o['Brain Region'].isin(['MEC','MTG'])&(~o['Neurotypical reference'].astype(bool));ii=np.where(mask.to_numpy())[0]
 if len(ii)==0:continue
 oo=o.iloc[ii].copy();xx=X[ii];key=(oo['Donor ID'].astype(str)+'|'+oo['Brain Region'].astype(str)).to_numpy();uk=np.unique(key)
 mat=np.vstack([xx[key==k].sum(0) for k in uk]);lib=mat.sum(1);lc=np.log2((mat+0.5)/(lib[:,None]+1)*1e6);keep=((mat>=10).mean(0)>=.20)
 z=(lc-lc.mean(0))/np.where(lc.std(0,ddof=1)==0,np.nan,lc.std(0,ddof=1));sc={}
 for n,gs in sets.items():
  jj=[idx[g] for g in gs if g in idx and keep[idx[g]]]
  if len(jj)<3:sc[n]=np.full(len(uk),np.nan);continue
  s=np.nanmean(z[:,jj],axis=1);sc[n]=(s-s.mean())/s.std(ddof=1) if s.std(ddof=1)>0 else s
 d=pd.DataFrame({'donor_region':uk});d['subclass']=sub;d['n_nuclei']=[int(oo.loc[key==k,'Number of nuclei'].sum()) for k in uk]
 for n in sc:d[n]=sc[n]
 d=d.merge(meta[['donor_region','Donor ID','Brain Region','ADNC','LATE','pTDP43_pct','pTDP43_positive','age','sex','RIN','PMI']],on='donor_region',how='left');score_rows.append(d)
 print(sub,'samples',len(uk),'sec',round(time.time()-t,1),flush=True)
S=pd.concat(score_rows,ignore_index=True);S.to_csv(TAB+'/seaad_celltype_scores.csv',index=False)
# models
for (sub,region),d in S.groupby(['subclass','Brain Region']):
 d=d[d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])&d['ADNC'].isin(['High','Intermediate','Low','Not AD'])].copy()
 if len(d)<20:continue
 d['LATE_pos']=d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(int);d['female']=(d['sex'].astype(str).str.lower()=='female').astype(int);d['log_nuclei']=np.log10(d['n_nuclei'].clip(lower=1));d['ADNC']=pd.Categorical(d['ADNC'],categories=['Not AD','Low','Intermediate','High'])
 for score in sets:
  z=d.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei']).copy()
  if len(z)<20 or z[score].nunique()<3:continue
  try:m=smf.ols(f'{score} ~ C(ADNC)+LATE_pos+age+female+RIN+PMI+log_nuclei',data=z).fit(cov_type='HC3')
  except Exception as e:continue
  rows.append({'subclass':sub,'region':region,'score':score,'n':len(z),'coef_LATE':m.params.get('LATE_pos',np.nan),'se':m.bse.get('LATE_pos',np.nan),'p':m.pvalues.get('LATE_pos',np.nan),'r2':m.rsquared,'n_genes':len([g for g in sets[score] if g in genes])})
R=pd.DataFrame(rows);R.to_csv(TAB+'/seaad_celltype_models.csv',index=False);print(R.to_string(index=False))
