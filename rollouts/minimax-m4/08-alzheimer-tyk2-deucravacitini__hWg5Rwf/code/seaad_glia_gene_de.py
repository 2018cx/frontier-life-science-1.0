"""Gene-level OLS differential expression on SEA-AD excitatory pseudobulk logCPM."""
import os,json,warnings
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
O='/app/data/derived/seaad_glia';TAB='/app/analysis/tables/glia';os.makedirs(TAB,exist_ok=True)
X=np.load(O+'/counts.npy');genes=pd.read_csv(O+'/genes.csv')['gene'].astype(str).to_numpy();keys=pd.read_csv(O+'/keys.csv')['donor_region'].astype(str).to_numpy();meta=pd.read_csv(O+'/metadata.csv').set_index('donor_region').loc[keys].reset_index()
lib=X.sum(1);logcpm=np.log2((X+0.5)/(lib[:,None]+1)*1e6)
keep=((X>=10).mean(0)>=.20);Y=logcpm[:,keep];g=genes[keep];print('Y',Y.shape)
def read_gmt(path):
 d={}
 for line in open(path):
  z=line.rstrip('\n').split('\t')
  if len(z)>2:d[z[0]]=set(z[2:])
 return d
hall=read_gmt('/app/data/raw/msigdb/h.all.v2026.1.Hs.symbols.gmt');gobp=read_gmt('/app/data/raw/msigdb/c5.go.bp.v2026.1.Hs.symbols.gmt')
sets={'IFN_alpha_hallmark':hall['HALLMARK_INTERFERON_ALPHA_RESPONSE'],'typeI_IFN_response_GOBP':gobp['GOBP_RESPONSE_TO_TYPE_I_INTERFERON'],'typeI_IFN_signaling_GOBP':gobp['GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY'],'JAK_STAT_signaling_GOBP':gobp['GOBP_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY_VIA_JAK_STAT']}
sets['TYK2_ISG_panel']=set(['TYK2','JAK1','IFNAR1','IFNAR2','STAT1','STAT2','IRF7','IRF9','ISG15','MX1','IFIT1','IFIT2','IFIT3','IFI44','IFI44L','OAS1','OAS2','OAS3','RSAD2','CXCL10','DDX58','IFIH1','USP18','B2M','TAP1','PSMB8','PSMB9'])
def ols_matrix(Y,Xd):
 n,p=Xd.shape;XtX=Xd.T@Xd;inv=np.linalg.pinv(XtX);B=inv@Xd.T@Y;res=Y-Xd@B;df=n-p;s2=(res**2).sum(0)/df;se=np.sqrt(np.outer(np.diag(inv),s2));t=B/se;pval=2*stats.t.sf(np.abs(t),df);return B,se,t,pval,df
allout=[]
for region in ['MEC','MTG']:
 d=meta[meta['Brain Region']==region].copy();d=d[d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified']) & d['ADNC'].isin(['High','Intermediate','Low','Not AD'])].copy();d=d.reset_index(drop=True)
 ii=d.index.to_numpy(); # indexes are not original; rebuild via keys
 sel=np.array([np.where(keys==k)[0][0] for k in d['donor_region']]); yy=Y[sel]
 d['LATE_pos']=d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(float);d['pTDP_pos']=pd.to_numeric(d['pTDP43_positive'],errors='coerce');d['female']=(d['sex'].astype(str).str.lower()=='female').astype(float);d['log_pTDP']=np.log1p(pd.to_numeric(d['pTDP43_pct'],errors='coerce')*1e4)
 def make(rhs,data):
  z=pd.get_dummies(data[rhs].copy(),drop_first=True,dummy_na=False).astype(float);z=pd.DataFrame(z);z.insert(0,'const',1.0);return z
 models=[('LATE_pos+ADNC+covariates',['LATE_pos','age','female','RIN','PMI','log_nuclei','ADNC']),('pTDP43_area>0+ADNC+covariates',['pTDP_pos','age','female','RIN','PMI','log_nuclei','ADNC']),('log1p(pTDP43_pct*1e4)+ADNC+covariates',['log_pTDP','age','female','RIN','PMI','log_nuclei','ADNC'])]
 for name,rhs in models:
  # pTDP models use complete local-QNP cases; LATE models retain all LATE-annotated samples
  if 'pTDP43' in name or 'log1p' in name:
   keep_rows=d[rhs[0]].notna().to_numpy()
  else:
   keep_rows=np.ones(len(d),dtype=bool)
  dd=d.loc[keep_rows].reset_index(drop=True); yy_use=yy[keep_rows]
  Xd=make(rhs,dd).to_numpy();B,se,t,pv,df=ols_matrix(yy_use,Xd);terms=list(make(rhs,dd).columns)
  for j,term in enumerate(terms):
   if term in ['const','age','female','RIN','PMI','log_nuclei'] or term.startswith('ADNC_'):continue
   q=multipletests(pv[j],method='fdr_bh')[1]
   out=pd.DataFrame({'region':region,'model':name,'term':term,'gene':g,'logFC':B[j],'se':se[j],'t':t[j],'p':pv[j],'fdr':q,'n':len(dd)})
   allout.append(out)
   print(region,name,term,'n',len(dd),'FDR<0.05',int((q<.05).sum()),'p<0.01',int((pv[j]<.01).sum()),flush=True)
# direct contrast restricted ADNC high/intermediate
for region in ['MEC','MTG']:
 d=meta[meta['Brain Region']==region].copy();d=d[d['ADNC'].isin(['High','Intermediate']) & d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])].copy().reset_index(drop=True)
 sel=np.array([np.where(keys==k)[0][0] for k in d['donor_region']]);yy=Y[sel];d['TDP_pos']=d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(float);d['female']=(d['sex'].astype(str).str.lower()=='female').astype(float)
 z=pd.get_dummies(d[['TDP_pos','age','female','RIN','PMI','log_nuclei','ADNC']],drop_first=True,dummy_na=False).astype(float);z.insert(0,'const',1.0);Xd=z.to_numpy();B,se,t,pv,df=ols_matrix(yy,Xd);q=multipletests(pv[list(z.columns).index('TDP_pos')],method='fdr_bh')[1]
 out=pd.DataFrame({'region':region,'model':'AD_TDP+ vs AD_TDP- (ADNC High/Intermediate)','term':'TDP_pos','gene':g,'logFC':B[list(z.columns).index('TDP_pos')],'se':se[list(z.columns).index('TDP_pos')],'t':t[list(z.columns).index('TDP_pos')],'p':pv[list(z.columns).index('TDP_pos')],'fdr':q,'n':len(d)});allout.append(out);print(region,'direct',len(d),'FDR',int((q<.05).sum()),flush=True)
out=pd.concat(allout,ignore_index=True);out.to_csv(TAB+'/seaad_glia_gene_de.csv.gz',index=False,compression='gzip')
# pathway gene summaries and TYK2
rows=[]
for (region,model,term),z in out.groupby(['region','model','term']):
 for sn,gs in sets.items():
  x=z[z.gene.isin(gs)]
  rows.append({'region':region,'model':model,'term':term,'set':sn,'n_genes_tested':len(x),'n_p_lt_0.05':int((x.p<.05).sum()),'n_fdr_lt_0.05':int((x.fdr<.05).sum()),'median_logFC':float(x.logFC.median()) if len(x) else np.nan,'mean_logFC':float(x.logFC.mean()) if len(x) else np.nan,'min_p':float(x.p.min()) if len(x) else np.nan})
pd.DataFrame(rows).to_csv(TAB+'/seaad_glia_gene_set_summary.csv',index=False)
tyk=out[out.gene.isin(['TYK2','JAK1','STAT1','IFNAR1','IFNAR2','IRF7','ISG15','MX1','IFIT1','IFIT2','IFIT3','CXCL10'])]
tyk.to_csv(TAB+'/seaad_glia_key_genes.csv',index=False)
print('\nKEY GENES');print(tyk.to_string(index=False))
print('\nSET SUMMARY');print(pd.DataFrame(rows).to_string(index=False))
