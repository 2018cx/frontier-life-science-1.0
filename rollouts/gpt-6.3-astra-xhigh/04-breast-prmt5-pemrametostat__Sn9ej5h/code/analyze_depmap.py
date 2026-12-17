from pathlib import Path
import argparse, hashlib, itertools, math
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
D=Path('/app/analysis/data'); O=D.parent
sizes={'CRISPRGeneEffect.csv':(428678699,'6edf7ade09b9b34199210b559d4745d3'),'OmicsExpressionProteinCodingGenesTPMLogp1.csv':(506628654,'71794802b750ce77c422dad0720a40af'),'OmicsSomaticMutationsMatrixDamaging.csv':(147655356,'cb20fdbe1cf3b9b0d8ed4f53e1f399b6'),'OmicsAbsoluteCNGene.csv':(238808692,'16afffb33230de2fd13e15e753e28a9b')}
p=argparse.ArgumentParser();p.add_argument('--datadir',type=Path,help='directory of complete Figshare CSVs; defaults to compact columns bundled with the report');a=p.parse_args()

def read(name,genes):
    if a.datadir is None:
        source=D/'depmap_inputs'/(name+'.gz')
    else:
        source=a.datadir/name; size,md5=sizes[name]
        assert source.stat().st_size==size,(name,source.stat().st_size,size)
        with source.open('rb') as f: assert hashlib.file_digest(f,'md5').hexdigest()==md5,name
    def wanted(c):return c=='Unnamed: 0' or c.split(' ')[0] in genes
    d=pd.read_csv(source,usecols=wanted,index_col='Unnamed: 0');d.index.name='ModelID';d.columns=[x.split(' ')[0] for x in d.columns];assert d.index.is_unique and d.columns.is_unique
    return d

# Benchmark a dependency against method anchors and pathway-related controls.
controls=['WDR77','PRMT1','RB1','CDK4','CCND1','RPA3','POLR2D','OR2J3','ACTL7A','CDK6','ESR1']
E=read('CRISPRGeneEffect.csv',['PRMT5']+controls)
rna=['PRMT5','RB1','ESR1','MTAP','MKI67','PGR','ERBB2']
X=read('OmicsExpressionProteinCodingGenesTPMLogp1.csv',rna).add_suffix('_rna')
M=read('OmicsSomaticMutationsMatrixDamaging.csv',['RB1','TP53']).add_suffix('_mut')
C=read('OmicsAbsoluteCNGene.csv',['RB1','MTAP','PRMT5']).add_suffix('_cn')
meta=pd.read_csv(D/'Model.csv').set_index('ModelID')
assert meta.index.is_unique
B=E.join(meta[['CellLineName','PatientID','OncotreeLineage','OncotreePrimaryDisease','ModelSubtypeFeatures']]).join(X).join(M).join(C)
assert B.OncotreeLineage.notna().all()
b=B.loc[B.OncotreeLineage.eq('Breast')&B.OncotreePrimaryDisease.ne('Non-Cancerous')].copy()
b['ER_annotation_positive']=b.ModelSubtypeFeatures.fillna('').str.contains(r'\bER\+')
b['ER_annotation_expanded']=b.ER_annotation_positive|b.ModelSubtypeFeatures.fillna('').str.contains(r'\bER,\s*PR\+')
b['ER_annotation_TNBC']=b.ModelSubtypeFeatures.fillna('').str.contains(r'\bTNBC\b')
b['genetic_RB_loss']=(b.RB1_cn==0)|(b.RB1_mut==2)|((b.RB1_mut==1)&(b.RB1_cn==1))
b['genetic_RB_intact_proxy']=(b.RB1_cn>=1)&(b.RB1_mut==0)
print('matrices models',*[f'{i}:{len(x)}' for i,x in zip(['CRISPR','RNA','damage','CN'],[E,X,M,C])], 'screened cancer breast',len(b))
print('missing per breast',b[['ESR1_rna','RB1_rna','MTAP_rna','RB1_mut','RB1_cn']].isna().sum().to_dict())
print('repeat breast patients',b[b.PatientID.duplicated(keep=False)].sort_values('PatientID')[['CellLineName','PatientID']].to_dict('records'))
print('PRMT5 in Achilles positive anchors, DepMap 90th percentile essentials',*(s in (D/n).read_text().splitlines() for s,n in [('PRMT5 (10419)','achilles'),('PRMT5 (10419)','essentials')]))
for subset,s in [('all screened',B),('breast cancer',b),('all other screened',B[~B.index.isin(b.index)])]:
 print(subset,'n',len(s),'stats gene N median q10 q90 fraction<-0.5')
 for g in ['PRMT5','WDR77','PRMT1','RPA3','POLR2D','OR2J3','ACTL7A']:
  if g in s:
   w=s[g].dropna(); print(g,len(w),round(w.median(),4),np.round(w.quantile([.1,.9]).values,4).tolist(),round((w<-.5).mean(),4))
print('ER annotation counts',b[['ER_annotation_positive','ER_annotation_expanded','ER_annotation_TNBC']].sum().to_dict())
print('All breast assessed RNA/model states')
show=['CellLineName','ModelSubtypeFeatures','ESR1_rna','RB1_rna','RB1_cn','RB1_mut','MTAP_rna','PRMT5','WDR77','CDK4','CCND1','RB1']
print(b[show].sort_values('ESR1_rna',ascending=False).to_string(float_format=lambda v:f'{v:.3f}'))

def summarize(hi,lo,genes=('PRMT5','WDR77','PRMT1','CDK4','CCND1','RB1','POLR2D','ACTL7A')):
 for g in genes:
  if g not in hi:continue
  x,y=hi[g].dropna().to_numpy(),lo[g].dropna().to_numpy(); nx,ny=len(x),len(y)
  if not nx or not ny: continue
  delta=x.mean()-y.mean(); median=np.median(x)-np.median(y)
  if nx>1 and ny>1:
   v,w=x.var(ddof=1)/nx,y.var(ddof=1)/ny; df=(v+w)**2/(v**2/(nx-1)+w**2/(ny-1)); half=stats.t.ppf(.975,df)*np.sqrt(v+w);ci=[round(delta-half,4),round(delta+half,4)]
  else:ci=None
  z=np.r_[x,y]
  if math.comb(nx+ny,nx)<=100000:
   ix=np.array(list(itertools.combinations(range(nx+ny),nx))); z1=z[ix].sum(axis=1); dv=z1/nx-(z.sum()-z1)/ny
   p2=(np.abs(dv)>=abs(delta)-1e-10).mean(); pneg=(dv<=delta+1e-10).mean()
  else:
   rv=stats.permutation_test((x,y),lambda x,y,axis:-x.mean(axis=axis)+y.mean(axis=axis),alternative='greater',n_resamples=19999,random_state=2026); pneg=rv.pvalue; p2=np.nan
  print(g,'n',nx,ny,'group_means',np.round([x.mean(),y.mean()],4).tolist(),'mean_delta',round(delta,4),'Welch_CI95',ci,'median_delta',round(median,4),'p_2s',round(p2,4),'p_neg',round(pneg,4))
 return

bx=b.dropna(subset=['ESR1_rna','RB1_rna']).copy()
# ESR1 cut at 2 log2(TPM+1), use >3 and independent DepMap subtype annotations as sensitivity analyses.
for cut in [1,2,3,4]:
 print('ESR1 RNA threshold',cut,'ER annotated (expanded) meeting',int((bx.ER_annotation_expanded&(bx.ESR1_rna>=cut)).sum()),'TNBC annotated meeting',int((bx.ER_annotation_TNBC&(bx.ESR1_rna>=cut)).sum()))
for ername,er in [('rna_esr_ge2',bx.ESR1_rna>=2),('rna_esr_ge3',bx.ESR1_rna>=3),('annotated_strict',b.ER_annotation_positive),('annotated_expanded',b.ER_annotation_expanded),('rna_esr_lt2',bx.ESR1_rna<2),('all_breast',pd.Series(True,index=b.index))]:
 s=(b if ername.startswith('annotated') or ername=='all_breast' else bx)[er]
 for rbname,loss,ref in [ ('RB1_rna_lt1',s.RB1_rna<1,s.RB1_rna>=1),('RB1_rna_lt2',s.RB1_rna<2,s.RB1_rna>=2),('RB1_genetic_strict',s.genetic_RB_loss,s.genetic_RB_intact_proxy),('RB1_any_LoF_or_CN0',(s.RB1_mut>=1)|(s.RB1_cn==0),s.genetic_RB_intact_proxy),('RB1_rna_lt1_or_genetic', (s.RB1_rna<1)|s.genetic_RB_loss,(s.RB1_rna>=1)&s.genetic_RB_intact_proxy) ]:
  h,l=s[loss],s[ref];print('\nCONTRAST',ername,rbname,'n',len(h),len(l),'loss IDs',h.CellLineName.tolist(),'loss effects',h.PRMT5.round(3).tolist());summarize(h,l)
  if ername=='rna_esr_ge2' and rbname in ['RB1_rna_lt1','RB1_genetic_strict']:
   if len(h)>=2:
    print('leave_one_loss_model_out PRMT5',[(nm,round(h.drop(index=i).PRMT5.mean()-l.PRMT5.mean(),4)) for i,nm in h.CellLineName.items()])
# Continuous score uses all expression-profiled breast cancer models, retaining
# low-expressing controls and guarding against a single dichotomization.
for x in ['RB1_rna','ESR1_rna','MTAP_rna','MKI67_rna']:
 bx[x+'_z']=(bx[x]-bx[x].mean())/bx[x].std()
for g in ['PRMT5','WDR77','CDK4','CCND1','RB1']:
 for cov in ['', ' + MTAP_rna_z + MKI67_rna_z']:
  fit=smf.ols(f'{g} ~ RB1_rna_z * ESR1_rna_z'+cov,bx).fit(cov_type='HC3'); k='RB1_rna_z:ESR1_rna_z'; mt='MTAP_rna_z';
  print('CONTINUOUS',g,cov,'n',int(fit.nobs),'RB1 beta',round(fit.params['RB1_rna_z'],4),'interaction',round(fit.params[k],4),'CI',fit.conf_int().loc[k].round(4).tolist(),'p',round(fit.pvalues[k],4),'MTAP beta',round(fit.params.get(mt,np.nan),4))
for g in ['PRMT5','CDK4','CCND1']:
 d=bx.drop_duplicates('PatientID'); fit=smf.ols(f'{g} ~ RB1_rna_z * ESR1_rna_z + MTAP_rna_z + MKI67_rna_z',d).fit(cov_type='HC3');k='RB1_rna_z:ESR1_rna_z'
 print('PATIENT_DEDUP',g,int(fit.nobs),round(fit.params[k],4),fit.conf_int().loc[k].round(4).tolist(),round(fit.pvalues[k],4))
b.to_csv(O/'depmap_breast_models.tsv',sep='\t',float_format='%.6g')
