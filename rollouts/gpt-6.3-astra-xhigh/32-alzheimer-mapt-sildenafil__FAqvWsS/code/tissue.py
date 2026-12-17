from pathlib import Path
import os,zipfile,io
os.chdir(Path(__file__).resolve().parent)
import pandas as pd,numpy as np,statsmodels.api as sm,scipy.stats as st
from statsmodels.stats.multitest import multipletests
D=pd.read_csv('DonorInformation.csv');P=pd.read_csv('ProteinAndPathologyQuantifications.csv');Z=zipfile.ZipFile('fpkm.zip');G=pd.read_csv(Z.open('rows-genes.csv'));R=pd.read_csv(Z.open('columns-samples.csv'))
print('ACT',D.shape,P.shape,R.shape,'unique matched sets',D.control_set.nunique());print(P.groupby('structure_acronym').donor_id.nunique());print(R.groupby('structure_acronym').structure_name.first())
markers='RBFOX3 SNAP25 SYT1 SYP NEFL ENO2'.split();genes=G[G.gene_symbol.isin(markers+['MAPT','PDE5A'])].set_index('gene_id').gene_symbol;print(genes)
with Z.open('fpkm_table_unnormalized.csv') as f:
 header=next(f);idx={str(i).encode() for i in genes.index};m=pd.read_csv(io.BytesIO(header+b''.join(l for l in f if l.split(b',',1)[0].strip(b'"') in idx)),index_col=0).rename(index=genes).T
m.index=m.index.astype(int);R=R.join(m,on='rnaseq_profile_id',validate='1:1');assert not R.MAPT.isna().any()
F={'ihc_at8':'at8','ihc_at8_ffpe':'fixed','ihc_tau2_ffpe':'tau2','ptau_ng_per_mg':'t181','ptau_over_tau_ratio':'ratio','tau_ng_per_mg':'total','ihc_a_beta':'ab','ihc_a_beta_ffpe':'abf','ihc_a_syn':'syn','ihc_iba1_ffpe':'iba','ihc_gfap_ffpe':'gfap','ihc_ptdp_43_ffpe':'tdp','isoprostane_pg_per_mg':'iso'}
P=P.rename(columns=F).merge(R[['donor_id','structure_acronym']+m.columns.to_list()],on=['donor_id','structure_acronym'],validate='1:1');assert len(P)==377
print('ratio maximum and median absolute arithmetic error',P.ratio.max(),(P.ratio-P.t181/P.total).abs().median());print('missingness',P.groupby('structure_acronym')[list(F.values())].count().to_string())
D['ageN']=D.age.replace({'90-94':'92','95-99':'97','100+':'100'}).astype(float);D['male']=(D.sex=='M').astype(int);D['tbi']=(D.ever_tbi_w_loc=='Y').astype(int);D['e4']=D.apo_e4_allele.map({'Y':1,'N':0});D['dem']=(D.dsm_iv_clinical_diagnosis!='No Dementia').astype(int);D['AD']=(D.dsm_iv_clinical_diagnosis=="Alzheimer's Disease Type").astype(int);D['other']=D.dem-D.AD;D['prob']=D.nincds_arda_diagnosis.str.startswith('Probable').astype(int)
D=D.merge(pd.read_csv('weights.csv'),left_on='name',right_on='Donor ID',validate='1:1');print('weights',D.Weight.describe());print(pd.crosstab(D.dsm_iv_clinical_diagnosis,D.cerad));print(pd.crosstab(D.prob,D.cerad));print(pd.crosstab(D.braak,D.cerad))
# One observation per donor; require both cortical regions for cortex average.
cols=list(F.values())+m.columns.to_list();P['neur']=np.log2(P[markers]+1).mean(axis=1);cols+=['neur']
def dataset(region):
 if region=='CTX':
  w=P[P.structure_acronym.isin(['PCx','TCx'])].groupby('donor_id')[cols];r=w.mean().where(w.count()==2)
 else:r=P[P.structure_acronym==region].set_index('donor_id')[cols]
 return D.merge(r,left_on='donor_id',right_index=True,validate='1:1')
rows=[]
def fit(d,tag,y,x,cov='',weighted=False):
 cov=cov.split(); z=d[[y,x]+cov].dropna().astype(float); orig=z.copy();w=d.loc[z.index,'Weight'] if weighted else np.ones(len(z))
 for c in z:
  if z[c].nunique()>2:
   a=z[c].rank();z[c]=(a-a.mean())/a.std()
 X=sm.add_constant(z.drop(columns=y)); model=sm.WLS(z[y],X,weights=w)
 if 'control_set' in d:
  clusters=d.loc[z.index,'control_set'];res=model.fit(cov_type='cluster',cov_kwds={'groups':clusters},use_t=True);ncl=clusters.nunique()
 else:res=model.fit(cov_type='HC3',use_t=True);ncl=len(z)
 b=res.params[x];lo,hi=res.conf_int().loc[x];p=res.pvalues[x];rho=st.spearmanr(orig[x],orig[y]).statistic
 rows.append([tag,y,x,len(z),ncl,rho,b,lo,hi,p,' '.join(cov)]);
base='ageN male tbi';full=base+' neur gfap iba syn tdp';
for rg in ['TCx','PCx','HIP','FWM','CTX']:
 d=dataset(rg);d.to_csv('tables/ACT_'+rg+'.csv',index=False)
 for x in ['cerad','ab','braak']:
  fit(d,rg,'at8',x,base)
  if x!='braak':fit(d,rg+'_full','at8',x,full)
 if rg!='TCx': continue
 print('temporal clinical',pd.crosstab(d.dsm_iv_clinical_diagnosis,d.cerad));print(d.groupby('cerad')[['at8','tau2','t181','total','MAPT','ab']].median());print(d.groupby('dsm_iv_clinical_diagnosis').at8.agg(['size','median']))
 for y in ['fixed','tau2','t181','ratio','total','MAPT','PDE5A','neur','syn','tdp','gfap','iba','iso']:
  fit(d,'endpoint',y,'cerad',base)
 for y in ['t181','ratio','total','fixed','tau2','MAPT','at8']:
  fit(d,'cross',y,'abf',full)
 fit(d,'plusTotal','at8','cerad',full+' total MAPT');fit(d,'plusAPOE','at8','cerad',full+' e4');fit(d,'plusOx','at8','cerad',full+' iso');fit(d,'weighted','at8','cerad',full,True);fit(d,'clinicalAdj','at8','cerad',full+' dem')
 for val in (0,1):
  fit(d[d.dem==val],'dementia'+str(val),'at8','cerad',base);fit(d[d.tbi==val],'tbi'+str(val),'at8','cerad','ageN male')
 fit(d,'ADvsNone','at8','AD',base+' other');fit(d[d.dem==1],'ADvsOther','at8','AD',base);fit(d[(d.prob==1)|(d.dem==0)],'probvsNone','at8','prob',base);fit(d,'history','at8','tbi','male ageN cerad');fit(d,'withinPLAQUE','at8','dem',base+' cerad');fit(d,'t181','t181','at8',base);fit(d,'total','total','at8',base);fit(d,'MAPT','MAPT','at8',base+' neur')
# Direct regional contrast in the same people on the log scale.
a=P.pivot(index='donor_id',columns='structure_acronym',values='at8');dif=D.join(np.log2(a.TCx/a.FWM).rename('cortexWM'),on='donor_id');fit(dif,'regional','cortexWM','cerad',base)
M=pd.read_excel('sea_donor_metadata.xlsx').set_index('Donor ID');S=pd.DataFrame(index=M.index);S['ageN']=M['Age at Death'];S['male']=(M.Sex=='Male').astype(int);S['pmi']=M.PMI;S['source']=(M['Primary Study Name']!='ACT').astype(int);S['edu']=M['Years of education'];S['e4']=M['APOE Genotype'].str.contains('4').astype(int);S['dem']=(M['Cognitive Status']=='Dementia').astype(int);S['AD']=(M['Consensus Clinical Dx (choice=Alzheimers disease)']=='Checked').astype(int);S['thal']=M.Thal.str[-1].astype(int);S['cerad']=M['CERAD score'].map({'Absent':0,'Sparse':1,'Moderate':2,'Frequent':3});S['micro']=M['Total Microinfarcts (not observed grossly)'];S['lewy']=(~M['Highest Lewy Body Disease'].str.startswith('Not Identified')).astype(int);S['late']=M.LATE.str.contains('Stage').astype(int)
Q=pd.read_excel('sea_neuropathology-063026.xlsx',sheet_name='MTG');Q=Q[Q['analysis region']=='Grey matter'].set_index('Donor ID');S=S.join(Q.rename(columns={**{'percent '+c+' positive area':k for c,k in zip(['AT8','6e10','Iba1','GFAP','aSyn','pTDP43'],['at8','ab','iba','gfap','syn','tdp'])},'number of NeuN positive cells per area':'neu'})[['at8','ab','iba','gfap','syn','tdp','neu']],validate='1:1');L=pd.read_excel('sea_luminex.xlsx',header=1).set_index('Donor ID');print(L.columns);L.columns=['r40','r42','rtau','rpt','g40','g42','gtau','gpt'];S=S.join(L,validate='1:1');print('SEA',S.shape,'ID overlap with original ACT',len(set(S.index)&set(D.name)));print('missing:',S.isna().sum().sum());print(pd.crosstab(S.thal,S.dem));print(S.groupby('thal')[['at8','ab','neu','rpt','gpt']].median());print('clinical',pd.crosstab(S.AD,S.dem));print('study',M['Primary Study Name'].value_counts());print('max ages',S.ageN.min(),S.ageN.max());print('zeros', (S[['at8','ab','tdp','syn']]==0).sum())
sb='ageN male pmi source';sf=sb+' neu gfap iba lewy late micro'
for x in ['thal','cerad','ab','r42','g42']:
 fit(S,'sea','at8',x,sb);fit(S,'sea_full','at8',x,sf)
for y in ['neu','gfap','iba','syn','tdp','micro','rtau','rpt','gtau','gpt']:
 fit(S,'sea_endpoint',y,'thal',sb)
 if y in ['rtau','rpt','gtau','gpt']: fit(S,'sea_agree',y,'at8',sb)
for val in (0,1):fit(S[S.dem==val],'SEA_dem'+str(val),'at8','thal',sb)
fit(S,'SEA_ad','at8','AD',sb);fit(S[S.dem==1],'SEA_adVSother','at8','AD',sb);fit(S,'SEA_clinical','at8','dem',sf+' thal');fit(S,'SEA_apo','at8','thal',sf+' e4 dem');fit(S,'SEA_local','at8','thal',sb+' neu gfap iba syn tdp micro');fit(S[S.source==0],'SEA_ACT','at8','thal',sf.replace(' source',''))
C=pd.read_excel('sea_cognitive_scores.xlsx')[['Donor ID','age_vis','MEM_E']].dropna().merge(S[['ageN']],left_on='Donor ID',right_index=True,validate='m:1');C['before']=C.ageN-C.age_vis;print('nonmissing memory',C.shape,C.before.describe());print('after death',(C.before<0).sum());print('duplicate ages',C.duplicated(['Donor ID','age_vis']).sum())
for window in [10,99]:
 sub=C[C.before.between(0,window)].groupby(['Donor ID','age_vis'],as_index=False).agg({'MEM_E':'mean','before':'first'});m=[]
 for id,d in sub.groupby('Donor ID'):
  span=d.age_vis.max()-d.age_vis.min()
  if len(d)>=3 and span>=3:m.append([id,st.linregress(d.age_vis,d.MEM_E).slope,span,len(d),d.before.min()])
 tmp=pd.DataFrame(m,columns=['id','slope','span','nvis','gap']).set_index('id');print('window',window,'slopes',tmp.shape,'n ages',tmp.nvis.sum());print(tmp.describe());s=S.join(tmp,how='inner');s.to_csv('tables/memory'+str(window)+'.csv');print(s.groupby(pd.qcut(s.at8,4,labels=False)).slope.agg(['median','count']));
 for j,cov in enumerate([sb+' edu',sb+' edu thal',sf+' edu thal',sf+' edu thal gap span']):fit(s,'mem'+str(window)+'_'+str(j),'slope','at8',cov)
 fit(s[s.thal>=3],'mem'+str(window)+'high','slope','at8',sb+' edu thal');fit(s[s.source==0],'mem'+str(window)+'ACT','slope','at8','ageN male pmi edu thal')
S.to_csv('tables/SEA.csv');out=pd.DataFrame(rows,columns='tag outcome x n units rho beta low high p terms'.split());out['q']=multipletests(out.p,method='fdr_bh')[1];out.to_csv('tables/tissue.csv',index=False);print('Number of models',len(out));print(out.drop(columns='terms').to_string(index=False,float_format=lambda x:'%.4g'%x))
