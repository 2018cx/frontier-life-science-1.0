from pathlib import Path
import os, sys, json, hashlib
import numpy as np, pandas as pd, scipy.stats as st, statsmodels.formula.api as smf
os.chdir(Path(__file__).resolve().parent)
R=Path('raw');O=Path('out');rng=np.random.default_rng(718)
models=pd.read_csv(R/'Model.csv',index_col='ModelID',low_memory=False)
models=models[models.OncotreePrimaryDisease=='Invasive Breast Carcinoma'][['CellLineName','PatientID']];assert models.index.is_unique and models.PatientID.notna().all()
profile=pd.read_csv(R/'OmicsDefaultModelProfiles.csv').query('ProfileType=="dna"').set_index('ProfileID').ModelID;assert profile.is_unique
pdc=39712000 # inside observed guide cluster in both libraries
common='ERBB2 EGFR ERBB3 ERBB4 GRB7 STARD3 MIEN1 PGAP3 CDK12 TOP2A PIK3CA AKT1 KRAS BRAF ESR1 RPLP0 POLR2A PCNA'.split()
seqmap=pd.read_csv(R/'ScreenSequenceMap.csv',index_col='SequenceID');assert seqmap.index.is_unique
controls={k:set(pd.read_csv(R/('Achilles'+k+'Controls.csv')).Gene) for k in ['Nonessential','CommonEssential']}

def segments(absolute=False):
 name='Omics'+('Absolute' if absolute else '')+'CNSegmentsProfile.csv';a=pd.read_csv(R/name,dtype={'Chromosome':str});a=a[(a.Chromosome=='17')&a.ProfileID.isin(profile.index)];a['ModelID']=a.ProfileID.map(profile);a=a[a.ModelID.isin(models.index)]
 return a.rename(columns={'SegmentAbsoluteCN':'absolute','SegmentMean':'relative'}).sort_values(['ModelID','Start'])
def cn():
 v=models.copy()
 for flag,val in [(True,'absolute'),(False,'relative')]:
  a=segments(flag);b=a[(a.Start<=pdc)&(a.End>=pdc)].set_index('ModelID'); assert b.index.is_unique
  v=v.join(b[[val,'Start','End']].rename(columns={'Start':val+'Start','End':val+'End'}))
 return v

def read_breast(file):
 # Input is model x genes with many irrelevant lines; preserve original column names including IDs.
 import io
 with open(R/file) as f:
  h=next(f);s=''.join(l for l in f if l.split(',',1)[0] in models.index)
 v=pd.read_csv(io.StringIO(h+s),index_col=0);assert v.index.is_unique;return v

def symbol(v):
 g=v.copy();g.columns=g.columns.str.split(' ').str[0];return g.loc[:,~g.columns.duplicated()]

def controls_panel(v):
 s=pd.DataFrame(index=v.index)
 for name,genes in controls.items():s[name]=v.loc[:,v.columns.isin(genes)].median(axis=1)
 return s

def group(z):
 # give independent donors equal weight, collapse models by median before testing
 return z.groupby('PatientID').median(numeric_only=True)

def compare(z,feature,by='relative',threshold=2.,details=True):
 d=z[[feature,by]].dropna();x=d[d[by]>=threshold][feature].values;y=d[d[by]<threshold][feature].values
 if not len(x)*len(y):return
 u,p=st.mannwhitneyu(x,y);diff=np.median(x)-np.median(y);boot=lambda s:np.median(rng.choice(s,(5000,len(s))),axis=1);ci=np.quantile(boot(x)-boot(y),[.025,.975]);rho,rp=st.spearmanr(d[by],d[feature]);
 if details:print(feature,'by',by,threshold,len(x),len(y),'med_H/L,diff,CI,Pr(H<L),p,rho,p',*['%.4g'%t for t in [np.median(x),np.median(y),diff,*ci,1-u/len(x)/len(y),p,rho,rp]])
 return diff
def raw_library(lib,lines,seg):
 sm=seqmap[seqmap.Library==lib]; plasmid=sm[sm.ScreenID=='pDNA'].reset_index().set_index('pDNABatch').SequenceID
 sm=sm[sm.ModelID.isin(lines.index)&sm.PassesQC&(~sm.ExcludeFromCRISPRCombined)&(sm.DrugTreated==False)]
 print(lib,'screens',sm.ScreenID.nunique(),'models',sm.ModelID.nunique(),'seqs',len(sm),'days',sm.Days.unique());assert sm.ScreenID.nunique()==sm.ModelID.nunique()
 guide=pd.read_csv(R/(lib+'GuideMap.csv'));guide=guide[guide.UsedByChronos&(guide.nAlignments==1)].set_index('sgRNA');assert guide.index.is_unique
 guide['pos']=pd.to_numeric(guide.GenomeAlignment.str.extract('^chr17_(\\d+)_',expand=False));guide['symbol']=guide.Gene.str.split().str[0]
 selected=list(sm.index)+list(plasmid); path=R/(lib+'_counts.csv')
 using=selected+['Unnamed: 0'];counts=pd.read_csv(path,usecols=using,index_col=0,low_memory=False);print('count dimensions',counts.shape,counts.index.is_unique,'guides pre-match',len(guide));assert counts.index.is_unique
 guide=guide.loc[guide.index.intersection(counts.index)];counts=counts.loc[guide.index];print('counts NA',counts.isna().sum().sum(),'median reads, range',counts.sum().median(),counts.sum().min(),counts.sum().max())
 # Normalize to 10^6 and compute LFC against the correct library batch. Remove poorly sampled input guides.
 cpm=counts.div(counts.sum(axis=0))*1e6;lfc=pd.DataFrame(index=guide.index);allcols=[]
 for batch,q in sm.groupby('pDNABatch'):
  p=plasmid[batch];v=np.log2((cpm[q.index]+1).div(cpm[p]+1,axis=0));v.loc[counts[p]<30]=np.nan;allcols.append(v)
 lfc=pd.concat(allcols,axis=1);isE=guide.Gene.isin(controls['CommonEssential']);isN=guide.Gene.isin(controls['Nonessential']);center=lfc[isN].median();lfc-=center
 print('guide controls ess,noness',sum(isE),sum(isN),'median ess after centering',lfc[isE].median().median(),'target pDNA min',counts.loc[guide.symbol=='ERBB2',list(plasmid)].min().min())
 panel=guide.loc[(guide.pos-pdc).abs()<=250000].copy(); panel['Library']=lib; g=panel.index; t=panel.symbol=='ERBB2';local=panel.index[~t];target=panel.index[t]
 print('region control guides',len(local),'genes',panel.loc[local,'symbol'].nunique(),'ERBB2 guides',len(target))
 # Record guide counts before aggregation and the centered fold changes by replicate.
 counts.loc[g].join(panel).to_csv(O/(lib+'_local_counts.tsv'),sep='\t');lfc.loc[g].join(panel).to_csv(O/(lib+'_local_lfc.tsv'),sep='\t')
 lfc.T.assign(m=sm.ModelID).groupby('m').median().T.loc[g].join(panel).to_csv(O/(lib+'_local_model.tsv'),sep='\t')
 ans=[];allguides=[]
 for m,sample in sm.groupby('ModelID'):
  y=lfc[sample.index].median(axis=1);a=lines.loc[m];x=seg[seg.ModelID==m];match=[]
  if pd.notna(a.relative):
   for i in local:
    site=panel.at[i,'pos']; overlap=x[(x.Start<=site)&(x.End>=site)].relative
    if len(overlap)==1 and abs(np.log2(overlap.iloc[0]/a.relative))<=.2:match.append(i)
  vec=y.loc[target];nearb=y.loc[local].median();cm=y.loc[match].median() if len(match)>=3 else np.nan
  ans.append(dict(ModelID=m,library=lib,replicates=len(sample),ess=y[isE].median(),noness=y[isN].median(),target=vec.median(),local=nearb,within=vec.median()-nearb,nMatched=len(match),matched=cm,excess=vec.median()-cm,nTarget=vec.notna().sum()))
  for i,v in vec.items():allguides.append([m,i,v,v-cm])
 v=pd.DataFrame(ans).set_index('ModelID').join(lines);w=pd.DataFrame(allguides,columns=['ModelID','sgRNA','lfc','excess']).join(lines,on='ModelID'); w.to_csv(O/(lib+'_guides.tsv'),sep='\t');v.to_csv(O/(lib+'_tested.tsv'),sep='\t')
 print(lib,'matched guides count',v.nMatched.describe().to_dict());print('models per donor table',v.groupby('PatientID').size().value_counts().to_dict());return v,w
def rank(v,lines,by,cutoff,name):
 # all donors with both annotations and screen data; complete-case genes to rank on fixed denominators
 a=v.join(lines[['PatientID',by]],how='inner').dropna(subset=[by]);a=group(a);cls=a.pop(by)>=cutoff;a=a.dropna(axis=1)
 x=a[cls].values;y=a[~cls].values
 print(name,'genome rank nH/L,nGenes',x.shape,y.shape)
 med=np.median(x,axis=0)-np.median(y,axis=0);mean=x.mean(axis=0)-y.mean(axis=0)
 score=st.mannwhitneyu(x,y,axis=0,method='asymptotic').statistic/len(x)/len(y)
 table=pd.DataFrame(dict(medianDiff=med,meanDiff=mean,Ufrac=score),index=a.columns);table=table.join(table.rank(method='min').add_suffix('Rank')); table.to_csv(O/(name+'_rank.tsv'),sep='\t')
 print(table.loc[table.index.intersection(common)].sort_values('medianDiff').round(4).to_string());print('median top',table.nsmallest(5,'medianDiff').index.tolist())

def standardized(v,lines,name):
 m=symbol(v);x=m[m.columns.intersection(common)].join(lines).join(controls_panel(v));x['targetExcess']=x.ERBB2-x[['GRB7','STARD3','MIEN1','PGAP3']].median(axis=1); x['globalExcess']=x.ERBB2-x.Nonessential
 print(name,'total models',len(x),'donors',x.PatientID.nunique()); x.to_csv(O/(name+'_panel.tsv'),sep='\t');z=group(x)
 print('absolute at least 8');za=group(x.dropna(subset=['absolute','ERBB2']));compare(za,'ERBB2','absolute',8);compare(za,'targetExcess','absolute',8);rank(m,lines,'absolute',8,name+'_absolute')
 for by,cutoff in [('relative',2.),('rna',9.)]:
  if by not in x:continue
  z=group(x.dropna(subset=[by,'ERBB2']))
  print(name,by,'models before collapse',x[by].count());
  for k in ['ERBB2','targetExcess','GRB7','STARD3','EGFR','ERBB3','PIK3CA','CommonEssential','Nonessential','globalExcess']:
   compare(z,k,by,cutoff)
  rank(m,lines,by,cutoff,name+'_'+by)
  for vcut in ([1.5,3.,4.] if by=='relative' else [8.,10.]):compare(z,'ERBB2',by,vcut)
  g=z.dropna(subset=[by,'ERBB2']);diff=[compare(g.drop(index=idx),'ERBB2',by,cutoff,False) for idx in g.index];print('LOO delta range',min(diff),max(diff));print('below -0.5',pd.crosstab(g[by]>=cutoff,g.ERBB2<-.5))
  g=g.copy();g['high']=(g[by]>=cutoff).astype(int)
  if 'esr' in g:
   f=smf.ols('ERBB2 ~ high + esr + cycling + CommonEssential',g).fit(cov_type='HC3');print('adjusted high',f.nobs,f.params['high'],f.conf_int().loc['high'].values,f.pvalues['high'])
 return x

def expression(lines):
 r=symbol(read_breast('OmicsExpressionProteinCodingGenesTPMLogp1_breast.csv'));y=lines.join(r[['ERBB2','ESR1','MKI67','GRB7','STARD3']].rename(columns={'ERBB2':'rna','ESR1':'esr','MKI67':'cycling','GRB7':'grbRNA','STARD3':'stardRNA'}));print('n expression',y.rna.count());compare(group(y),'rna');return y

def integrated(lines):
 a=standardized(read_breast('D2_effect_breast.csv'),lines,'RNAi');b=standardized(read_breast('CRISPR_breast.csv'),lines,'CRISPR');
 z=group(lines.join(a.ERBB2.rename('D2')).join(b.ERBB2.rename('Chronos')));d=z.dropna(subset=['D2','Chronos']);print('cross modality',len(d),st.spearmanr(d.D2,d.Chronos));print('paired scores by donor',z[['relative','absolute','rna','D2','Chronos']].sort_values('relative',ascending=False).round(3).to_string())
 z.to_csv(O/'donor.tsv',sep='\t')
def rawtest(lines):
 seg=segments();v=[];guides=[]
 for lib in ['Avana','KY']:
  a,b=raw_library(lib,lines,seg);v.append(a);guides.append(b)
  for by,cut in [('relative',2.),('rna',9.)]:
   if by not in a:continue
   z=group(a.dropna(subset=[by]));print(lib,'donor counts',by,(z[by]>=cut).value_counts().to_dict())
   for name in ['target','local','within','excess','ess','noness']:compare(z,name,by,cut)
   print('individual guide differences raw and matched',by)
   for i,(guide,w) in enumerate(b.groupby('sgRNA')):
    d=group(w.dropna(subset=[by]));print(i+1,*[compare(d,name,by,cut,False) for name in ['lfc','excess']])
 v=pd.concat(v);v.to_csv(O/'raw_per_library.tsv',sep='\t');
 # Each drug-free model gets the median of its libraries; each donor gets median of models
 a=v.groupby(level=0).median(numeric_only=True).join(lines[['CellLineName','PatientID']]);a.to_csv(O/'raw_model.tsv',sep='\t');print(a[['CellLineName','relative','rna','target','matched','nMatched','excess']].sort_values('relative',ascending=False).round(3).to_string());
 for by,cut in [('relative',2.),('rna',9.)]:
  print('combined');z=group(a.dropna(subset=[by]));
  for k in ['target','matched','excess','within','ess','noness']:compare(z,k,by,cut)
  g=z.dropna(subset=['excess']);strong=g[g[by]>=cut];print('excess negatives',sum(strong.excess<0),len(strong),'within-group Wilcoxon',st.wilcoxon(strong.excess))
  diff=[compare(g.drop(index=i),'excess',by,cut,False) for i in g.index];print('LOO range',min(diff),max(diff))
 # raw counts check vs D2
 for f in ['RNAi','CRISPR']:
  g=pd.read_table(O/(f+'_panel.tsv'),index_col=0);d=group(a.join(g.ERBB2).dropna(subset=['ERBB2','excess']));print('raw excess vs',f,len(d),st.spearmanr(d.excess,d.ERBB2))
if __name__=='__main__':
 lines=expression(cn());lines.to_csv(O/'models.tsv',sep='\t');integrated(lines);rawtest(lines)
