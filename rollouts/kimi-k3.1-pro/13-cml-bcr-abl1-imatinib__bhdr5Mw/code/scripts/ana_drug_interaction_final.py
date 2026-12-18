import gzip,re,io
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
from scipy.stats import mannwhitneyu
text=gzip.open('analysis/data/GSE10283_family.soft.gz','rt').read()
blocks=text.split('^SAMPLE = ')[1:]
recs=[]
for b in blocks:
 gsm=b.splitlines()[0].strip()
 title=re.search(r'^!Sample_title = (.*)',b,re.M).group(1)
 if re.search(r'^!Sample_label_ch1 = Cy5',b,re.M):sign=-1
 elif re.search(r'^!Sample_label_ch1 = Cy3',b,re.M):sign=1
 else:raise ValueError('Missing dye orientation '+gsm)
 buf=b[b.index('!sample_table_begin'):b.index('!sample_table_end')]
 buf=buf.replace('!sample_table_begin\n','',1)
 dat=pd.read_csv(io.StringIO(buf),sep='\t').set_index('ID_REF').iloc[:,0]
 dat=pd.to_numeric(dat,errors='coerce').dropna()*sign
 # The test channel is channel 1 when source 1 is the leukemia RNA; reverse-channel slides are negated.
 if dat.index.duplicated().any():
  bad=dat.index[dat.index.duplicated()].tolist();raise ValueError(('duplicate spots!',gsm,bad[:5]))
 rec=(gsm,title,sign,dat)
recs=[]
records=[]
# Decoding uses normalized log2(test/reference); dye swap negates ratio.
dicts=[]
for b in blocks:
 gsm=b.splitlines()[0].strip();title=re.search(r'^!Sample_title = (.*)',b,re.M).group(1)
 sign=-1 if re.search(r'^!Sample_source_name_ch1 = Stratagene Universal Human Reference RNA',b,re.M) else 1
 dat=pd.read_csv(io.StringIO(b[b.index('!sample_table_begin')+len('!sample_table_begin'):b.index('!sample_table_end')]),sep='\t').set_index('ID_REF').iloc[:,0]
 vals=pd.to_numeric(dat,errors='coerce').dropna()*sign
 dicts.append(vals)
 records.append((gsm,title,sign))
records=pd.DataFrame(records,columns=['gsm','title','sign'])
records['line']=records.title.str.split('_').str[0]
records['ph']=records.line.isin(['K562','KU812','JK1','LAMA84','Meg01'])
records['drug']=records.title.str.contains(r'\+IM').map({True:'imatinib',False:'untreated'})
records['rep']=records.title.str.extract(r'(technical replicate [12])')[0].fillna('single')
records['h']=records.title.str.extract(r'_([0-9]+)h')[0]
print('SAMPLE_RECORDS',records.groupby(['line','ph','drug','rep']).size().to_string())
print('DYE_SIGNS',records.groupby(['rep','sign']).size().to_dict())
by_sample=dict(zip(records.gsm,dicts))
# pair dye-swapped technical replicates to correct ratio orientation.
effects=[]
for line,gp in records.groupby('line'):
 dd={}
 for rep,gg in gp.groupby('rep'):
  for h,gg in gg.groupby('h'):
   if len(gg[gg.drug=='untreated'])!=1 or len(gg[gg.drug=='imatinib']) != 1:
    raise ValueError('Bad pairing '+line+rep+str(h)+str(gg))
   k=" | ".join(gg.gsm.astype(str).tolist())
   treated=by_sample[gg.loc[gg.drug=='imatinib','gsm'].iloc[0]]
   control=by_sample[gg.loc[gg.drug=='untreated','gsm'].iloc[0]]
   d=(treated-control).dropna();dd[f'{rep}_{h}']=d
 effect=pd.concat(dd,axis=1).mean(axis=1);effect.name=line
 effects.append(effect)
D=pd.concat(effects,axis=1)
# same filter for all models means line missing not confounded with expression presence
D=D[D.notna().all(axis=1)]
print('DEFLAK',D.shape,'Complete test spots all ten lines across four contrasts')
pos=[c for c in D.columns if c in ['K562','KU812','JK1','LAMA84','Meg01']];tabs=[c for c in D.columns if c not in pos]
rng=np.random.default_rng(484)
obs=D[pos].mean(axis=1)-D[tabs].mean(axis=1)
n=9999
z=np.empty((len(D),n),dtype=np.float32);raw=D.to_numpy()
for i in range(n):
 mask=rng.permutation([0]*len(tabs)+[1]*len(pos)).astype(bool)
 z[:,i]=raw[:,mask].mean(axis=1)-raw[:,~mask].mean(axis=1)
p=(1+(np.abs(z)>=np.abs(obs.to_numpy()[:,None])).sum(axis=1))/(n+1)
fdr=multipletests(p,method='fdr_bh')[1]
res=pd.DataFrame({'spot':D.index,'phplus_minus_phminus':obs,'p_perm':p,'fdr':fdr}).set_index('spot')
# Annotation join from previously loaded valid tab table
lines=open('analysis/data/GPL4861.soft').read().splitlines();start=next(i for i,x in enumerate(lines) if x.startswith('ID\t'));end=next(i for i,x in enumerate(lines[start:],start) if x.startswith('!platform_table_end'))
annot=pd.read_csv(io.StringIO('\n'.join(lines[start:end])),sep='\t',dtype=str).drop_duplicates('ID').set_index('ID')
annot.index=annot.index.astype(str);res=res.join(annot)
res.to_csv('analysis/data/valid_imatinib_ph_interaction.csv')
D.to_csv('analysis/data/valid_drug_deltas_all_ph_lines.csv')
res.sort_values('fdr').to_csv('analysis/data/valid_imatinib_ph_interaction_sorted.csv')
print('EFFECT_BY_LINE',D.mean().to_string())
print('TOP',res.sort_values('fdr').head(30)[['phplus_minus_phminus','p_perm','fdr']].to_string())
print('N_SIG_FDR',[(cut,float((res.fdr<cut).sum())) for cut in [0.01,.05,.1]])
print('NALIGNED',len(res),'PERMUTATIONS',n)
print('TARGET_CONTROLS',res[res.ReporterID.astype(str).str.contains('ABL|BCR|STAT|ACTIN|,',regex=True,case=False,na=False)][['phplus_minus_phminus','p_perm','fdr','ReporterID']].sort_values('fdr').to_string())
# simpler total expression/drug effect per cell line, summary absolute effect size, association not treatment sensitivity.
print('N_PHPLUS_RESPONSE_GT1',[(v,float((D[v].abs()>1).sum())) for v in D.columns])
try:
 print('TARGET_NAMED',res[res.ReporterID.str.contains('SOCS|PIM1|CISH|DUSP6|ABL|BCR',case=False,na=False)][['ReporterID','phplus_minus_phminus','fdr']].to_string())
except:pass
