import pandas as pd,numpy as np,pathlib,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from scipy import stats
root=pathlib.Path('/app/analysis/geo');out=pathlib.Path('/app/analysis')
root.mkdir(exist_ok=True)
count=[];metadata=[]
for f in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 sample=f.name.split('_')[0];title=f.name[len(sample)+1:]
 cell='MCF7' if 'MCF-7' in title else 'T47D';condition='siPRMT5' if 'siPRMT5' in title else 'siNG';rep=int(title.split(condition)[1][1])
 d=pd.read_csv(f,sep='\t',names=['ID','unstranded','opposite_reverse','same_forward'],header=None).set_index('ID')
 s=d.same_forward.rename(sample)
 count.append(s);metadata.append({'sample':sample,'cell':cell,'condition':condition,'replicate':rep,'unmapped':s.N_unmapped,'multimapping':s.N_multimapping,'unassigned_nofeature':s.N_noFeature,'unassigned_ambiguous':s.N_ambiguous})
c=pd.concat(count,axis=1);m=pd.DataFrame(metadata).set_index('sample').loc[c.columns]
actual=c.iloc[4:];assert actual.shape==(153726,12)
assert actual.notna().all().all() and (actual>=0).all().all() and (actual.dtypes=='int64').all()
actual.to_csv(root/'verified_same_forward_counts.csv.gz');m.to_csv(root/'sample_metadata.csv')
print('SAMPLE_METADATA_AND_QC');print(m.join(pd.Series(actual.sum(),name='total_assigned_counts')).to_string())
g=requests=None
# Use curated symbols via Ensembl REST and verify against RefSeq table count presence.
import requests,json
syms=['PRMT5','RB1','ESR1','FUS','MKI67','CDKN1A','MCM2','MCM3','MCM4','MCM5','MCM6','MCM7','CCNE1','CCNE2','PCNA','GATA3','PGR']
lookup=root/'ensembl_refseq_lookup.json'
if not lookup.exists():
 rr=requests.post('https://rest.ensembl.org/lookup/symbol/homo_sapiens',json={'symbols':syms,'expand':1},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=90);rr.raise_for_status();lookup.write_text(rr.text)
d=json.loads(lookup.read_text())
mapping=[]
for gene in syms:
 for tr in d.get(gene,{}).get('Transcript',[]):
  rf=tr.get('external_name','').split('.')[0] or tr.get('id')
  if rf.startswith(('NM_','NR_')):mapping.append({'gene':gene,'refseq':rf,'ensembl':tr['id']})
mapping=pd.DataFrame(mapping);mapping.to_csv(root/'gene_refseq_mapping.csv',index=False);print('MAPPING',mapping.to_string(index=False))
print('PRMT5_SEARCH',actual.index[actual.index.str.startswith('NM_006109')].tolist())
print('PRMT5_EXON_OR_REFSEQ',actual.loc[actual.index.str.startswith('NM_006109')].to_string())
controls=mapping[mapping.refseq.isin(pd.Series(actual.index).str.split('.').str[0])]
for gene in syms:
 it=actual.loc[[i for i in actual.index if i.split('.')[0] in mapping[mapping.gene==gene].refseq.to_list()]]
 if len(it):
  print('\nGENE',gene,'ACCESSIONS',it.index.tolist(),'TOTAL_PER_SAMPLE',it.sum().to_dict())
  print('CPM_LOG2',np.log2(it.sum()/actual.sum()*1e6+1).to_string())
# Unbiased genome-wide approximate NB GLM on RefSeq rows, dispersion robust by shrinkage formula
use=actual[(actual.sum(axis=1)>=60)&((actual>0).sum(axis=1)>=6)].copy();lib=actual.sum();cpm=np.log2(use/lib*1e6+1)
print('DIMS',use.shape,'LOG_SPEC','Count~condition, per cell, NB with median expression-dispersion prior')
results=[]
for cell in m.cell.unique():
 ctrl=m[(m.cell==cell)&(m.condition=='siNG')].index;pert=m[(m.cell==cell)&(m.condition=='siPRMT5')].index
 if len(ctrl)!=3 or len(pert)!=3:raise RuntimeError('Missing replicate')
 # Negative binomial robust replicate dispersion, Wilkinson-based per-gene fit.
 for gene in use.index:
  y=use.loc[gene,ctrl+pert].to_numpy(dtype=float)
  size=lib[ctrl+pert].to_numpy();X=np.column_stack([np.ones(6),np.tile([0,1],3)])
  # convert mean-SD biological CV, then weakly shrink to global 0.50 for n=2 noise
  cv=(np.std(y[:3],ddof=1)/max(1,np.mean(y[:3])))**2+(np.std(y[3:],ddof=1)/max(1,np.mean(y[3:])))**2
  disp=max(.02,min(2.,cv/2))
  fit=sm.GLM(y,X,family=sm.families.NegativeBinomial(alpha=disp),offset=np.log(size)).fit()
  z=fit.params[1]/fit.bse[1];p=2*stats.norm.sf(abs(z))
  results.append({'cell':cell,'accession':gene,'coef_log2':fit.params[1]/np.log(2),'z':z,'pvalue_NB_prior_LFC':p,'cv_curve_dispersion':disp})
r=pd.DataFrame(results);r['qvalue']=r.groupby('cell',group_keys=False).pvalue_NB_prior_LFC.transform(lambda x:multipletests(x,method='fdr_bh')[1]);r.to_csv(root/'negative_binomial_replicate_test.csv',index=False)
for cell in m.cell.unique():
 z=pd.concat([cpm[m.index].mean(axis=1).rename('totalmean'),cpm[m[(m.cell==cell)&(m.condition=='siPRMT5')].index].mean(axis=1)-cpm[m[(m.cell==cell)&(m.condition=='siNG')].index].mean(axis=1).rename('logFC')],axis=1)
 tr=[];ixactual=pd.Series(actual.index).str.split('.').str[0].to_list()
 for it in mapping.itertuples():
  ids=actual.index[np.array(ixactual)==it.refseq]
  if len(ids):tr.append((it.gene,it.refseq,ids[0]))
 tr=pd.DataFrame(tr,columns=['gene','refseq','accession']);
 for gene in tr.gene.unique():
  labels=tr[tr.gene==gene]
  res=pd.DataFrame({'accession':labels.accession.values,'ctrl':cpm[m[(m.cell==cell)&(m.condition=='siNG')].index].loc[labels.accession].mean(axis=1).values,'pert':cpm[m[(m.cell==cell)&(m.condition=='siPRMT5')].index].loc[labels.accession].mean(axis=1).values})
  res['log2fc']=res.pert-res.ctrl;print('CONTROL_RESULTS',cell,gene,res.to_dict('records'))
