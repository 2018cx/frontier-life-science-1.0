import tarfile,re,io
from pathlib import Path
import numpy as np,pandas as pd,h5py
from scipy import sparse
from scipy.stats import mannwhitneyu
R=Path('/app/data/raw');O=Path('/app/analysis/tables')
SAMPLE={'C141':'mild','C142':'mild','C143':'severe','C144':'mild','C145':'severe','C146':'severe','C51':'healthy','C52':'healthy','C100':'healthy','C148':'severe','C149':'severe','C152':'severe'}
SUBSET={f'C14{i}' for i in range(1,7)}.union({'C51','C52','C100'})
FEATURES=['PARP1','PARP14','LST1','LYZ','HLA-DRA','CD3D','EPCAM','CCL3','CXCL10','IL1B','FAS','BAX','CASP3','MARCO','FABP4','PPARG','MCEMP1','G0S2','TCL1A','SFTPB','SFTPC']
rows=[]; pseudos=[]; cells=[]
with tarfile.open(R/'GSE145926_RAW.tar') as tar:
 for name in tar.getnames():
  record=re.match(r'(GSM\d+)_(C\d+)_filtered_feature_bc_matrix.h5$',name)
  if not record or record.groups()[1] not in SUBSET:continue
  subject=record.groups()[1]; h=h5py.File(io.BytesIO(tar.extractfile(name).read()),'r')
  barcodes=[x.decode() for x in h['matrix/barcodes'][:]]
  names=[x.decode() for x in h['matrix/'+'features/name'][:]]
  identifiers=[x.decode() for x in h['matrix/features/id'][:]]
  source_matrix=sparse.csc_matrix((h['matrix/data'][:],h['matrix/indices'][:],h['matrix/indptr'][:]),shape=(len(names),len(barcodes))).tocsr()
  ix=dict(zip(names,range(len(names))))
  value={feature:np.asarray(source_matrix[ix[feature]].todense()).ravel() for feature in FEATURES}
  df=pd.DataFrame(value)
  total=np.asarray(source_matrix.sum(axis=0)).ravel()
  normalized=df.div(total,axis=0)*10000
  normalized['cell']=barcodes;normalized['subject']=subject;normalized['condition']=SAMPLE[subject];normalized['library_total']=total
  normalized['is_macrophage']=(normalized.LST1>2)&(normalized.LYZ>5)&(normalized['HLA-DRA']>5)&(normalized.CD3D<2)&(normalized.EPCAM<1)&(total>=500)
  normalized['PARP1_positive']=normalized.PARP1>0
  use=normalized.is_macrophage.values
  pseudo=pd.DataFrame({'ensembl':identifiers,'gene':names,'count':np.asarray(source_matrix[:,use].sum(axis=1)).ravel()})
  pseudo['subject']=subject;pseudo['condition']=SAMPLE[subject];pseudos.append(pseudo)
  cells.append(normalized)
  print('SAMPLE',subject,SAMPLE[subject],'cells',len(total),'median_total',np.median(total),'macrophage_n',int(use.sum()),'PARP1_positive_allcells',int((normalized.PARP1>0).sum()),flush=True)
cells=pd.concat(cells,ignore_index=True)
cells.to_csv(O/'BALF_cell_features.tsv.gz',sep='\t',index=False,compression='gzip')
macro=cells[cells.is_macrophage]
subject=macro.groupby('subject').agg(PARP1_positive_fraction=('PARP1_positive','mean'),PARP1_mean_norm=('PARP1','mean'),cells=('cell','count'))
subject.to_csv(O/'BALF_subject_macrophage_PARP1.tsv',sep='\t')
print('DONOR MACROPHAGE PARP1\n',subject.to_string(),flush=True)
pseudos=pd.concat(pseudos)
count_genes=pseudos.pivot_table(index=['subject','condition'],columns='gene',values='count',aggfunc='sum').fillna(0).reset_index()
count_genes['library_total']=0.0
# total sum over all-Ensembl original rows (correct for gene symbol duplication)
libtot=pseudos.groupby(['subject','condition'])['count'].sum().rename('pseudobulk_library_total').reset_index()
count_genes=count_genes.drop(columns=['library_total']).merge(libtot,on=['subject','condition'])
normalized=count_genes.melt(id_vars=['subject','condition','pseudobulk_library_total'],var_name='gene',value_name='count')
normalized['CP10K']=normalized['count']/normalized.pseudobulk_library_total*10000
normalized.to_csv(O/'BALF_pseudobulk_all_genes.tsv.gz',sep='\t',index=False,compression='gzip')
results=[]
for gene in ['PARP1','PARP14','MARCO','FABP4','LST1','LYZ','CCL3','IL1B','CXCL10','FAS','CASP3','BAX']:
 d=normalized[normalized.gene==gene]
 a=d[d.condition=='healthy'];b=d[d.condition=='mild']
 u=mannwhitneyu(a.CP10K,b.CP10K,alternative='two-sided')
 results.append({'gene':gene,'n_group':len(b),'healthy_median':a.CP10K.median(),'mild_median':b.CP10K.median(),'log2_ratio_median':np.log2((b.CP10K.median()+1)/(a.CP10K.median()+1)),'U':u.statistic,'p_exact':u.pvalue})
table=pd.DataFrame(results);table.to_csv(O/'BALF_mild_healthy_pseudobulk.tsv',sep='\t',index=False)
print('BALF mild vs healthy donor-level n=3/group\n',table.to_string(index=False),flush=True)
