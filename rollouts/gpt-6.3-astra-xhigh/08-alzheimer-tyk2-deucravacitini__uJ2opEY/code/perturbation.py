import gzip, re, tarfile, io
from scipy import stats
from common import *

def read_geo_samples(file):
 records=[]; sample=None
 for s in gzip.open(file,'rt',errors='replace'):
  if s.startswith('^SAMPLE = '):
   sample={'gsm':s.strip().split(' = ')[1]};records.append(sample)
  elif sample is not None and s.startswith('!Sample_'):
   k,v=s.strip().split(' = ',1)
   if k=='!Sample_characteristics_ch1':
    k,v=v.split(': ',1)
   sample[k]=v
 return pd.DataFrame(records)

# Learn type-I vs type-II response genes using only the archived monocyte perturbation.
meta=read_geo_samples(D/'geo/GSE190594_family.soft.gz').set_index('!Sample_description')
with gzip.open(D/'GPL10558.annot.gz','rt') as f:
 for line in f:
  if line.startswith('!platform_table_begin'):break
 annot=pd.read_csv(f,sep='\t',usecols=['ID','Gene symbol']).dropna()
arr=pd.read_csv(D/'geo/GSE190594_normalized_data_with_detectionpvalues.txt.gz',sep='\t',index_col=0,low_memory=False)
meta=meta.loc[arr.columns.intersection(meta.index)]
assert len(meta)==35 and meta.index.is_unique
x=arr[meta.index].apply(pd.to_numeric,errors='coerce')
x.index=x.index.map(annot.set_index('ID')['Gene symbol'])
x=x[x.index.notna() & ~x.index.astype(str).str.contains(r'[ /;]')]
x=x.groupby(level=0).median().T.join(meta[['donor','stimulation']]); means=x.groupby(['donor','stimulation']).mean().stack().unstack('stimulation')
alpha=(means['Interferon alpha']-means['Unstimulated']).unstack('donor'); gamma=(means['Interferon gamma']-means['Unstimulated']).unstack('donor'); rel=alpha-gamma
signatures={}
for key,treated,other in [('IFNa_derived',alpha,gamma),('IFNg_derived',gamma,alpha)]:
 contrast=treated-other
 ranks=contrast.median(axis=1)[(treated.min(axis=1)>0.25)&(contrast.min(axis=1)>0.25)].sort_values(ascending=False)
 genes=list(ranks.head(30).index);signatures[key]=genes
 print(key,len(ranks),'eligible; retained',len(genes),genes)
 print('  median target response by donor',treated.loc[genes].median().round(3).to_dict(), 'other',other.loc[genes].median().round(3).to_dict())
for key,t in [('IFN_I',alpha),('IFN_II',gamma)]:
 idx=t.index.intersection(PANELS[key]);print('manual calibration',key,len(idx),'alpha',alpha.loc[idx].median().round(3).to_dict(),'gamma',gamma.loc[idx].median().round(3).to_dict())
pd.DataFrame(signatures).to_csv(A/'empirical_signatures.csv',index=False)

anno=pd.read_csv(D/'GSE315250_fpkm.anno.txt.gz',sep='\t',usecols=['name','GeneName']).dropna().set_index('name').GeneName

def median_ratio_log(raw):
 x=raw.loc[(raw>0).all(axis=1)]
 size=x.div(np.exp(np.log(x).mean(axis=1)),axis=0).median(); print('size factors',size.round(3).to_dict())
 return np.log2(1+raw.div(size,axis=1))

def group_panel(log,pan):
 parts=log.reindex(pan).dropna(how='all');parts=parts.loc[parts.max(axis=1)>np.log2(3)]
 return parts.mean(axis=0),len(parts)

def comparison(a,b):
 a=np.array(a);b=np.array(b);m=stats.ttest_ind(a,b,equal_var=False); ci=m.confidence_interval()
 return dict(delta=a.mean()-b.mean(),lo=ci.low,hi=ci.high,p=m.pvalue)

counts=pd.read_csv(D/'GSE315250_total_count.txt.gz',sep='\t',index_col=0)
log=median_ratio_log(counts); log.index=log.index.map(anno); log=log[log.index.notna()];log.index=log.index.str.upper();log=log.groupby(level=0).median(); rows=[]
for key,pan in dict(PANELS,TYK2=['TYK2'],IFNB1=['IFNB1']).items():
 z,n=group_panel(log,pan)
 if not n:continue
 rows.append(dict(perturbation='BV2 cytoplasmic TDP43',target=key,n_genes=n,**comparison(z[z.index.str.startswith('NLS')],z[z.index.str.startswith('GFP')])))
 log.loc[log.index.intersection(pan)].to_csv(A/f'BV2_{key}_lognorm.csv')

with tarfile.open(D/'geo/GSE252010_RAW.tar') as f:
 raw=pd.read_csv(io.BytesIO(gzip.decompress(f.extractfile('GSM7991643_raw_data_matrix_inhibitors.txt.gz').read())),sep='\t',index_col=0)
 mapping=pd.read_excel(io.BytesIO(f.extractfile('GSM7991643_samples_barcodes.xlsx').read()),sheet_name='well_cells')
raw.columns=raw.columns.str.strip("'"); assert set(raw.columns)==set(mapping.Subject_ID)
log=median_ratio_log(raw);log.index=log.index.str.strip("'").str.upper(); log=log.groupby(level=0).median()
# Subject IDs are shown with the sample-barcode metadata. The inhibitor arm names
# must be verified against the uploaded workbook before assigning drug labels.
sample_map=mapping.set_index('Subject_ID')['Cell_barcode'].to_dict()
print('spleen subject IDs',mapping.Subject_ID.tolist())
meds={'T':'S_T vs S_B','R':'S_R vs S_B','F':'S_F vs S_B'}
for key,pan in dict(PANELS,TYK2=['TYK2']).items():
 z,n=group_panel(log,pan)
 if not n:continue
 print('splenocyte sample scores',key,z.round(3).to_dict())
 for prefix,drug in meds.items():
  dx=z[z.index.str.startswith(f'S_{prefix}')]; base=z[z.index.str.startswith('S_B')]
  rows.append(dict(perturbation=drug+' spleen',target=key,n_genes=n,**comparison(dx,base)))

for i,tissue in [('146102','AEC'),('146103','NPh')]:
 f=f'GSE{i}_Table_Normalized_counts_RN19132_{tissue}.txt.gz'
 raw=pd.read_csv(D/'geo'/f,sep='\t',index_col=0)
 meta=read_geo_samples(D/'geo'/f'GSE{i}_family.soft.gz')
 meta[['sample','treatment']]=meta['!Sample_title'].str.split(': ',n=1,expand=True)
 meta=meta.set_index('sample').loc[raw.columns]
 meta['KO']=meta.treatment.str.lower().str.contains(r'\bko\b')
 meta['dose']=meta.treatment.str.lower().str.replace(r'\s*rep\d.*$','',regex=True).str.replace(r'^(wt|tyk2\s+ko)\s*','',regex=True).str.strip().str.replace(r'\s+',' ',regex=True)
 raw.index=raw.index.map(anno);raw=raw[raw.index.notna()];raw.index=raw.index.str.upper(); log=np.log2(1+raw.groupby(level=0).median());
 sy=meta[['dose','KO']].copy();sy['target'],n=group_panel(log,PANELS['IFN_I']);
 for dose,sub in sy[sy.dose!='mock'].groupby('dose'):
  dat=pd.concat([sy[sy.dose=='mock'],sub]).copy();dat['stim']=dat.dose.ne('mock').astype(int); dat['ko']=dat.KO.astype(int)
  model=smf.ols('target ~ stim * ko',dat).fit()
  lo,hi=model.conf_int().loc['stim:ko']
  print(tissue,dose,'n genes',n,'mouse WT induction',round(model.params['stim'],3),'KO induction',round(model.params['stim']+model.params['stim:ko'],3), 'KO minus WT',round(model.params['stim:ko'],3),'95% CI',round(lo,3),round(hi,3))
  rows.append(dict(perturbation=f'{tissue} Tyk2 KO x {dose}',target='IFN_I',n_genes=n,delta=model.params['stim:ko'],lo=lo,hi=hi,p=model.pvalues['stim:ko']))
res=pd.DataFrame(rows);res.to_csv(A/'perturbation_results.csv',index=False);print(res.round(4).to_string(index=False))
