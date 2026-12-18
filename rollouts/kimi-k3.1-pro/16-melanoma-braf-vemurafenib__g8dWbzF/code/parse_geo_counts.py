from pathlib import Path
import tarfile,re,json
import pandas as pd
import gzip,io

soft=Path('/app/data/GSE188469_full.soft').read_text().splitlines()
records=[]
current=None
fields={}
for line in soft:
 if line.startswith('^SAMPLE'):
  if current:records.append(current)
  current={'gsm':line.split(' = ')[1]}
 elif current is not None and line.startswith('!Sample_title'):
  current['title']=line.split(' = ',1)[1]
 elif current is not None and line.startswith('!Sample_characteristics_ch1 = '):
  value=line.split(' = ',1)[1]
  key,value=value.split(': ',1)
  current[key]=value
 elif current is not None and line.startswith('!Sample_supplementary_file_1'):
  current['file']=line.rsplit('/',1)[1]
if current:records.append(current)
meta=pd.DataFrame(records)
print('Sample metadata',len(meta))
print(meta[['gsm','title','file']].to_string(index=False))
meta.to_csv('/app/analysis/gse188469_sample_metadata.csv',index=False)
out=[]
with tarfile.open('/app/data/GSE188469_RAW.tar') as tar:
 for i,member in enumerate(tar.getmembers()):
  prefix=member.name.split('_',1)[0]
  row=meta[meta.gsm.eq(prefix)]
  assert len(row)==1,(prefix,len(row))
  with tar.extractfile(member) as f:
   raw=f.read(); f=io.BytesIO(gzip.decompress(raw)) if raw[:2]==b'\x1f\x8b' else io.BytesIO(raw)
   x=pd.read_csv(f,sep='\t',names=['gene_id','unstranded','forward_strand','reverse_strand'],dtype={'gene_id':str})
  title=row.iloc[0]['title']
  line_name=title.split(' - ',1)[0]
  if line_name.startswith('HDF'):continue
  is_drug='PLX4032' in title
  hour=int(re.search(r'\((\d+) h\)',title).group(1))
  replicate=title.rsplit(' ',1)[1]
  new=x[x.gene_id.str.startswith('ENSG')]
  assert len(new)>10000
  count=new.set_index('gene_id').iloc[:,0]
  out.append(pd.DataFrame({'gsm':prefix,'line':line_name,'genotype':'V600E' if 'V600E-positive' in row.iloc[0]['genotype'] else 'WT','hour':hour,'treatment':'drug' if is_drug else 'DMSO','replicate':replicate,'gene_id':new.gene_id,'count':count.values}))
counts=pd.concat(out)
print('Output sample summary')
print(counts.groupby(['line','genotype','hour','treatment']).agg(n_samples=('gsm','nunique'),n_genes=('gene_id','nunique'),library=('count','sum')).to_string())
counts.to_csv('/app/analysis/gse188469_counts_long.csv',index=False)
wide=counts.pivot_table(index='gene_id',columns='gsm',values='count',aggfunc='sum')
wide.to_csv('/app/analysis/gse188469_counts_matrix.csv')
print('wide',wide.shape)
