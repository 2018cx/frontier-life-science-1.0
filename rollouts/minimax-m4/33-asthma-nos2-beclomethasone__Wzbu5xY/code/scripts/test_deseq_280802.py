import sys,glob,re,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/scripts')
from geo_matrix import read_series_matrix
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
meta,s,_=read_series_matrix('/app/data/raw/geo/GSE280802_series_matrix.txt.gz')
s=s.set_index('geo_accession')
files=glob.glob('/app/data/raw/geo/GSE280802/*.txt.gz')
series={}
for f in files:
 gsm=re.search(r'(GSM\d+)_',f).group(1)
 d=pd.read_csv(f,sep='\t',header=None,names=['gene','count']).set_index('gene')['count']
 series[gsm]=d
counts=pd.DataFrame(series)
counts=counts.loc[:,s.index].T
print(counts.shape,s[['char_treatment']].head())
s['condition']=s['char_treatment']
keep=(counts>=10).sum(axis=0)>=3
counts=counts.loc[:,keep]
gi=pd.read_csv('/app/data/raw/ncbi_Homo_sapiens.gene_info.gz',sep='\t',dtype=str)
ens=gi['dbXrefs'].str.extract(r'Ensembl:(ENSG\d+)')[0]
gene2sym=dict(zip(ens,gi['Symbol']))
dds=DeseqDataSet(counts=counts,metadata=s[['condition']],design='~ condition',quiet=True,n_cpus=2)
dds.deseq2()
print(dds.varm['LFC'].columns)
for a,b in [('cytokine+1400W','cytokines'),('1400W only','untreated'),('cytokines','untreated'),('cytokine+1400W','1400W only')]:
 st=DeseqStats(dds,contrast=['condition',a,b],quiet=True,n_cpus=2);st.summary();r=st.results_df
 print('\n',a,b,'DE padj<.05',(r.padj<.05).sum())
 r.insert(0,'symbol',[gene2sym.get(i) for i in r.index]);print(r[r.symbol.isin(['NOS1','NOS2','NOS3','CXCL9','SELE','CXCL10','STAT1','IRF1'])].to_string())
# interaction LRT
st=DeseqStats(dds,contrast=['condition','cytokine+1400W','cytokines'],reduced='~ 1',quiet=True,n_cpus=2)
