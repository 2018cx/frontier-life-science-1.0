import sys,glob,re,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/scripts')
from geo_matrix import read_series_matrix
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
meta,s,_=read_series_matrix('/app/data/raw/geo/GSE280802_series_matrix.txt.gz');s=s.set_index('geo_accession')
series={}
for f in glob.glob('/app/data/raw/geo/GSE280802/*.txt.gz'):
 gsm=re.search(r'(GSM\d+)_',f).group(1);series[gsm]=pd.read_csv(f,sep='\t',header=None,names=['gene','count']).set_index('gene')['count']
counts=pd.DataFrame(series).loc[:,s.index].T
counts=counts.loc[:,(counts>=10).sum(0)>=3]
s['cytokine']=s.char_treatment.isin(['cytokines','cytokine+1400W']).astype(int)
s['inhibitor']=s.char_treatment.isin(['1400W only','cytokine+1400W']).astype(int)
dds=DeseqDataSet(counts=counts,metadata=s[['cytokine','inhibitor']],design='~ cytokine + inhibitor + cytokine:inhibitor',quiet=True,n_cpus=2)
dds.deseq2();print(dds.varm['LFC'].columns)
st=DeseqStats(dds,contrast=np.array([0,0,1,1.0]),reduced='~ cytokine + inhibitor',quiet=True,n_cpus=2)
st.summary();r=st.results_df
print(r.sort_values('pvalue').head(20).to_string())
print('interaction padj<.05',(r.padj<.05).sum())
