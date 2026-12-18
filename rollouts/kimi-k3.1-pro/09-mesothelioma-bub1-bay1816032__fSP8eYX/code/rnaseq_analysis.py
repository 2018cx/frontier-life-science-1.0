from pathlib import Path
import gzip,re
import numpy as np,pandas as pd
from scipy.stats import rankdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
raw=Path('/app/data/raw');out=Path('/app/analysis/tables');out.mkdir(exist_ok=True)
gene_names={}
with gzip.open(raw/'gencode.v39.basic.annotation.gtf.gz','rt') as f:
 for line in f:
  if line.startswith('#') or '\tgene\t' not in line:continue
  attr=line.split('\t')[8]
  en=re.search(r'gene_id "([^"]+)"',attr);gn=re.search(r'gene_name "([^"]+)"',attr);gt=re.search(r'gene_type "([^"]+)"',attr)
  if en and gn:gene_names[en.group(1).split('.')[0]]=(gn.group(1),gt.group(1))
print('GENCODE 39 gene IDs',len(gene_names),flush=True)
# Fixed biologically interpretable panel, specified before inspecting differential-expression outcomes.
sac=['BUB1','BUB1B','MAD1L1','MAD2L1','TTK','BUB3','CDC20','AURKA','AURKB','PLK1','CENPE','CENPF','NDC80','NUF2','SGO1','SGO2','MAD2L2','TTRO','TPX2','CENPA']
ccnb=['CCNB1','CCNB2','CCNA2','CDK1','CDKN1A','CDC25A','CDC25B','CDC25C']
mitosis=sac+['KIF11','KIF23','TOP2A','NCAPG','NCAPH','UBE2C','ASPM','DLGAP5','MKI67']
gsea_sets={'SAC_core':sac,'cyclin_checkpoint':ccnb,'mitotic_extended':mitosis}
rows=[];allres=[];scores=[]
for f in sorted(raw.glob('gse292620_H*_counts*.gz')):
 cell=f.name.split('_')[1]
 d=pd.read_csv(f,sep='\t',skiprows=1);d['ens']=d.Geneid.str.split('.').str[0]
 d['symbol']=d.ens.map(lambda x:gene_names.get(x,('',''))[0]);d['biotype']=d.ens.map(lambda x:gene_names.get(x,('',''))[1])
 c=d.groupby('ens',sort=False)[list(d.columns)[6:10]].sum();c.columns=['BUB1KO_1','BUB1KO_2','RenKO_1','RenKO_2']
 c=c[c.notna().all(axis=1)].astype(np.int64)
 print('\n',cell,'library counts',c.sum().to_dict(),'BUB1',c.loc['ENSG00000169679'].to_dict(),flush=True)
 metadata=pd.DataFrame({'condition':['BUB1KO','BUB1KO','RenKO','RenKO']},index=c.columns)
 dds=DeseqDataSet(counts=c.T,metadata=metadata,design='~condition',quiet=True)
 dds.deseq2();ds=DeseqStats(dds,contrast=['condition','BUB1KO','RenKO'],quiet=True);ds.summary()
 res=ds.results_df.copy();res['gene_id']=res.index;res['symbol']=res.index.map(lambda x:gene_names.get(x,('',''))[0]);res['biotype']=res.index.map(lambda x:gene_names.get(x,('',''))[1]);res['cell_line']=cell
 res.to_csv(out/f'rnaseq_{cell}_deseq2.csv',index=False)
 print(cell,'BUB1',res[res.symbol=='BUB1'][['baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']].to_dict('records'),flush=True)
 print(cell,'genes tested',res.pvalue.notna().sum(),'FDR<0.05',sum(res.padj<0.05),'down/up',sum((res.padj<0.05)&(res.log2FoldChange<0)),sum((res.padj<0.05)&(res.log2FoldChange>0)),flush=True)
 tested=res[(res.pvalue.notna())&(res.baseMean>=10)&(res.symbol!='')].copy()
 for setname,gs in gsea_sets.items():
  isin=tested.symbol.isin(gs).to_numpy();stats=tested.stat.to_numpy();obs=stats[isin].mean();bg=stats[~isin].mean()
  rng=np.random.default_rng(20261217);perm=np.array([stats[rng.permutation(len(stats))[:isin.sum()]].mean() for _ in range(10000)])
  pp=(1+np.sum(perm<=obs))/(1+len(perm));pn=(1+np.sum(perm>=obs))/(1+len(perm));p2=min(1,2*min(pp,pn))
  sub=tested[isin].copy();sub['cell_line']=cell;sub['set']=setname;allres.append(sub)
  scores.append({'cell_line':cell,'set':setname,'genes_in_set':len(gs),'genes_tested':int(isin.sum()),'mean_wald':obs,'median_wald':np.median(stats[isin]),'background_mean_wald':bg,'permutation_p_lower':pp,'permutation_p_upper':pn,'permutation_p_two_sided':p2})
  print(cell,setname,'N',int(isin.sum()),'mean Wald',obs,'background',bg,'p_lower',pp,flush=True)
print('saving merged SAC statistics and score tables',flush=True)
pd.concat(allres)[['cell_line','set','gene_id','symbol','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']].to_csv(out/'rnaseq_sac_genes.csv',index=False)
pd.DataFrame(scores).to_csv(out/'rnaseq_sac_permutation.csv',index=False)
r=pd.read_csv(out/'rnaseq_sac_permutation.csv');print(r.to_string(index=False),flush=True)
for cell in ['H2052','H2452','H28']:
 r=pd.read_csv(out/f'rnaseq_{cell}_deseq2.csv')
 q=r[r.symbol.isin(sac)]
 print('\n',cell,'SAC panel')
 print(q[['symbol','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']].to_string(index=False),flush=True)
