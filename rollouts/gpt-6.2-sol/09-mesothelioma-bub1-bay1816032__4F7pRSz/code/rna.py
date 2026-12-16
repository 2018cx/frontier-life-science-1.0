from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

raw=Path('/app/data/raw'); out=Path('/app/analysis/tables')
lines=['H2052','H2452','H28']
counts=pd.concat([pd.read_csv(raw/f'{line}_counts.txt.gz',sep='\t',skiprows=1,usecols=[0,6,7,8,9],index_col=0) for line in lines],axis=1)
counts.columns=[Path(s).stem for s in counts.columns]
meta=pd.DataFrame({'line':[s.split('_')[0] for s in counts], 'condition':['Renilla' if '_Ren_' in s else 'BUB1_KO' for s in counts]},index=counts.columns)
assert not counts.index.duplicated().any()
print("rows containing missing counts", int(counts.isna().any(axis=1).sum()),flush=True)
counts=counts.dropna()
print('samples',meta.assign(total=counts.sum()).to_string(),sep='\n',flush=True)
print('noninteger counts',int((counts%1!=0).sum().sum()),flush=True)
labels=pd.read_csv(raw/'gencode_attrs.tsv.gz',sep='\t',header=None,usecols=[0,1,2],names=['id','symbol','type']).drop_duplicates('id').set_index('id')
counts=counts.loc[(counts.ge(10).sum(axis=1)>=4)]
assert (counts%1==0).all().all()
counts=counts.astype(int).T
print('retained genes',counts.shape[1],flush=True)
model=DeseqDataSet(counts=counts,metadata=meta,design='~line+condition',refit_cooks=False,n_cpus=3)
model.deseq2()
stats=DeseqStats(model,contrast=['condition','BUB1_KO','Renilla'],n_cpus=3)
stats.summary()
results=stats.results_df.join(labels)
results.to_csv(out/'rna_blocked_deseq.csv')
normalized=pd.DataFrame(model.layers['normed_counts'],index=counts.index,columns=counts.columns)
logged=np.log2(normalized+0.5)
pers={line: logged.loc[(meta.line==line)&(meta.condition=='BUB1_KO')].mean()-logged.loc[(meta.line==line)&(meta.condition=='Renilla')].mean() for line in lines}
for gene in ['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','TTK','CDC20','MKI67','PCNA','TOP2A']:
    ids=results.index[(results.symbol==gene)&(results.type=='protein_coding')]
    print('RNA gene',gene,results.loc[ids,['baseMean','log2FoldChange','pvalue','padj']].round(5).values.tolist(),[x.loc[ids].round(3).tolist() for x in pers.values()])
print('FDR<.05 up/down',sum((results.padj<.05)&(results.log2FoldChange>0)),sum((results.padj<.05)&(results.log2FoldChange<0)))

def go_descendants(file):
    parents={}
    for term in file.read_text().split('\n[Term]\n')[1:]:
        rows=term.splitlines(); id=next(r.split()[1] for r in rows if r.startswith('id: GO:'))
        parent={r.split()[1] for r in rows if r.startswith('is_a: GO:')}
        parent.update(r.split()[2] for r in rows if r.startswith('relationship: part_of GO:'))
        parents[id]=parent
    def descendants(term):
        found={term}
        while True:
            expanded=found|{g for g,p in parents.items() if p&found}
            if found==expanded:return found
            found=expanded
    return descendants

select=go_descendants(raw/'go-basic.obo')
terms={k:select(v) for k,v in {'SAC':'GO:0007094','mitotic cell cycle':'GO:0000278','DNA replication':'GO:0006260'}.items()}
gaf=pd.read_csv(raw/'goa_human.gaf.gz',sep='\t',comment='!',header=None,usecols=[0,2,3,4,6],names=['db','symbol','relation','go','evidence'],low_memory=False)
gaf=gaf[(gaf.db=='UniProtKB')&(~gaf.relation.str.startswith('NOT'))]
universe=results.index[(results.type=='protein_coding')]
mask={name:results.loc[universe,'symbol'].isin(set(gaf.loc[gaf.go.isin(ids),'symbol'])-{'BUB1'}).to_numpy() for name,ids in terms.items()}
mask['mitotic cell cycle minus SAC']=mask['mitotic cell cycle']&~mask['SAC']
# Mean within-sample expression rank allows label permutation within a line and preserves gene correlations.
ranks=logged[universe].apply(lambda row:rankdata(row)/len(row),axis=1,result_type='expand').to_numpy()
perms=list(combinations(range(4),2))
assignments=np.array([np.isin(np.arange(4),p)*2-1 for p in perms])/2
scores={name:ranks[:,select_genes].mean(1) for name,select_genes in mask.items()}
scores['SAC minus other mitotic genes']=scores['SAC']-scores['mitotic cell cycle minus SAC']
for name,score in scores.items():
    select_genes=mask.get(name,mask['SAC'])
    choices=[assignments@score[(meta.line==line).to_numpy()] for line in lines]
    null=np.array(list(product(*choices))).mean(1)
    obs_line=[score[((meta.line==line)&(meta.condition=='BUB1_KO')).to_numpy()].mean()-score[((meta.line==line)&(meta.condition=='Renilla')).to_numpy()].mean() for line in lines]
    obs=np.mean(obs_line)
    genes=universe[select_genes]
    effects=[df.loc[genes].median() for df in pers.values()]
    print('RNA set',name,'n',len(genes),'KO-Control rank contrast by line',np.round(obs_line,4),'median log2 differences',np.round(effects,3),'permutation p',round(np.mean(np.abs(null)>=abs(obs)-1e-10),5),'genes down per line',[int(sum(df.loc[genes]<0)) for df in pers.values()],'common effect median',round(results.loc[genes,'log2FoldChange'].median(),3),flush=True)
