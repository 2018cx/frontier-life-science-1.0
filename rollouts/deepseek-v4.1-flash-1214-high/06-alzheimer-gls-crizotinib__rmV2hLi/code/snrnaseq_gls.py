import gzip, re, numpy as np, pandas as pd
from scipy import stats
DATA='/app/analysis/data'; OUT='/app/analysis/output'
genes=['GLS','GOT1','GOT2','SLC1A2','SLC1A3','GFAP','AQP4','VIM','OSMR','STAT3','SLC17A7','GRIN1','GRIN2A','GRIN2B','CAMK2A','MALAT1','RBFOX3','SYT1','MBP','MOG']
cov=pd.read_csv(f'{DATA}/GSE138852_covariates.csv.gz').rename(columns={'Unnamed: 0':'cell'})
# Stream gene-by-cell matrix: track every cell's total and selected gene counts.
selected={}
with gzip.open(f'{DATA}/GSE138852_counts.csv.gz','rt') as f:
    header=next(f).rstrip('\n').split(',')
    cells=[x.strip('"') for x in header[1:]]
    total=np.zeros(len(cells),dtype=np.float64)
    nrow=0
    for line in f:
        comma=line.find(',')
        if comma<0: continue
        gene=line[:comma].strip('"')
        vals=np.fromstring(line[comma+1:],sep=',',dtype=np.float64)
        if len(vals)!=len(cells): raise RuntimeError((gene,len(vals),len(cells)))
        total+=vals; nrow+=1
        if gene in genes: selected[gene]=vals.copy()
print('matrix genes/cells',nrow,len(cells),'selected',sorted(selected))
# Align covariate rows to exact matrix cell names
cov=cov.set_index('cell').loc[cells].reset_index()
cov['library_total']=total
cov['pool']=cov.cell.str.extract(r'_([^_]+_[^_]+)$')[0].str.upper()
cov['condition']=np.where(cov['oupSample.batchCond'].eq('AD'),'AD','control')
# Pseudobulk selected genes per pool x provided cell type; cells are sampling units aggregated before comparison.
rows=[]
for gene,vals in selected.items():
    cov['count']=vals
    z=cov.groupby(['pool','condition','oupSample.cellType'],as_index=False).agg(count=('count','sum'),nuclei=('count','size'),library=('library_total','sum'))
    z['gene']=gene; z['log2CPM']=np.log2((z['count']+0.5)/(z['library']+1)*1e6)
    rows.append(z)
pb=pd.concat(rows,ignore_index=True)
pb.to_csv(f'{OUT}/GSE138852_celltype_pseudobulk.tsv',sep='\t',index=False)

# Within-celltype localization from summed pseudobulk counts.
loc=[]
for gene in genes:
    q=pb[pb.gene.eq(gene)]
    for ct,g in q.groupby('oupSample.cellType'):
        loc.append({'gene':gene,'cellType':ct,'n_pools':len(g),'sum_counts':g['count'].sum(),'log2CPM':np.log2((g['count'].sum()+0.5)/(g['library'].sum()+1)*1e6)})
loc=pd.DataFrame(loc).sort_values(['gene','log2CPM'],ascending=[True,False])
loc.to_csv(f'{OUT}/GSE138852_gene_celltype_localization.tsv',sep='\t',index=False)

# AD vs control in each cell type: n=3 pools per condition; Welch t and exact two-sided difference-in-means permutation.
comp=[]
for (gene,ct),g in pb.groupby(['gene','oupSample.cellType']):
    a=g.loc[g['condition'].eq('AD'),'log2CPM'].values;c=g.loc[g['condition'].eq('control'),'log2CPM'].values
    if len(a)<2 or len(c)<2: continue
    diff=a.mean()-c.mean(); se=np.sqrt(a.var(ddof=1)/len(a)+c.var(ddof=1)/len(c)); t=diff/se; p_welch=2*stats.t.sf(abs(t),df=min(len(a),len(c))-1)
    # enumerate all 20 allocations 3 of 6
    from itertools import combinations
    x=np.r_[a,c]; obs=abs(diff); n=len(a); allv=np.array([abs(x[list(ii)].mean()-x[[j for j in range(len(x)) if j not in ii]].mean()) for ii in combinations(range(len(x)),n)])
    p_exact=np.mean(allv>=obs-1e-12)
    comp.append({'gene':gene,'cellType':ct,'AD_mean':a.mean(),'control_mean':c.mean(),'diff_ADminusControl':diff,'se':se,'p_welch_t':p_welch,'p_exact_perm':p_exact,'n_pools_each':len(a)})
comp=pd.DataFrame(comp)
comp.to_csv(f'{OUT}/GSE138852_AD_vs_control.tsv',sep='\t',index=False)
print('\nGLS localization')
print(loc[loc.gene.eq('GLS')].to_string(index=False))
print('\nGLS comparisons')
print(comp[comp.gene.eq('GLS')].sort_values('diff_ADminusControl').to_string(index=False))
print('\nAstro marker comparisons')
print(comp[(comp.cellType.eq('astro')) & comp.gene.isin(['GLS','GFAP','AQP4','OSMR','SLC1A2','SLC1A3'])].to_string(index=False))
print('\nMarker localization astro vs neuron')
print(loc[(loc.gene.isin(['GLS','SLC17A7','GRIN1','GFAP','AQP4'])) & loc.cellType.isin(['astro','neuron','oligo','mg'])].sort_values(['gene','log2CPM'],ascending=[True,False]).to_string(index=False))
