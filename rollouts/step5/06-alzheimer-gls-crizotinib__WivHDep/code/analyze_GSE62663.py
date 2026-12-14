from pathlib import Path
import glob,re,warnings
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
out=Path('analysis/results')
# platform annotation
adf=pd.read_csv('data/A-AGIL-28.adf.txt',sep='\t',skiprows=13,low_memory=False)
symbol_col='Composite Element Database Entry[locus]'
reporter_col='Reporter Name'
adf[symbol_col]=adf[symbol_col].astype(str).str.strip()
probe_symbol=dict(zip(adf[reporter_col],adf[symbol_col]))
# expression
series={}
for path in sorted(glob.glob('data/GSE62663/GSM*_sample_table.txt')):
    sample=Path(path).name.split('_')[0];frame=pd.read_csv(path,sep='\t');series[sample]=frame.set_index('Reporter Identifier')['VALUE']
matrix=pd.DataFrame(series).apply(pd.to_numeric,errors='coerce').dropna(how='any')
meta=pd.read_csv('data/GSE62663/E-GEOD-62663.sdrf.txt',sep='\t');meta['sample']=meta['Source Name'].str.split().str[0];meta=meta.set_index('sample').loc[matrix.columns]
condition_map={'in normal growth medium':'control','72 hrs of 400 nM Crizotinib treatment':'crizotinib','96 hrs of starvation':'starvation','72 hrs of 400 nM Crizotinib treatment and starvation':'crizotinib_starvation'}
meta['condition']=meta['Characteristics [growth condition]'].map(condition_map)
meta['crizotinib']=meta['condition'].isin(['crizotinib','crizotinib_starvation']).astype(int);meta['starvation']=meta['condition'].isin(['starvation','crizotinib_starvation']).astype(int)
meta.to_csv(out/'GSE62663_metadata.tsv',sep='\t');matrix.to_csv(out/'GSE62663_log2_ratio_probes.tsv',sep='\t')
# gene-level mean of annotated probes
mapped=matrix.copy();mapped['gene']=[probe_symbol.get(p) for p in mapped.index];mapped=mapped[mapped['gene'].notna() & (mapped['gene']!='') & (mapped['gene']!='nan')]
genes=mapped.groupby('gene').mean().apply(pd.to_numeric,errors='coerce')
# targeted results
rows=[]
for gene in ['GLS','MET','ROS1','GFAP','SLC1A3','GLUL']:
    if gene not in genes.index:continue
    probes=[p for p in matrix.index if probe_symbol.get(p)==gene]
    for probe in probes or [None]:
        values=matrix.loc[probe] if probe else genes.loc[gene]
        for contrast,treated,control in [('crizotinib-control','crizotinib','control'),('crizotinib_starvation-starvation','crizotinib_starvation','starvation')]:
            a=values[meta['condition']==treated];b=values[meta['condition']==control]
            rows.append(dict(gene=gene,probe=probe or 'gene_mean',contrast=contrast,log2fc=a.mean()-b.mean(),ci_low=stats.ttest_ind(a,b,equal_var=False).confidence_interval().low,ci_high=stats.ttest_ind(a,b,equal_var=False).confidence_interval().high,welch_p=stats.ttest_ind(a,b,equal_var=False).pvalue,mannwhitney_p=stats.mannwhitneyu(a,b).pvalue,n_treated=len(a),n_control=len(b)))
pd.DataFrame(rows).to_csv(out/'GSE62663_crizotinib_targeted_effects.tsv',sep='\t',index=False)
# all-gene crizotinib-control effect and condition model
allrows=[]
for gene in genes.index:
    values=genes.loc[gene]
    a=values[meta['condition']=='crizotinib'];b=values[meta['condition']=='control']
    allrows.append(dict(gene=gene,log2fc=a.mean()-b.mean(),welch_p=stats.ttest_ind(a,b,equal_var=False).pvalue))
drug=pd.DataFrame(allrows).set_index('gene');drug.to_csv(out/'GSE62663_crizotinib_gene_effects.tsv',sep='\t')
# signature reversal against saved AD signatures
astro=pd.read_csv(out/'GSE29652_quantile_log2_probes.tsv',sep='\t',index_col=0);sm=pd.read_csv(out/'GSE29652_metadata.tsv',sep='\t',index_col=0)
chip=__import__('sqlite3').connect('data/hgu133plus2.db/hgu133plus2.db/inst/extdata/hgu133plus2.sqlite');org=__import__('sqlite3').connect(glob.glob('data/org.Hs.eg.db/**/*.sqlite',recursive=True)[0]);pg=dict(chip.execute('select probe_id,gene_id from probes'));symbols={int(k):v for k,v in org.execute('select _id,symbol from gene_info')};ps={p:symbols.get(int(g)) if g else None for p,g in pg.items()}
astro['gene']=[ps.get(p) for p in astro.index];astro=astro.dropna(subset=['gene']);ag=astro.groupby('gene').mean();astro_sig=ag.loc[:,sm.index[sm['stage']==2]].mean(axis=1)-ag.loc[:,sm.index[sm['stage']==0]].mean(axis=1)
brain_sig=pd.read_csv(out/'GSE29378_all_gene_Braak_slopes.tsv',sep='\t').set_index('gene')['ad_slope']
rev=[];rng=np.random.default_rng(20261213)
for name,sig in [('GSE29652_astro_Braak',astro_sig),('GSE29378_Braak_adjusted',brain_sig)]:
    common=sig.index.intersection(drug.index).dropna();sv=sig.loc[common].to_numpy();dv=drug.loc[common,'log2fc'].to_numpy();score=-(dv[sv>0].mean()-dv[sv<0].mean());rho,p=stats.spearmanr(sv,dv);null=[]
    for _ in range(10000):
        perm=rng.permutation(sv);null.append(-(dv[perm>0].mean()-dv[perm<0].mean()))
    pp=(1+np.sum(np.abs(null)>=abs(score)))/(1+len(null));rev.append(dict(ad_signature=name,n_common=len(common),spearman_rho=rho,spearman_p=p,opposition_score=score,perm_p=pp,n_up=int((sv>0).sum()),n_down=int((sv<0).sum())))
pd.DataFrame(rev).to_csv(out/'GSE62663_crizotinib_AD_signature_reversal.tsv',sep='\t',index=False)
# probe agreement
gls_probes=[p for p in matrix.index if probe_symbol.get(p)=='GLS']
if len(gls_probes)>=2:
    pv=pd.DataFrame({p:matrix.loc[p] for p in gls_probes});pv['condition']=meta['condition'];pv.to_csv(out/'GSE62663_GLS_probe_values.tsv',sep='\t');print('GLS probes',gls_probes);print('GLS probe Spearman matrix');print(pv[gls_probes].corr(method='spearman').to_string())
print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(rev).to_string(index=False))
