import pandas as pd,numpy as np,json
from scipy import stats
# ERCC-normalized counts from independent batch; deposited column order maps to sample-title order.
d=pd.read_csv('/app/analysis/disease/GSE298758_normcounts.txt.gz',sep='\t',index_col=0)
d.index=d.index.str.split('.').str[0]; d=d.groupby(level=0).sum()
ctl=['YY82','YY83','YY84']; tdp=['YY100','YY101','YY102']
a=np.log2(d[ctl]+1); b=np.log2(d[tdp]+1)
rep=pd.DataFrame({'log2FC_0h':b.mean(axis=1)-a.mean(axis=1),'p':[stats.ttest_ind(b.iloc[i],a.iloc[i],equal_var=False).pvalue for i in range(len(d))]},index=d.index)
de=pd.read_csv('/app/analysis/outputs/tdp_perturbation_deseq2.csv.gz')
main=de[de.contrast.eq('TDP43_vs_control')].set_index('ensembl')
z=rep.join(main[['log2FoldChange','stat','padj']],how='inner')
print('INDEPENDENT 0h BATCH VS MAIN BASELINE')
print('n genes',len(z),'Pearson r(log2FC)',stats.pearsonr(z.log2FC_0h,z.log2FoldChange).statistic,'Spearman rho',stats.spearmanr(z.log2FC_0h,z.log2FoldChange).statistic)
# Target symbols from prior mapping.
q=json.load(open('/app/analysis/disease/ifn_gene_map_mygene.json'))
for sym in ['TARDBP','TYK2','JAK1','JAK2','STAT1','STAT2','STAT3','IRF1','IRF3','ISG15','IFIT1','IFIT3','USP18','B2M']:
 xs=[x for x in q if x.get('symbol')==sym]
 gid=None
 for x in xs:
  e=x.get('ensembl',{}); es=[e] if isinstance(e,dict) else e
  for y in es:
   if y.get('gene','').startswith('ENSG') and y['gene'] in z.index: gid=y['gene']; break
  if gid: break
 if gid: print(sym,'0h_log2FC',round(float(z.loc[gid,'log2FC_0h']),3),'0h_Welch_p',f"{z.loc[gid,'p']:.4g}",'main_log2FC',round(float(z.loc[gid,'log2FoldChange']),3),'main_padj',f"{z.loc[gid,'padj']:.4g}")

# Hallmark alpha-interferon set signal in the independent batch.
gmt={}
for line in open('/app/analysis/disease/h.all.v2024.1.Hs.symbols.gmt'):
 x=line.rstrip().split('\t'); gmt[x[0]]=set(x[2:])
qq=json.load(open('/app/analysis/disease/selected_hallmark_ensembl_map.json'))
iset=gmt['HALLMARK_INTERFERON_ALPHA_RESPONSE']; ids=set()
for x in qq:
 if x.get('symbol','').upper() in iset:
  e=x.get('ensembl',{}); es=[e] if isinstance(e,dict) else e
  ids.update(y['gene'] for y in es if y.get('gene','').startswith('ENSG'))
ids=ids&set(z.index)
print('IFN_ALPHA set n',len(ids),'median_0h_log2FC',float(z.loc[list(ids),'log2FC_0h'].median()),'all_median_0h_log2FC',float(z.log2FC_0h.median()))
