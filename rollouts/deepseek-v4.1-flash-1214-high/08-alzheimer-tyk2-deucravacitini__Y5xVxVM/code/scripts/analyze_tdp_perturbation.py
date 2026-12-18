import gzip,json,re
import numpy as np,pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats
# Load 9 unperturbed-baseline raw count libraries in deposited sample order.
p='/app/analysis/disease/GSE298758_rawcounts.txt.gz'
d=pd.read_csv(p,sep='\t',index_col=0)
raw=d.iloc[:,5:].copy() # 9 YY columns (first five are annotation)
raw.index=raw.index.str.split('.').str[0]
raw=raw.groupby(level=0).sum()
if raw.shape[1]!=9: raise RuntimeError(raw.shape)
raw.columns=['control_1','control_2','control_3','TDP43_1','TDP43_2','TDP43_3','double_1','double_2','double_3']
raw=raw[raw.sum(axis=1)>=10]
# Sample x gene input to PyDESeq2.
counts=raw.T
meta=pd.DataFrame({'condition':['control']*3+['TDP43']*3+['double']*3},index=counts.index)
dds=DeseqDataSet(counts=counts,metadata=meta,design='~condition',ref_level=['condition_control'],quiet=True)
dds.deseq2()
outs=[]
for contrast,label in [(['condition','TDP43','control'],'TDP43_vs_control'),(['condition','double','control'],'double_vs_control')]:
 ds=DeseqStats(dds,contrast=contrast,quiet=True,alpha=0.05); ds.summary(); z=ds.results_df.copy(); z.index.name='ensembl'; z['contrast']=label; outs.append(z.reset_index())
de=pd.concat(outs,ignore_index=True)
de.to_csv('/app/analysis/outputs/tdp_perturbation_deseq2.csv.gz',index=False,compression='gzip')
# Map Ensembl IDs to human symbols using the deposited-count order and MyGene query result.
q=json.load(open('/app/analysis/disease/ifn_gene_map_mygene.json'))
sym2ens={}
for x in q:
 s=x.get('symbol');
 if not s: continue
 e=x.get('ensembl',{})
 es=[e] if isinstance(e,dict) else e if isinstance(e,list) else []
 for y in es:
  gid=y.get('gene','')
  if gid.startswith('ENSG'): sym2ens.setdefault(s.upper(),set()).add(gid)
# Build ensembl -> symbol for target symbols; first result in MyGene ranking retained where ambiguous.
ens2sym={}
for s in dict.fromkeys(x.get('symbol') for x in q if x.get('symbol')):
 for gid in sym2ens.get(s.upper(),[]):
  ens2sym.setdefault(gid,s.upper())
# Target table.
targ=['TARDBP','DCPS','TYK2','JAK1','JAK2','JAK3','STAT1','STAT2','STAT3','STAT4','STAT5A','STAT5B','STAT6','IRF1','IRF3','IRF7','IRF9','IFIT1','IFIT2','IFIT3','ISG15','MX1','MX2','OAS1','OAS2','OAS3','IFI6','IFI44','IFI44L','IFITM1','IFITM2','IFITM3','DDX58','DHX58','DDX60','USP18','SAMD9','SAMD9L','PARP9','PARP14','B2M','TAP1','PSMB8','PSMB9','CXCL10','CCL5','IFNB1','IFNA1']
tg=[]
for s in targ:
 for gid in sorted(sym2ens.get(s,set())):
  z=de[de.ensembl.eq(gid)].copy()
  if len(z): z['symbol']=s; tg.append(z); break
target=pd.concat(tg,ignore_index=True)
target.to_csv('/app/analysis/outputs/tdp_perturbation_target_genes.csv',index=False)
print('SAMPLE TOTAL COUNTS')
print(raw.sum(axis=0).to_string())
print('\nTARGET GENES (TDP43 vs control; log2FC negative means lower)')
cols=['contrast','symbol','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']
print(target[target.contrast.eq('TDP43_vs_control')][cols].sort_values('pvalue').to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# Pre-ranked enrichment of selected Hallmark sets (positive ES = higher after knockdown).
setsel=['HALLMARK_INTERFERON_ALPHA_RESPONSE','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_TNFA_SIGNALING_VIA_NFKB','HALLMARK_IL6_JAK_STAT3_SIGNALING','HALLMARK_OXIDATIVE_PHOSPHORYLATION','HALLMARK_MYC_TARGETS_V1']
gmt={}
for line in open('/app/analysis/disease/h.all.v2024.1.Hs.symbols.gmt'):
 x=line.rstrip().split('\t'); gmt[x[0]]=set(x[2:])
iset=gmt['HALLMARK_INTERFERON_ALPHA_RESPONSE']
rng=np.random.default_rng(20261217)
# Map symbols in all selected sets to human Ensembl IDs with MyGene.
syms=sorted(set().union(*(gmt[x] for x in setsel)))
mapfile='/app/analysis/disease/selected_hallmark_ensembl_map.json'
import os,requests
if not os.path.exists(mapfile):
 rr=requests.post('https://mygene.info/v3/query',params={'fields':'symbol,ensembl.gene'},json={'q':syms,'scopes':'symbol','fields':'symbol,ensembl.gene'},timeout=60); rr.raise_for_status(); open(mapfile,'w').write(rr.text)
qq=json.load(open(mapfile)); h2e={}
for x in qq:
 sy=x.get('symbol','').upper()
 if sy in syms:
  e=x.get('ensembl',{}); es=[e] if isinstance(e,dict) else e if isinstance(e,list) else []
  for y in es:
   if y.get('gene','').startswith('ENSG'): h2e.setdefault(sy,set()).add(y['gene'])
ens2h={g:s for s,gs in h2e.items() for g in gs}
def es_from_positions(weights,positions,N):
 positions=np.sort(np.asarray(positions,dtype=int))
 if len(positions)==0 or len(positions)==N:return np.nan
 hit=np.cumsum(weights[positions]); hit=hit/hit[-1]
 miss=(positions+1-np.arange(1,len(positions)+1))/(N-len(positions))
 dev=hit-miss; j=np.argmax(np.abs(dev)); return dev[j], hit[j]
summary=[]
for contrast in ['TDP43_vs_control','double_vs_control']:
 z=de[de.contrast.eq(contrast)].copy(); z=z[z.stat.notna()].sort_values('stat',ascending=False)
 ids=z.ensembl.to_numpy(); weights=np.ones(len(z)); N=len(ids)
 for gs in setsel:
  gids={g for sy in gmt[gs] for g in h2e.get(sy,set())}; present=set(ids)&gids
  pos=np.flatnonzero(np.isin(ids,list(present))); obs,hitpeak=es_from_positions(weights,pos,N)
  null=np.array([abs(es_from_positions(weights,rng.choice(N,size=len(present),replace=False),N)[0]) for _ in range(2000)])
  p=(1+np.sum(null>=abs(obs)))/(len(null)+1)
  z['symbol']=z.ensembl.map(ens2h); zz=z[z.ensembl.isin(gids)]
  summary.append({'contrast':contrast,'set':gs,'n_ranked':N,'n_set_present':len(present),'ES_signed':obs,'ES_abs':abs(obs),'hit_peak':hitpeak,'gene_permutation_p_abs':p,'set_median_stat':zz.stat.median(),'all_median_stat':z.stat.median(),'set_up_padj_lt_0.05':int(((zz.padj<0.05)&(zz.log2FoldChange>0)).sum()),'set_down_padj_lt_0.05':int(((zz.padj<0.05)&(zz.log2FoldChange<0)).sum())})
summary=pd.DataFrame(summary); summary.to_csv('/app/analysis/outputs/tdp_perturbation_gsea.csv',index=False)
print('\nGSEA SELECTED HALLMARK SETS (signed ES; up/down counts describe set members)')
print(summary.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# top genes in set by pvalue for each contrast
for contrast in ['TDP43_vs_control','double_vs_control']:
 z=de[de.contrast.eq(contrast)].copy(); z['symbol']=z.ensembl.map(ens2h); z=z[z.symbol.isin(iset)].sort_values('pvalue')
 print('\nIFN SET GENES',contrast)
 print(z[['symbol','log2FoldChange','stat','pvalue','padj']].head(12).to_string(index=False,float_format=lambda x:f'{x:.4g}'))
