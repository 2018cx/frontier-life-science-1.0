import gzip,re,glob,os
import numpy as np,pandas as pd
# Parse sample titles from both GEO series matrices.
titles={}
for p in ['/app/analysis/data/GSE188469_matrix.txt.gz','/app/analysis/data/GSE188469_WT_matrix.txt.gz']:
 lines=gzip.open(p,'rt').read().splitlines(); acc=next(x for x in lines if x.startswith('!Sample_geo_accession')).split('\t')[1:]; tit=next(x for x in lines if x.startswith('!Sample_title')).split('\t')[1:]
 for a,t in zip(acc,tit):titles[a.strip('"')]=t.strip('"')
meta=[]
for gsm,t in titles.items():
 m=re.match(r'(.+) - (DMSO-treated|PLX4032-treated|untreated)(?: \((\d+) h\))? - rep',t)
 if not m:continue
 cell,treat,h=m.groups()
 if h!='24' or treat=='untreated':continue
 genotype='BRAF V600E' if cell.startswith('MaMel') else 'BRAF WT'
 meta.append({'gsm':gsm,'title':t,'cell':cell,'genotype':genotype,'treatment':'vemurafenib' if treat.startswith('PLX') else 'DMSO'})
print('selected 24h melanoma samples',len(meta));print(pd.DataFrame(meta).to_string(index=False))
# Locate raw count files and use reverse-strand STAR count (fourth column), verified with GAPDH.
raw={}
for m in meta:
 fs=glob.glob('/app/analysis/data/'+m['gsm']+'_*ReadsPerGene.out.tab.gz');assert len(fs)==1,(m,fs)
 d={}
 with gzip.open(fs[0],'rt') as f:
  for ln in f:
   z=ln.rstrip().split('\t')
   if not z[0].startswith('N_'):d[z[0].split('.')[0]]=np.array(list(map(int,z[1:4])))
 raw[m['gsm']]=d
ids=sorted(set.intersection(*(set(x) for x in raw.values())))
assert len(ids)>20000
# Confirm reverse-strand choice: total assigned transcripts and GAPDH.
for m in meta[:2]:
 x=raw[m['gsm']];print(m['gsm'],'assigned unstranded/forward/reverse',np.sum([v[0] for v in x.values()]),np.sum([v[1] for v in x.values()]),np.sum([v[2] for v in x.values()]),'GAPDH',x['ENSG00000111640'])
X=pd.DataFrame({m['gsm']:[raw[m['gsm']][g][2] for g in ids] for m in meta},index=ids)
# CPM-style expression filter; median-of-ratios normalization.
lib=X.sum(axis=0);cpm=1e6*X/lib
keep=(cpm>=1).sum(axis=1)>=2;X=X.loc[keep]
pos=X[(X>0).all(axis=1)];logg=np.log(pos).mean(axis=1);sf=np.exp((np.log(pos).div(logg,axis=0)).median(axis=0));norm=(X+0.5).div(sf,axis=1);log=np.log2(norm)
# Map Ensembl IDs to symbols from Sanger identifier table (stable ENSG identifiers).
gid=pd.read_csv('/app/analysis/data/gene_identifiers_latest.csv.gz');g2s=dict(zip(gid.ensembl_gene_id,gid.hgnc_symbol))
md=pd.DataFrame(meta).set_index('gsm')
# Compute within-cell treatment difference; average two matched cell-line contrasts by genotype.
res={}
for gen in ['BRAF V600E','BRAF WT']:
 use=md[md.genotype.eq(gen)]
 lines={}
 for cell in sorted(use.cell.unique()):
  dm=use[(use.cell==cell)&(use.treatment=='DMSO')].index;tr=use[(use.cell==cell)&(use.treatment=='vemurafenib')].index
  lines[cell]=log[tr].mean(axis=1)-log[dm].mean(axis=1)
 d=pd.DataFrame(lines);d['median_lfc']=d.median(axis=1);d['min_lfc']=d.min(axis=1);d['max_lfc']=d.max(axis=1);d['symbol']=[g2s.get(x,x) for x in d.index];res[gen]=d
 print(gen,'line-level effects computed',lines.keys())
# Report line-by-line effects for an ERK-output transcriptional panel selected before inspection.
panel=['DUSP4','DUSP6','SPRY2','SPRY4','ETV4','ETV5','FOSL1','PHLDA1','EPHA2','CCND1','MYC','ETV1']
rows=[]
for gen,d in res.items():
 s=d.set_index('symbol')
 for gene in panel:
  if gene in s.index:
   r=s.loc[gene];rows.append({'gene':gene,'genotype':gen,'min_lfc':r.min_lfc,'max_lfc':r.max_lfc,'median_lfc':r.median_lfc,**{k:r[k] for k in d.columns if k not in ['median_lfc','min_lfc','max_lfc','symbol']}})
p=pd.DataFrame(rows);print('\nERK-output panel line-level log2 drug effects:\n',p.to_string(index=False))
for gen in res:
 q=p[p.genotype==gen];print(gen,'panel n',len(q),'median',q.median_lfc.median(),'down in both cell lines',sum(q.max_lfc<0),'down >0.5 in both',sum(q.max_lfc< -0.5),'up in both',sum(q.min_lfc>0))
 print('ranked panel genes',q.sort_values('median_lfc').gene.tolist())
# Unbiased concordantly suppressed genes in both V600E lines.
d=res['BRAF V600E'];conc=d[(d.min_lfc<0)&(d.symbol.notna())].sort_values('median_lfc')
print('\nTop concordantly suppressed V600E genes (symbol, median log2FC, line range):')
for _,r in conc.head(25).iterrows():print(r.symbol,round(r.median_lfc,3),round(r.min_lfc,3),round(r.max_lfc,3))
# Compare panel overall across genotype without treating replicates as independent cell-line replicates.
