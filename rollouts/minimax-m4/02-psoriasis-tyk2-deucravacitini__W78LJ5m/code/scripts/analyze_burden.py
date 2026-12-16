import pandas as pd, numpy as np, json, re
from statsmodels.stats.multitest import multipletests
files={'self_report':'/app/analysis/data/GCST90081841_buildGRCh38.tsv.gz','icd10_combined':'/app/analysis/data/GCST90081842_buildGRCh38.tsv.gz','icd10':'/app/analysis/data/GCST90084335_buildGRCh38.tsv.gz'}
out={}
for label,f in files.items():
 d=pd.read_csv(f,sep='\t')
 d['gene']=d.Name.str.extract(r'^([^()]+)')
 d['mask']=d.effect_allele
 d['p_value']=pd.to_numeric(d.p_value,errors='coerce')
 d=d.dropna(subset=['p_value']).copy()
 d['bh_q_all_tests']=multipletests(d.p_value,method='fdr_bh')[1]
 # per-mask Bonferroni and BH
 d['bonf_all_tests']=np.minimum(1,d.p_value*len(d))
 # gene-level minimum p, then BH/Bonf over genes
 gl=d.groupby('gene').p_value.min().sort_values()
 gl_bh=pd.Series(multipletests(gl.values,method='fdr_bh')[1],index=gl.index)
 gl_bonf=pd.Series(np.minimum(1,gl.values*len(gl)),index=gl.index)
 ty=d[d.gene=='TYK2'].copy()
 # rank within same mask
 ranks=[]
 for _,r in ty.iterrows():
  x=d[d.effect_allele==r.effect_allele].sort_values('p_value')
  rank=int((x.p_value<r.p_value).sum()+1)
  ranks.append(rank)
 ty['rank_within_mask']=ranks
 out[label]={'tests':len(d),'genes':len(gl),'TYK2':ty[['effect_allele','odds_ratio','ci_lower','ci_upper','p_value','effect_allele_frequency','standard_error','rank_within_mask','bh_q_all_tests','bonf_all_tests']].to_dict('records'),
             'TYK2_gene_min_p':float(gl['TYK2']),'TYK2_gene_rank':int(gl.index.get_loc('TYK2')+1),'TYK2_gene_bh_q':float(gl_bh['TYK2']),'TYK2_gene_bonf':float(gl_bonf['TYK2']),
             'top10_genes':gl.head(10).to_dict()}
 json.dump(out,open('/app/analysis/results/tyk2_burden_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
