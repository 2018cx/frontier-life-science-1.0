import pandas as pd,numpy as np,json,csv,hashlib
from scipy import stats
from pathlib import Path
base=Path('/app/analysis');r=base/'depmap24q2'
m=pd.read_csv(r/'Model.csv',usecols=['ModelID','CellLineName','OncotreeLineage','LegacySubSubtype']).set_index('ModelID')
crm=pd.concat(pd.read_csv(r/'CRISPRGeneEffect.csv',usecols=['Unnamed: 0','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0')['PRMT5 (10419)']
rna=pd.concat(pd.read_csv(r/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=['Unnamed: 0','ESR1 (2099)','RB1 (5925)'],chunksize=100)).set_index('Unnamed: 0')
cn=pd.concat(pd.read_csv(r/'OmicsCNGene.csv',usecols=['Unnamed: 0','RB1 (5925)'],chunksize=100)).set_index('Unnamed: 0')['RB1 (5925)']
d=pd.DataFrame({'Effect':crm,'RB1cn':cn}).join(m).join(rna);d=d[d.OncotreeLineage=='Breast'];d['er_meta']=d.LegacySubSubtype.fillna('').str.startswith('ERpos');d['er_rna']=d['ESR1 (2099)']>1
if 'RB1 (5925)' in d.columns:print('CROSS_RNA_MIN',d.loc[d.RB1cn<.35,['CellLineName','RB1cn','RB1 (5925)']].to_string())
rows=[]
for strata,x in [('all',d[d.Effect.notna()]),('ER_meta',d[d.Effect.notna()&d.er_meta]),('ER_RNA',d[d.Effect.notna()&d.er_rna])]:
 for cut in [.25,.35,.50]:
  a=x[x.RB1cn<cut];b=x[x.RB1cn>=cut]
  z={'stratum':strata,'cutoff_relative_RB1_CN':cut,'n_total':len(x),'n_loss':len(a),'n_intact':len(b),'loss_names':a.CellLineName.tolist(),'mean_loss':a.Effect.mean(),'mean_intact':b.Effect.mean()}
  if len(a)>2:z['MW_p']=stats.mannwhitneyu(a.Effect,b.Effect).pvalue
  rows.append(z)
print('FROZEN',json.dumps(rows,indent=2));(base/'final_dependency_coverage.json').write_text(json.dumps(rows,indent=2))
full=pd.read_pickle(base/'breast_gene_effects.pkl');print('FULL',full.shape,flush=True)
for lab,ids in [('all',d[d.Effect.notna()].index),('ERmeta',d[d.Effect.notna()&d.er_meta].index)]:
 x=full[full.index.isin(ids)];median=x.median();print('RANK',lab,'n_lines',len(x),'n_genes',len(median),'median',median['PRMT5 (10419)'],'rank',median.rank()['PRMT5 (10419)'],'rank_dom',len(median)-median.rank()['PRMT5 (10419)']+1,flush=True)
print('PACKS',sorted((p.name,json.loads(json.loads(json.dumps(p.name)))) for p in []),flush=True)
qc=pd.read_csv(r/'AchillesScreenQCReport.csv');print(qc[qc.ModelID.isin(['ACH-000019','ACH-000147'])].to_csv(index=False),flush=True)
raw=pd.read_csv(base/'prmt5_raw_guide_counts.csv',index_col=0);raw=raw.loc[:,~raw.columns.duplicated()]
print('RAW_GUIDES',{'shape':raw.shape,'columns':raw.columns.tolist(),'mcftmatch':raw.index[raw.index.str.startswith(('MCF7','pDNA'))].tolist()},flush=True)
print(raw.loc[[x for x in raw.index if x.startswith(('MCF7','pDNA'))]].to_string(),flush=True)
