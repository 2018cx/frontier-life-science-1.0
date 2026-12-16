import pandas as pd, numpy as np, glob, os, itertools, json
supp=pd.read_csv('/app/analysis/crispr_supp.csv')
essential=set(supp.loc[supp.common_essential.eq(True),'symbol'])
nonessential=set(supp.loc[supp.common_essential.eq(False)&supp.core_fitness_pancan.eq(False),'symbol'])
meta={
'H1975':('NCI-H1975','mutant','L858R + T790M'),
'H1650':('NCI-H1650','mutant','E746_A750del (exon 19)'),
'PC14':('PC-14','mutant','E746_A750del (exon 19)'),
'A549':('A549','wild-type','no EGFR coding variant'),
'H1299':('NCI-H1299','wild-type','no EGFR coding variant'),
'H358':('NCI-H358','wild-type','no EGFR coding variant'),
'H1944':('NCI-H1944','wild-type','no EGFR coding variant'),
'H2405':('NCI-H2405','wild-type','no EGFR coding variant'),
'H23':('NCI-H23','wild-type','no EGFR coding variant'),
'HOP62':('HOP-62','wild-type','no EGFR coding variant'),
'H322M':('NCI-H322M','wild-type','no EGFR coding variant'),
}
records=[]; guides=[]
for path in sorted(glob.glob('/app/analysis/counts/*.tsv.gz')):
 base=os.path.basename(path).split('_c906')[0]
 if base not in meta: continue
 df=pd.read_csv(path,sep='\t')
 cols=[c for c in df.columns if c.startswith('CRISPR_')]
 assert len(cols)==2,(path,cols)
 # omit guides with no reads in either time point
 a,b=cols
 df=df[(df[a]>0)|(df[b]>0)].copy()
 # Group by target gene and median log ratio for the two possible directions.
 x=df.assign(score21=np.log2((df[b]+1)/(df[a]+1)),score12=np.log2((df[a]+1)/(df[b]+1)))
 g21=x.groupby('gene').score21.median(); g12=x.groupby('gene').score12.median()
 e21=g21.reindex(g21.index.intersection(essential)).median(); e12=g12.reindex(g12.index.intersection(essential)).median()
 if e21<e12: score=g21.copy(); final=b; initial=a; ess_control=e21
 else: score=g12.copy(); final=a; initial=b; ess_control=e12
 # Normalize to the median of genes annotated neither core-fitness nor common-essential.
 ref=score.reindex(score.index.intersection(nonessential)).median()
 score=score-ref
 assert 'EGFR' in score.index
 eg=float(score.loc['EGFR'])
 # rank among well-observed genes based on initial-column reads >=50
 initial_tot=x.groupby('gene')[initial].sum() if initial in x else (df.assign(**{'_init':df[initial]}).groupby('gene')['_init'].sum())
 use=score[initial_tot.reindex(score.index).fillna(0)>=50]
 rec=dict(screen=base,model=meta[base][0],genotype=meta[base][1],variant=meta[base][2],
          final_col=final,initial_col=initial,egfr_adjusted_log2fc=eg,
          essential_median=float(score.reindex(score.index.intersection(essential)).median()),
          reference_median_difference=float(ref),reference_median=float(score.reindex(score.index.intersection(nonessential)).median()),
          percentile_depleted=float((use<=eg).mean()),genes_assessed=int(len(use)),
          oriented_essential_signal=float(ess_control))
 records.append(rec)
 # per-guide effects, normalized by same reference
 raw=x.groupby('sgRNA').filter(lambda z: (z.gene=='EGFR').any())
 for _,r in x[x.gene=='EGFR'].iterrows():
  s=np.log2((r[final]+1)/(r[initial]+1))-ref
  guides.append(dict(screen=base,gene=r.gene,sgRNA=r.sgRNA,effect=s,final=int(r[final]),initial=int(r[initial])))
pd.DataFrame(records).to_csv('/app/analysis/dependency_screen_level.tsv',sep='\t',index=False)
pd.DataFrame(guides).to_csv('/app/analysis/dependency_egfr_guides.tsv',sep='\t',index=False)
# Aggregate replicate screens within cell line by mean
line=pd.DataFrame(records).groupby(['model','genotype','variant'],as_index=False).agg(
 screens=('screen','size'),egfr_adjusted_log2fc_mean=('egfr_adjusted_log2fc','mean'),
 egfr_adjusted_log2fc_median=('egfr_adjusted_log2fc','median'),
 essential_median=('essential_median','median'),percentile_depleted=('percentile_depleted','median'))
line['egfr_adjusted_log2fc']=line.egfr_adjusted_log2fc_median
line['depletion_ratio_vs_control']=2**(-line.egfr_adjusted_log2fc)
line.to_csv('/app/analysis/dependency_cellline_level.tsv',sep='\t',index=False)
# Exact permutation on mean difference WT - mutant. Strict LUAD set excludes large-cell H1299.
def perm_subset(subset,label):
 z=line[line.model.isin(subset)].copy()
 mut=np.where(z.genotype.eq('mutant'))[0]; nm=len(mut); vals=z.egfr_adjusted_log2fc.to_numpy()
 obs=vals[z.genotype.eq('wild-type')].mean()-vals[z.genotype.eq('mutant')].mean()
 ds=[]
 for ix in itertools.combinations(range(len(vals)),nm):
  mask=np.zeros(len(vals),dtype=bool);mask[list(ix)]=True
  ds.append(vals[~mask].mean()-vals[mask].mean())
 ds=np.array(ds)
 return dict(subset=label,n_mutant=int(nm),n_wildtype=int(len(vals)-nm),mean_mutant=float(vals[z.genotype.eq('mutant')].mean()),
             mean_wildtype=float(vals[z.genotype.eq('wild-type')].mean()),difference_wt_minus_mut=float(obs),
             fold_effect=float(2**obs),p_one_sided=float((ds>=obs-1e-12).mean()),p_two_sided=float((np.abs(ds)>=abs(obs)-1e-12).mean()),permutations=len(ds))
strict=['PC-14','NCI-H1975','NCI-H1650','A549','NCI-H358','NCI-H1944','NCI-H2405','NCI-H23','HOP-62','NCI-H322M']
expanded=strict+['NCI-H1299']
summ=[perm_subset(strict,'LUAD/bronchioloalveolar'),perm_subset(expanded,'all selected NSCLC (adds NCI-H1299 large-cell)')]
open('/app/analysis/dependency_statistics.json','w').write(json.dumps(summ,indent=2))
print(line.sort_values('egfr_adjusted_log2fc').to_string(index=False))
print(json.dumps(summ,indent=2))
