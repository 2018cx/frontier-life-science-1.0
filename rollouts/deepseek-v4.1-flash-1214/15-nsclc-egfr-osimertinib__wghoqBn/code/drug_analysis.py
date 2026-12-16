import pandas as pd, numpy as np,re,json
from scipy.stats import mannwhitneyu
M=pd.read_csv('/app/analysis/model_list.csv.gz')
D=pd.read_csv('/app/analysis/mutations_summary.csv.gz')
R=pd.read_csv('/app/analysis/gdsc_luad_responses.tsv',sep='\t',low_memory=False)
# Restrict to adenocarcinoma spectrum and models with a source mutation record.
M=M[M.cancer_type_detail.fillna('').str.contains('Lung Adenocarcinoma|Bronchiolo-Alveolar Lung Carcinoma',case=False,regex=True)].copy()
M['mutation_data']=M.mutation_data.astype(str).str.lower().eq('true')
mut={}
for mid,g in D[D.gene_symbol.eq('EGFR')].groupby('model_id'):
 vals=sorted(set(g.protein_mutation.dropna()))
 if vals: mut[mid]=';'.join(vals)
M['EGFR_protein_variant']=M.model_id.map(mut).fillna('')
def classify(s):
 if not s: return 'wild-type'
 vals=s.split(';')
 if any(('L858R' in x) for x in vals) or any(re.search(r'p\.(?:E746|L747)_',x) and 'del' in x for x in vals):
  if any(('T790M' in x) or ('C797S' in x) for x in vals): return 'acquired resistance co-mutation'
  return 'activating'
 return 'other EGFR variant'
M['EGFR_group']=M.EGFR_protein_variant.map(classify)
# Exclude models lacking genotype data from controls
M.loc[(M.EGFR_group=='wild-type')&(~M.mutation_data),'EGFR_group']='unclassified'
O=R[R.DRUG_ID.eq(1919)].merge(M[['model_id','model_name','cancer_type_detail','mutation_data','EGFR_protein_variant','EGFR_group']],left_on='SANGER_MODEL_ID',right_on='model_id',how='inner')
O=O[O.EGFR_group.isin(['activating','wild-type'])].copy()
O.to_csv('/app/analysis/osimertinib_genotyped_responses.tsv',sep='\t',index=False)
def stats(df,e='AUC'):
 m=df[df.EGFR_group.eq('activating')][e].dropna().to_numpy();w=df[df.EGFR_group.eq('wild-type')][e].dropna().to_numpy()
 obs=np.median(w)-np.median(m)
 # exact if combinations manageable, otherwise fixed-seed Monte Carlo
 import math
 comb=math.comb(len(m)+len(w),len(m))
 if comb<=1000000:
  import itertools
  a=np.r_[w,m]; ds=[]
  for ix in itertools.combinations(range(len(a)),len(m)):
   mask=np.zeros(len(a),bool);mask[list(ix)]=True;ds.append(np.median(a[~mask])-np.median(a[mask]))
  p=float(np.mean(np.array(ds)>=obs-1e-12));rtype='exact';nsim=comb
 else:
  rng=np.random.default_rng(20261216);ds=[]
  a=np.r_[w,m]
  for _ in range(100000):
   ix=rng.choice(len(a),len(m),replace=False);mask=np.zeros(len(a),bool);mask[ix]=True;ds.append(np.median(a[~mask])-np.median(a[mask]))
  p=float(np.mean(np.array(ds)>=obs-1e-12));rtype='Monte Carlo';nsim=100000
 # compare mutant lower using Mann-Whitney
 u,p_u=mannwhitneyu(m,w,alternative='less',method='asymptotic')
 # probability a random WT has a larger value than a random mutant
 prob_lower=float(u/(len(m)*len(w))); delta=2*prob_lower-1
 return dict(endpoint=e,n_mut=len(m),n_wt=len(w),median_mut=float(np.median(m)),q1_mut=float(np.quantile(m,.25)),q3_mut=float(np.quantile(m,.75)),
  median_wt=float(np.median(w)),q1_wt=float(np.quantile(w,.25)),q3_wt=float(np.quantile(w,.75)),mean_mut=float(np.mean(m)),mean_wt=float(np.mean(w)),
  median_diff_wt_minus_mut=float(obs),permutation_p_one_sided=p,permutation_type=rtype,permutations=nsim,mw_p_one_sided=float(p_u),prob_mutant_lower=prob_lower,cliffs_delta=delta)
res={'osimertinib_AUC':stats(O,'AUC'),'osimertinib_LN_IC50':stats(O,'LN_IC50')}
# Specificity control: apply the same genotype contrast to every GDSC2 drug in the extracted LUAD cohort.
rows=[]
for did,g in R.groupby('DRUG_ID'):
 z=g.merge(M[['model_id','EGFR_group']],left_on='SANGER_MODEL_ID',right_on='model_id',how='inner')
 z=z[z.EGFR_group.isin(['activating','wild-type']) & z.AUC.notna()]
 a=z[z.EGFR_group.eq('activating')].AUC.to_numpy();w=z[z.EGFR_group.eq('wild-type')].AUC.to_numpy()
 if len(a)<4 or len(w)<10:continue
 diff=float(np.median(w)-np.median(a)); scale=float(np.quantile(np.r_[a,w],.75)-np.quantile(np.r_[a,w],.25))
 if scale<=0:continue
 u,p=mannwhitneyu(a,w,alternative='less',method='asymptotic')
 rows.append(dict(DRUG_ID=int(did),DRUG_NAME=g.DRUG_NAME.iloc[0],n_mut=len(a),n_wt=len(w),median_diff=diff,normalized_diff=diff/scale,mw_p=float(p),cliffs_delta=float(2*u/(len(a)*len(w))-1)))
S=pd.DataFrame(rows).sort_values('normalized_diff',ascending=False).reset_index(drop=True)
S['rank']=np.arange(1,len(S)+1);S['percentile']=1-(S['rank']-1)/(len(S)-1)
S.to_csv('/app/analysis/drug_selectivity_rank.tsv',sep='\t',index=False)
o=S[S.DRUG_ID.eq(1919)].iloc[0].to_dict();res['specificity']={'drugs_tested':len(S),'osimertinib':o}
open('/app/analysis/drug_statistics.json','w').write(json.dumps(res,indent=2))
print(O[['model_name','cancer_type_detail','EGFR_protein_variant','EGFR_group','AUC','LN_IC50']].sort_values('AUC').to_string(index=False))
print(json.dumps(res,indent=2))
print('\nTop 10 drugs by normalized genotype contrast')
print(S.head(10)[['rank','DRUG_ID','DRUG_NAME','n_mut','n_wt','normalized_diff','cliffs_delta','mw_p']].to_string(index=False))
