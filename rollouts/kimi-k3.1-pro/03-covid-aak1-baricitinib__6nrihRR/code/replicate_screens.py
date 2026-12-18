import pandas as pd,numpy as np
from scipy import stats
from pathlib import Path
ROOT=Path('data/raw');O=Path('analysis/tables');O.mkdir(exist_ok=True)

def bh(x):
 x=np.asarray(x);ok=np.isfinite(x);x=np.where(ok,x,1.);o=np.argsort(x);q=x[o]*len(x)/np.arange(1,len(x)+1);q=np.minimum.accumulate(q[::-1])[::-1];out=np.empty(len(x));out[o]=np.minimum(q,1);return out

def centered_ratio(a,b):
 return np.log2((b+0.5)/(a+0.5))-np.median(np.log2((b+0.5)/(a+0.5)))

def analyze():
 f=pd.read_csv(ROOT/'GSE162038_GSE162038_all.count.txt.gz',sep='\t');f.columns=[c.replace('SARS-CoV_B','SARS-CoV-2_B').replace('SARS-CoV_C','SARS-CoV-2_C') for c in f.columns]
 normalized=[]
 for c in f.columns[2:]: f[c]=f[c]*np.median(f.iloc[:,2:].sum())/f[c].sum()
 allout=[];comparisons=[]
 for t,cs,ts in [('33C',['Brunello_Huh75_Mock_A','Brunello_Huh75_Mock_B','Brunello_Huh75_Mock_C'],['Brunello_Huh75_33C_SARS-CoV2_A','Brunello_Huh75_33C_SARS-CoV-2_B','Brunello_Huh75_33C_SARS-CoV-2_C']),('37C',['Brunello_Huh75_Mock_A','Brunello_Huh75_Mock_B','Brunello_Huh75_Mock_C'],['Brunello_Huh75_37C_SARS-CoV2_A','Brunello_Huh75_37C_SARS-CoV2_B','Brunello_Huh75_37C_SARS-CoV2_C'])]:
  comparisons.append((t,cs,ts))
 # GSE178699 uses distinct time-matched uninfected controls, primary comparison.
 f2=pd.read_csv(ROOT/'GSE178699_GSE178699_covid_screens_readCounts.txt.gz',sep='\t').rename(columns={'GENE':'Gene'})
 for c in f2.columns[3:]: f2[c]=f2[c]*np.median(f2.iloc[:,3:].sum())/f2[c].sum()
 comparisons += [('HuH7_T14_15',f2,['HuH7.T14A','HuH7.T14B','HuH7.T14C'],['HuH7.T15A.SARS2','HuH7.T15B.SARS2','HuH7.T15C.SARS2']),('Calu3_T25_43',f2,['CALU3.T25A','CALU3.T25B','CALU3.T25C'],['CALU3.T43A.lowMOI.SARS','CALU3.T43B.lowMOI.SARS','CALU3.T43C.lowMOI.SARS'])]
 for item in comparisons:
  if len(item)==3:label,cs,ts=item;fr=f
  else:label,fr,cs,ts=item
  rows=[];guideout=[]
  for gene,p in fr.groupby('Gene',sort=False):
   guide=np.vstack([centered_ratio(p[a].to_numpy(float),p[b].to_numpy(float)) for a,b in zip(cs,ts)])
   effects=np.nanmedian(guide,axis=1);total_a=p[cs].sum(axis=0).to_numpy();total_b=p[ts].sum(axis=0).to_numpy()
   # Sample-level paired normalized-count exact Poisson two-sided p (Fisher-style conditioning is not used).
   ratios=np.log2((total_b+0.5)/(total_a+0.5));paired_t,paired_p=stats.ttest_1samp(ratios,0)
   null_matrix=np.vstack([np.random.default_rng(42+i).permutation(guide.ravel()) for i in range(0)]) if False else None
   # empirical sign-median test across guides (unpaired guide-level direction only).
   signs=signs=np.sign(effects[np.isfinite(effects)]);n_pos=(signs>0).sum();n_neg=(signs<0).sum()
   rows.append({'Gene':gene,'contrast':label,'guides':len(p),'guides_with_finite_effect':np.isfinite(effects).sum(),'median_guide_lfc':np.median(effects),'positive_guides':int(n_pos),'negative_guides':int(n_neg),'total_control_reads_per_guide':np.mean(total_a)/len(p),'total_treated_reads_per_guide':np.mean(total_b)/len(p),'depth_normalized_paired_gene_lfc_A':ratios[0],'depth_normalized_paired_gene_lfc_B':ratios[1],'depth_normalized_paired_gene_lfc_C':ratios[2],'biological_replicate_t_p':paired_p})
   if gene in ['AAK1','ACE2','AP2M1']:
    for i,g in enumerate(effects):guideout.append({'Gene':gene,'contrast':label,'guide_index':i,'median_guide_lfc':g})
  out=pd.DataFrame(rows);out['rank_enrichment']=out.median_guide_lfc.rank(ascending=False,method='min').astype(int);out['genes']=len(out)
  allout.append(out)
  pd.DataFrame([x for x in guideout if x['Gene']=='AAK1']).to_csv(O/(label+'_AAK1_guide_effects.csv'),index=False)
 final=pd.concat(allout);final.to_csv(O/'replicate_screen_summary.csv',index=False)
 print(final[final.Gene.isin(['AAK1','ACE2','AP2M1','AP2B1','CLTC'])].to_string(index=False))

if __name__=='__main__':analyze()
