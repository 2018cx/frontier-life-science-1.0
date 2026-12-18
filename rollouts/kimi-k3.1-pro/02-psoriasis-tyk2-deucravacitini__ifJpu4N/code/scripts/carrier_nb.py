from pathlib import Path
import pandas as pd,numpy as np,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
R=Path('/app/data/raw/geo');O=Path('/app/analysis/tables')
raw=pd.read_csv(R/'GSE216458_IL23R_rawcount_matrix.csv.gz',index_col=0)
m=pd.read_csv(O/'GSE216458_verified_design.csv',index_col=0)
normalized=pd.read_csv(R/'GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
for condition in ['IL23','IL1b_IL23','IL12','IL1b']:
 m=m[m.condition.isin([condition,'unstim']) & m.genotype.isin(['P1104A','WT','KO','R381Q'])].copy()
 # Estimate library median-ratio from all genes with positive geometric mean; baseline is an intercept linked within each pair.
 gm=np.exp(np.log((raw[m['sample']].replace(0,np.nan)).astype(float)).mean(axis=1))
 ref=raw[m['sample']].gt(0).sum(axis=1)>=18
 ratios=(raw.loc[ref,m['sample']]).div(gm[ref],axis=0).replace([np.inf],np.nan)
 sf=ratios.median(axis=0)
 m['log_sf']=np.log(sf[m['sample']].values)
 # one model per matched pair of exposures: log normalization offset + P1104A-donor group and stimulation; offsets unchanged between paired all donors
 m['condition']=m.condition.astype('category')
 m['genotype']=m.genotype.astype('category')
 fixed=sm.add_constant(pd.get_dummies(m[['condition','subject','genotype']],drop_first=True,dtype=float))
 # control genotype KO/R381Q only one/two subjects; subject intercept includes genotype so don't add group terms that alias that variation. Use group-specific contrasts at gene level estimated pairwise summated contrasts.
 # generic NB contrasts based full model ~subject + condition then healthy vs carrier interaction per genotype is possible only omit KO R381Q with carrier interaction elsewhere
 include=m.genotype.isin(['P1104A','WT']);m=m[include]
 fixed=sm.add_constant(pd.get_dummies(m[['condition','subject']],drop_first=True,dtype=float))
 stimulated=(m.condition==condition).values
 healthy_col='condition_'+condition
 assert healthy_col in fixed.columns
 # P1104A-specific stimulated effect observed rank: fit joint permitted subject FE + distinct IL23 effect for each subgroup.
 long=pd.DataFrame({'stimulated':stimulated.astype(float),'carrier_stimulated':(m.genotype.eq('P1104A')&stimulated).astype(float)},index=m['sample'])
 X=pd.concat([fixed,long[['stimulated','carrier_stimulated']]],axis=1)
 # remove duplicate fixed stimulation term when adding stimulation of healthy separately; interface baseline is interacted with all donors.
 X=X.drop(columns=healthy_col)
 print('\nCONDITION',condition,'N',len(m),'donors',m.subject.nunique(),'design cols',X.columns.to_list(),flush=True)
 output=[];failed=0
 genes=(raw[m['sample']].sum(axis=1)>=100)
 for gene in raw.index[genes]:
  y=raw.loc[gene,m['sample']].values
  # Negative binomial dispersion modest; full biological replicate model with 11 donors; robust small samples not formal discovery evidence.
  # offset sample library size from scaling fitted all genes, numerical nonconstant log(1) filtered by sf.
  try:
   fit=sm.GLM(y,X,offset=m['log_sf'].values,family=sm.families.NegativeBinomial(alpha=1e-2)).fit(maxiter=50)
   res=dict(Symbol=gene,healthy_stim_log2=fit.params['stimulated']/np.log(2),carrier_delta_log2=fit.params['carrier_stimulated']/np.log(2),P=fit.pvalues['carrier_stimulated'],coef=fit.params['carrier_stimulated'])
  except Exception as e:failed+=1;continue
  output.append(res)
 o=pd.DataFrame(output).sort_values('P');o['padj_BH']=multipletests(o.P,method='fdr_bh')[1];o.to_csv(O/f'GSE216458_{condition}_paired_glmbag.csv',index=False)
 print('fitted',len(o),'failed',failed,'FDR<.05',sum(o.padj_BH<.05),flush=True)
 for i,x in o.head(6).iterrows():print(x.to_dict(),flush=True)
 if 'SOCS3' in o.Symbol.values:print('SOCS3',o[o.Symbol=='SOCS3'].to_dict('records'),flush=True)
 # Rewrite model design/output to clear text for traceability
 (O/f'GSE216458_{condition}_glm_design.csv').write_text(X.join(m[['subject','condition','genotype']]).to_csv(index_label='sample'))
 (O/f'GSE216458_{condition}_library_size_factors.csv').write_text(sf.to_string())
