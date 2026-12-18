import pandas as pd,numpy as np,pathlib
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
out=pathlib.Path('/app/analysis')
r=out/'depmap24q2'
meta=pd.read_csv(r/'Model.csv',usecols=['ModelID','CellLineName','OncotreeLineage','OncotreePrimaryDisease','LegacyMolecularSubtype','LegacySubSubtype','DepmapModelType']).set_index('ModelID')
breast=meta[meta.OncotreeLineage=='Breast'].index
cov=pd.read_csv(out/'breast_effects_covariates.csv').set_index('Unnamed: 0').join(meta)
# read correct RNA graph columns and selected copy number
cols=['Unnamed: 0','ESR1 (2099)','RB1 (5925)','FOXA1 (3169)','PGR (5241)','GATA3 (2625)','PRMT5 (10419)','ERBB2 (2064)','MYC (4609)']
rna=pd.concat(pd.read_csv(r/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in cols,chunksize=500)).set_index('Unnamed: 0');rna.columns=[x+'_rna' for x in rna.columns]
ccna=pd.concat(pd.read_csv(r/'OmicsCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed 0') if False else None
cn=pd.concat(pd.read_csv(r/'OmicsCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0');cn.columns=[x+'_cn' for x in cn.columns]
abs_cn=pd.concat(pd.read_csv(r/'OmicsAbsoluteCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)'],chunksize=100)).set_index('Unnamed: 0').rename(columns=lambda x:x+'_abs')
qc=pd.read_csv(r/'AchillesScreenQCReport.csv').set_index('ModelID')
qc=qc.add_prefix('qc_')
muts=pd.concat(pd.read_csv(r/'OmicsSomaticMutations.csv',usecols=['ModelID','HugoSymbol','MolecularConsequence','VariantType','ProteinChange','VariantInfo','VariantInfo','EntrezGeneID'],chunksize=1000),ignore_index=True)
muts=muts[muts.ModelID.isin(breast)]
rb=muts[muts.HugoSymbol.str.strip().eq('RB1')].copy();rb['MolecularConsequence']=rb.MolecularConsequence.fillna('')
rb['truncating']=rb.MolecularConsequence.str.contains('nonsense|frameshift|splice_[ad]',regex=True)
rb.to_csv(out/'rb1_breast_variants_selected.csv',index=False)
d=meta.join(rna).join(cn).join(abs_cn).join(qc).join(cov.drop(columns=meta.columns,errors='ignore'))
d=d[d.OncotreeLineage=='Breast'].copy()
d['er_meta']=d.LegacySubSubtype.fillna('').str.startswith('ERpos')
d['er_rna']=d['ESR1 (2099)_rna']>2
d['er_loose']=d['ESR1 (2099)_rna']>1
# restrict primary to the clinical ER annotation with 1 nM ER RNA; supplementary includes full RNA-only call
# 'loss' refers to protein absence, not a dominant-negative genotype; include heterozygous non-null as intact here
# Use no more specific assumptions about copy numbers than measured relative dosage.
d['rb_deletion_025']=d['RB1 (5925)_cn']<0.25
d['rb_deletion_035']=d['RB1 (5925)_cn']<0.35
d['rb_homodelg']=d['RB1 (5925)_abs']<1.5
d['rb_trunc']=False
for idx in rb[rb.truncating].ModelID.unique():
 if idx in d.index:d.loc[idx,'rb_trunc']=True
d['rnk']=d['PRMT5 (10419)'].rank(pct=True)
cols=['CellLineName','LegacySubSubtype','er_meta','er_rna','PRMT5 (10419)','RB1 (5925)_cn','RB1 (5925)_abs','rb_trunc','rb_deletion_025','rb_deletion_035','ESR1 (2099)_rna','ESR1 (2099)_rna','qc_PassesQC','qc_nIncludedSequences']
print('BREAST_EFF_ALL',len(d[d['PRMT5 (10419)'].notna()]))
print(d[d['PRMT5 (10419)'].notna()][cols].to_string())
print('RB1_BREAST_MUTATIONS');print(rb.to_string(index=False))

def stats_test(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float)
 x=x[np.isfinite(x)];y=y[np.isfinite(y)]
 if len(x)<3 or len(y)<3:return {'n1':len(x),'n0':len(y),'median1':np.median(x) if len(x) else np.nan,'median0':np.median(y) if len(y) else np.nan}
 d1=stats.mannwhitneyu(x,y,alternative='two-sided',method='auto')
 d2=stats.ttest_ind(x,y,equal_var=False)
 return {'n1':len(x),'n0':len(y),'median1':np.median(x),'median0':np.median(y),'mean1':np.mean(x),'mean0':np.mean(y),'mean_diff':np.mean(x)-np.mean(y),'cliffs_delta':2*stats.mannwhitneyu(x,y,alternative='two-sided').statistic/(len(x)*len(y))-1,'mw_p':d1.pvalue,'t_p':d2.pvalue}
rows=[]
for label,g in [('all_breast',d),('er_meta',d[d.er_meta]),('er_rna2',d[d.er_rna]),('er_rna1',d[d.er_loose]),('er_meta_or_rna1',d[d.er_meta|d.er_loose]),('non_er',d[~d.er_meta])]:
 for rbtest in ['rb_deletion_025','rb_deletion_035','rb_homodelg','rb_trunc']:
  a=g[g[rbtest]].copy();b=g[~g[rbtest]].copy()
  res={'stratum':label,'rb_definition':rbtest,'test_group':'RBneg'}
  res.update(stats_test(a['PRMT5 (10419)'],b['PRMT5 (10419)']));rows.append(res)
res=pd.DataFrame(rows);res['mw_bh']=multipletests(res.mw_p.fillna(1),method='fdr_bh')[1]
res.to_csv(out/'breast_rb_group_tests.csv',index=False)
print('GROUP_RESULTS');print(res.to_string(index=False))
# rank within each breast stratum among all tested genes; lower/more depletion better
all_eff=pd.read_pickle(out/'breast_gene_effects.pkl');all_eff.index=all_eff.index.astype(str)
for label,ids in [('er_meta',d[d.er_meta&d['PRMT5 (10419)'].notna()].index),('er_rna1',d[d.er_loose&d['PRMT5 (10419)'].notna()].index),('all_breast',d[d['PRMT5 (10419)'].notna()].index)]:
 for rbtest in ['rb_deletion_025','rb_deletion_035','rb_homodelg','rb_trunc','none']:
  ids1=ids.intersection(d[d[rbtest]].index) if rbtest!='none' else ids
  xx=all_eff.loc[ids.intersection(all_eff.index)]
  if len(xx)<4:continue
  med=xx.median();rr=med.rank(method='average',ascending=True)
  print('RANK',label,rbtest,'n_lines',len(xx),'n_deficient',len(ids1),'prmt5_median',med['PRMT5 (10419)'],'gene_rank_lowest_depletion',int(rr['PRMT5 (10419)']),'N_genes',len(med),'percentile',rr['PRMT5 (10419)']/len(med))
# compact primary OLS and matched non-genic WEE1 vs PRMT5 ranking
for label,g in [('er_meta',d[d.er_meta&d['PRMT5 (10419)'].notna()]),('er_rna1',d[d.er_loose&d['PRMT5 (10419)'].notna()])]:
 if len(g)<10:continue
 formula='Q("PRMT5 (10419)") ~ rb_deletion_025 + Q("RB1 (5925)_rna") + Q("PRMT5 (10419)_cn")'
 try: fit=smf.ols(formula,data=g).fit(cov_type='HC3');print('OLS',label,'N',len(g));print(fit.summary())
 except: pass
# positive control direction: deletion of RB1 itself should show less RB1 RNA when low CN
for rbtest in ['rb_deletion_025','rb_deletion_035']:
 print('RB_CN_RNA_ASSOCIATION',rbtest,stats_test(d[d[rbtest]]['RB1 (5925)_rna'],d[~d[rbtest]]['RB1 (5925)_rna']))
d.to_csv(out/'breast_model_table.csv')
