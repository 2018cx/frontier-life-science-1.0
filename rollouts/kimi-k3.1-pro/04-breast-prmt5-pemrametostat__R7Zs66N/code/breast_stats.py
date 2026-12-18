import pandas as pd,numpy as np,pathlib
from scipy import stats
from statsmodels.stats.multitest import multipletests
out=pathlib.Path('/app/analysis');root=out/'depmap24q2'
meta=pd.read_csv(root/'Model.csv',usecols=['ModelID','CellLineName','OncotreeLineage','OncotreePrimaryDisease','LegacyMolecularSubtype','LegacySubSubtype','DepmapModelType']).set_index('ModelID')
breast=meta[meta.OncotreeLineage=='Breast'].index.tolist()
cols=['Unnamed: 0','ESR1 (2099)','RB1 (5925)','FOXA1 (3169)','PGR (5241)','GATA3 (2625)','PRMT5 (10419)','ERBB2 (2064)','MYC (4609)']
rna=pd.concat(pd.read_csv(root/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in cols,chunksize=500)).set_index('Unnamed: 0');rna.columns=[x+'_rna' for x in rna.columns]
cn=pd.concat(pd.read_csv(root/'OmicsCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)','PRMT5 (10419)'],chunksize=100)).set_index('Unnamed: 0');cn.columns=[x+'_cn' for x in cn.columns]
acn=pd.concat(pd.read_csv(root/'OmicsAbsoluteCNGene.csv',usecols=lambda c:c in ['Unnamed: 0','RB1 (5925)'],chunksize=100)).set_index('Unnamed: 0');acn.columns=[x+'_abs' for x in acn.columns]
muts=pd.concat(pd.read_csv(root/'OmicsSomaticMutations.csv',usecols=['ModelID','HugoSymbol','MolecularConsequence','ProteinChange','LikelyLoF','VariantInfo'],chunksize=500),ignore_index=True);muts=muts[muts.ModelID.isin(breast)]
rb=muts[muts.HugoSymbol.str.strip().eq('RB1')].copy();rb['MolecularConsequence']=rb.MolecularConsequence.fillna('');rb['truncating']=rb.MolecularConsequence.str.contains('nonsense|frameshift|splice_[ad]',regex=True)
rb.to_csv(out/'rb1_breast_variants_selected.csv',index=False)
ef=pd.read_csv(out/'breast_effects_covariates.csv',index_col=0);assert list(ef.columns)==['ESR1 (2099)','PRMT5 (10419)','RB1 (5925)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)','MYC (4609)','CCND1 (595)']
d=meta.join(rna).join(cn).join(acn).join(ef)
d=d[d.OncotreeLineage=='Breast'].copy()
d['er_meta']=d.LegacySubSubtype.fillna('').str.startswith('ERpos');d['er_rna']=d['ESR1 (2099)_rna']>2;d['er_loose']=d['ESR1 (2099)_rna']>1
d['rb_deletion_025']=d['RB1 (5925)_cn']<.25;d['rb_deletion_035']=d['RB1 (5925)_cn']<.35;d['rb_homodelg']=d['RB1 (5925)_abs']<1.5;d['rb_trunc']=d.index.isin(set(rb[rb.truncating].ModelID))
cols=['CellLineName','LegacySubSubtype','er_meta','er_rna','PRMT5 (10419)','RB1 (5925)_cn','RB1 (5925)_abs','rb_trunc','rb_deletion_025','rb_deletion_035','rb_homodelg','ESR1 (2099)_rna','RB1 (5925)_rna']
print('BREAST_LINES');print(d[d['PRMT5 (10419)'].notna()][cols].to_string())
def summarize(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float);x=x[np.isfinite(x)];y=y[np.isfinite(y)]
 if len(x)<3 or len(y)<3:return {'n1':len(x),'n0':len(y),'data':float(np.nan)}
 out={'n1':len(x),'n0':len(y),'median1':np.median(x),'median0':np.median(y),'mean1':np.mean(x),'mean0':np.mean(y),'mean_diff':np.mean(x)-np.mean(y)}
 if len(x) and len(y):
  out['mw_p']=stats.mannwhitneyu(x,y,alternative='two-sided',method='auto').pvalue;out['t_p']=stats.ttest_ind(x,y,equal_var=False).pvalue
 return out
rows=[]
for lab,g in [('all_breast',d),('er_meta',d[d.er_meta]),('er_rna2',d[d.er_rna]),('er_rna1',d[d.er_loose]),('er_meta_or_rna1',d[d.er_meta|d.er_loose]),('non_er',d[~d.er_meta])]:
 for rbdef in ['rb_deletion_025','rb_deletion_035','rb_homodelg','rb_trunc']:
  stat=summarize(g[g[rbdef]]['PRMT5 (10419)'],g[~g[rbdef]]['PRMT5 (10419)']);rows.append({'stratum':lab,'rb_definition':rbdef,**stat})
r=pd.DataFrame(rows);r['mw_bh']=multipletests(r.mw_p.fillna(1),method='fdr_bh')[1];r.to_csv(out/'breast_rb_group_tests.csv',index=False);print('BREAST_MODEL_RESULTS');print(r.to_string(index=False))
full=pd.read_pickle(out/'breast_gene_effects.pkl');print('rank input shape',full.shape)
for lab,g in [('all_breast',d),('er_meta',d[d.er_meta]),('er_rna1',d[d.er_loose]),('er_meta_or_rna1',d[d.er_meta|d.er_loose])]:
 ids=g[g['PRMT5 (10419)'].notna()].index;xx=full.loc[full.index.intersection(ids)];med=xx.median();rr=med.rank()
 print('GENE_RANK',lab,'N_LINES',len(xx),'N_GENES',len(med),'PRMT5',med['PRMT5 (10419)'],'DEPLETION_RANK',rr['PRMT5 (10419)'],'FEWER_RANKED',len(med)-rr['PRMT5 (10419)']+1)
small=out/'small_comprehensive_targets.csv'
chosen=['PRMT5 (10419)','WEE1 (7465)','PRMT1 (3276)','PRMT6 (55170)']
for gene in chosen:
 gids=meta[meta.OncotreeLineage=='Breast'].index;print('COMP',gene,'BREASTMEAN',full.loc[full.index.intersection(gids),gene].mean())
print('CN_RNA_CONTROLS')
for ck in ['rb_deletion_025','rb_deletion_035']:
 print(ck,summarize(d[d[ck]]['RB1 (5925)_rna'],d[~d[ck]]['RB1 (5925)_rna']))
d.to_csv(out/'breast_model_table.csv')
