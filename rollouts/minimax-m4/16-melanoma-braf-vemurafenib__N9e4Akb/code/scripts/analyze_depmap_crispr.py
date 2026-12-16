import re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu,ttest_ind,fisher_exact,binomtest
from statsmodels.stats.proportion import proportion_confint
from statsmodels.stats.multitest import multipletests

base='/app/analysis/data/depmap24q4'
models=pd.read_csv(base+'/Model.csv',low_memory=False)
profiles=pd.read_csv(base+'/OmicsProfiles.csv')
maf=pd.read_csv(base+'/OmicsSomaticMutationsMAFProfile.maf',sep='\t',comment='#',low_memory=False)
maf=maf.merge(profiles[['ProfileID','ModelID','Datatype']],left_on='Tumor_Sample_Barcode',right_on='ProfileID',how='left')
dna=maf[maf.Datatype.isin(['wes','wgs'])].copy()
# One DNA profile can overlap another; collapse to model-level variant evidence.
dna=dna.drop_duplicates(['ModelID','Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2','Protein_Change'])

def model_has(mask):
    return set(dna.loc[mask,'ModelID'].dropna())

braf_e=model_has((dna.Hugo_Symbol=='BRAF') & (dna.Protein_Change=='p.V600E'))
braf_v600=model_has((dna.Hugo_Symbol=='BRAF') & dna.Protein_Change.fillna('').str.match(r'^p\.V600'))
braf_any=model_has((dna.Hugo_Symbol=='BRAF') & dna.Variant_Classification.isin(['Missense_Mutation','Nonsense_Mutation','Frame_Shift_Del','Frame_Shift_Ins','Splice_Site','In_Frame_Del','In_Frame_Ins']))
nras_hot=model_has((dna.Hugo_Symbol=='NRAS') & dna.Protein_Change.fillna('').str.match(r'^p\.(G12|G13|Q61)'))
kras_hot=model_has((dna.Hugo_Symbol=='KRAS') & dna.Protein_Change.fillna('').str.match(r'^p\.(G12|G13|Q61)'))
nf1_damage=model_has((dna.Hugo_Symbol=='NF1') & dna.Variant_Classification.isin(['Frame_Shift_Del','Frame_Shift_Ins','Nonsense_Mutation','Splice_Site','De_novo_Start_OutOfFrame','Start_Codon_Del']))

effects=pd.read_csv('/app/analysis/outputs/depmap24q4_selected_crispr_gene_effects.tsv',sep='\t',index_col=0)
effects.index.name='ModelID'
# Cutaneous melanoma: skin-lineage melanoma, including acral melanoma; sensitivity excludes acral.
skin=models[(models.OncotreeLineage=='Skin') & (models.OncotreePrimaryDisease=='Melanoma')].copy()
skin['BRAF_V600E']=skin.ModelID.isin(braf_e)
skin['BRAF_V600']=skin.ModelID.isin(braf_v600)
skin['BRAF_any_damage_or_missense']=skin.ModelID.isin(braf_any)
skin['NRAS_hotspot']=skin.ModelID.isin(nras_hot)
skin['KRAS_hotspot']=skin.ModelID.isin(kras_hot)
skin['NF1_damaging']=skin.ModelID.isin(nf1_damage)
skin['has_DNA_profile']=skin.ModelID.isin(set(dna.ModelID))
skin=skin.merge(effects.reset_index(),on='ModelID',how='left')
skin.to_csv('/app/analysis/outputs/depmap24q4_cutaneous_melanoma_crispr.tsv',sep='\t',index=False)

print('SKIN_MELANOMA models',len(skin),'with_DNA',int(skin.has_DNA_profile.sum()),'with_CRISPR',int(skin['BRAF (673)'].notna().sum()))
print('mutation counts',skin[['BRAF_V600E','BRAF_V600','BRAF_any_damage_or_missense','NRAS_hotspot','KRAS_hotspot','NF1_damaging']].sum().to_dict())
# Analysis cohort requires DNA mutation evidence and a CRISPR score.
x=skin[skin.has_DNA_profile & skin['BRAF (673)'].notna()].copy()
x['group']=np.where(x.BRAF_V600E,'BRAF_V600E','BRAF_V600_wildtype')
print('ANALYSIS_COHORT',len(x),x.group.value_counts().to_dict())

gene_test_rows=[]
def compare(gene,label):
    a=x.loc[x.group=='BRAF_V600E',gene].dropna(); b=x.loc[x.group=='BRAF_V600_wildtype',gene].dropna()
    u,p=mannwhitneyu(a,b,alternative='two-sided')
    t,pt=ttest_ind(a,b,equal_var=False)
    # Hedges' g
    pooled=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
    g=(a.mean()-b.mean())/pooled
    print(f'{label}: V600E n={len(a)} median={a.median():.4f} mean={a.mean():.4f}; WT n={len(b)} median={b.median():.4f} mean={b.mean():.4f}; delta_mean={a.mean()-b.mean():.4f}; Hedges_g={g:.4f}; MannWhitney_p={p:.6g}; Welch_p={pt:.6g}')
    gene_test_rows.append({'gene':label,'mannwhitney_p':p,'welch_p':pt,'hedges_g':g,'delta_mean':a.mean()-b.mean()})
    for cut in [-0.5,-1.0]:
        aa=int((a<cut).sum());bb=int((b<cut).sum())
        odds,pv=fisher_exact([[aa,len(a)-aa],[bb,len(b)-bb]])
        print(f'  threshold<{cut}: V600E {aa}/{len(a)} ({aa/len(a):.3f}), WT {bb}/{len(b)} ({bb/len(b):.3f}), odds={odds:.4g}, Fisher_p={pv:.6g}')
    return a,b
for gene,label in [('BRAF (673)','BRAF'),('MAP2K1 (5604)','MAP2K1'),('MAP2K2 (5605)','MAP2K2'),('MAPK1 (5594)','MAPK1'),('MAPK3 (5595)','MAPK3'),('NRAS (4893)','NRAS'),('KRAS (3845)','KRAS'),('RAF1 (5894)','RAF1'),('ARAF (369)','ARAF')]:
    compare(gene,label)
gene_tests=pd.DataFrame(gene_test_rows)
gene_tests['mannwhitney_padj_BH_9_genes']=multipletests(gene_tests.mannwhitney_p,method='fdr_bh')[1]
gene_tests.to_csv('/app/analysis/outputs/depmap24q4_gene_comparisons.tsv',sep='\t',index=False)
print('BH_ADJUSTED_9_PRESELECTED_GENES')
print(gene_tests[['gene','delta_mean','hedges_g','mannwhitney_p','mannwhitney_padj_BH_9_genes']].to_string(index=False))
# Sensitivity: exclude acral melanoma and exclude every BRAF-mutant model from the comparator.
for name,sub in [('exclude_acral',x[x.OncotreeSubtype!='Acral Melanoma']),
                 ('strict_BRAF_WT',x[~x.BRAF_any_damage_or_missense | x.BRAF_V600E])]:
    print('SENSITIVITY',name,'n',len(sub),sub.group.value_counts().to_dict())
    a=sub.loc[sub.group=='BRAF_V600E','BRAF (673)'];b=sub.loc[sub.group=='BRAF_V600_wildtype','BRAF (673)']
    u,p=mannwhitneyu(a,b);print(f'  BRAF V600E median={a.median():.4f} WT median={b.median():.4f} delta={a.median()-b.median():.4f} MW_p={p:.6g}')
# MAPK cascade score: prespecified mean of MAP2K1/MAP2K2/MAPK1/MAPK3 effects.
mapk=['MAP2K1 (5604)','MAP2K2 (5605)','MAPK1 (5594)','MAPK3 (5595)']
x['MAPK_cascade_mean_effect']=x[mapk].mean(axis=1)
compare('MAPK_cascade_mean_effect','MAPK_cascade_mean')
# Compare BRAF dependency among V600E, NRAS-hotspot and triple-negative groups.
x['driver_group']=np.select([x.BRAF_V600E,x.BRAF_V600 & ~x.BRAF_V600E,x.NRAS_hotspot,x.NF1_damaging],
                            ['BRAF_V600E','BRAF_V600_other','NRAS_hotspot','NF1_damaging'],default='other')
print('DRIVER_GROUP_BRAF_EFFECT')
print(x.groupby('driver_group')['BRAF (673)'].agg(['count','median','mean']).to_string())
# Pan-cancer specificity: BRAF V600E models outside skin melanoma versus skin-melanoma V600E.
all_eff=effects.reset_index().merge(models[['ModelID','OncotreeLineage','OncotreePrimaryDisease']],on='ModelID',how='left')
all_eff['BRAF_V600E']=all_eff.ModelID.isin(braf_e)
a=all_eff[(all_eff.BRAF_V600E)&(all_eff.OncotreeLineage=='Skin')&(all_eff.OncotreePrimaryDisease=='Melanoma')]['BRAF (673)']
b=all_eff[(all_eff.BRAF_V600E)&~((all_eff.OncotreeLineage=='Skin')&(all_eff.OncotreePrimaryDisease=='Melanoma'))]['BRAF (673)']
u,p=mannwhitneyu(a,b)
print(f'PAN_CANCER_V600E: skin_melanoma n={len(a)} median={a.median():.4f}; other_lineages n={len(b)} median={b.median():.4f}; MW_p={p:.6g}')
