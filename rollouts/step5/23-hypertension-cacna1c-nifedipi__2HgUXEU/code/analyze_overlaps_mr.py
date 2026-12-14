import pathlib,json,math
import pandas as pd,numpy as np
from scipy.stats import t,pearsonr,spearmanr,norm
ROOT=pathlib.Path('/app/data');OUT=pathlib.Path('/app/analysis')
datasets={name:pd.read_csv(OUT/f'{name}_region.tsv',sep='\t') for name in ['EUR_SBP','EUR_DBP','EAS_SBP','EUR_HTN']}
eq=pd.read_csv(OUT/'gtex_eqtl_mapped_grch37.tsv',sep='\t')
expr=pd.read_csv(OUT/'gtex_CACNA1C_expression_summary.tsv',sep='\t').set_index('tissue')
eq[['ref','alt']]=eq['variantId'].str.extract(r'chr\d+_\d+_([ACGT]+)_([ACGT]+)_b38')
lead_rsids={'EUR_SBP':'rs2239046','EUR_DBP':'rs55935819','EAS_SBP':'rs2239079','EUR_HTN':'rs145283187'}

def match_variant(row,df):
    # Prefer an exact rsID match when available, then exact position and allele pair.
    if pd.notna(row.get('rsid')) and 'rsid' in df:
        hit=df[df['rsid'].astype(str)==str(row['rsid'])]
        if len(hit): return hit.iloc[0],'rsid'
    if pd.isna(row.get('grch37_start')): return None,None
    hit=df[np.isclose(df['pos'],float(row['grch37_start']),atol=0.1)]
    if not len(hit): return None,None
    ref,alt=row['ref'],row['alt']
    direct=hit[(hit.effect_allele==alt)&(hit.other_allele==ref)]
    if len(direct): return direct.iloc[0],'direct'
    swap=hit[(hit.effect_allele==ref)&(hit.other_allele==alt)]
    if len(swap): return swap.iloc[0],'swap'
    return None,None

records=[]
for _,er in eq.iterrows():
 for name,df in datasets.items():
  hit,how=match_variant(er,df)
  if hit is None: continue
  z=float(hit['z']); z_h=z if how in ('rsid','direct') else -z
  # rsID matches still require allele harmonization; use allele identities when possible.
  if how=='rsid' and pd.notna(er['ref']) and pd.notna(er['alt']):
   if hit['effect_allele']==er['ref'] and hit['other_allele']==er['alt']: z_h=-z
   elif hit['effect_allele']==er['alt'] and hit['other_allele']==er['ref']: z_h=z
  beta=float(hit['beta']) if pd.notna(hit['beta']) else np.nan
  if how=='swap' or (how=='rsid' and hit['effect_allele']==er['ref'] and hit['other_allele']==er['alt']): beta=-beta
  records.append({'tissue':er['tissue'],'eqtl_rsid':er['snpId'],'eqtl_pos_grch37':er['grch37_start'],'eqtl_ref':er['ref'],'eqtl_alt':er['alt'],
    'eqtl_p':er['pValue'],'eqtl_nes':er['nes'],'dataset':name,'gwas_rsid':hit['rsid'],'gwas_pos':hit['pos'],
    'gwas_effect_allele':hit['effect_allele'],'gwas_other_allele':hit['other_allele'],'gwas_maf':hit['maf'],
    'gwas_beta_oriented_to_eqtl_alt':beta,'gwas_se':hit['se'],'gwas_p':hit['p'],'gwas_z_oriented_to_eqtl_alt':z_h,'match':how})
overlap=pd.DataFrame(records);overlap.to_csv(OUT/'eqtl_gwas_overlap.tsv',sep='\t',index=False)
summary={'overlap':{},'single_snp_mr':[],'lead_crosschecks':[],'cross_ancestry':{}}
for (tissue,name),g in overlap.groupby(['tissue','dataset']):
 g=g.dropna(subset=['eqtl_nes','gwas_z_oriented_to_eqtl_alt'])
 pr=pearsonr(g['eqtl_nes'],g['gwas_z_oriented_to_eqtl_alt']) if len(g)>2 else (np.nan,np.nan)
 sr=spearmanr(g['eqtl_nes'],g['gwas_z_oriented_to_eqtl_alt']) if len(g)>2 else (np.nan,np.nan)
 summary['overlap'][f'{tissue}|{name}']={'matched':len(g),'eqtl_also_gwas_p_lt_5e8':int((g.gwas_p<5e-8).sum()),
   'eqtl_also_gwas_p_lt_1e4':int((g.gwas_p<1e-4).sum()),'pearson_r':float(pr[0]),'pearson_p':float(pr[1]),
   'spearman_r':float(sr[0]),'spearman_p':float(sr[1]),'sign_concordance':float((np.sign(g.eqtl_nes)==np.sign(g.gwas_z_oriented_to_eqtl_alt)).mean())}
# Exploratory single-SNP MR using the strongest artery eQTL with a common, matched GWAS variant.
for tissue in ['Artery_Tibial','Artery_Aorta']:
 for name in ['EUR_SBP','EUR_DBP']:
  g=overlap[(overlap.tissue==tissue)&(overlap.dataset==name)&(overlap.gwas_maf>0.01)&(overlap.gwas_maf<0.99)].copy()
  if not len(g):continue
  g=g.sort_values('eqtl_p').iloc[0]
  n=int(expr.loc[tissue,'n_donors']);dfree=max(n-2,1)
  se_e=abs(g.eqtl_nes)/t.ppf(1-g.eqtl_p/2,dfree)
  theta=g.gwas_beta_oriented_to_eqtl_alt/g.eqtl_nes
  se_theta=math.sqrt((g.gwas_se/g.eqtl_nes)**2+(g.gwas_beta_oriented_to_eqtl_alt*se_e/g.eqtl_nes**2)**2)
  z=theta/se_theta;p=2*norm.sf(abs(z))
  summary['single_snp_mr'].append({'tissue':tissue,'dataset':name,'instrument':g.eqtl_rsid,'eqtl_pos':int(g.eqtl_pos_grch37),
    'eqtl_nes':g.eqtl_nes,'eqtl_p_approx':g.eqtl_p,'eqtl_se_approx_from_p_and_n':se_e,'eqtl_n':n,
    'gwas_beta_per_eqtl_alt':g.gwas_beta_oriented_to_eqtl_alt,'gwas_se':g.gwas_se,'gwas_p':g.gwas_p,
    'wald_ratio':theta,'wald_se_delta':se_theta,'ci95_low':theta-1.96*se_theta,'ci95_high':theta+1.96*se_theta,'p':p,
    'note':'Exploratory single-instrument MR; eQTL SE approximated from NES, p-value and donor n; no pleiotropy test possible.'})
# Cross-check each lead against the other datasets by exact position/alleles.
for name,df in datasets.items():
 lead=df.sort_values('p').iloc[0]
 for other,odf in datasets.items():
  if other==name:continue
  hit,how=match_variant({'rsid':lead_rsids[name],'grch37_start':lead.pos,'ref':lead.other_allele,'alt':lead.effect_allele},odf)
  if hit is not None:
   summary['lead_crosschecks'].append({'lead_dataset':name,'lead_rsid':lead_rsids[name],'lead_pos':int(lead.pos),'lead_p':lead.p,
    'other_dataset':other,'other_p':hit.p,'other_z_raw':hit.z,'match':how})
# Regional cross-ancestry correlation on exact allele-matched variants.
a=datasets['EAS_SBP'];b=datasets['EUR_SBP'];merged=a.merge(b,on=['pos','effect_allele','other_allele'],suffixes=('_eas','_eur'))
merged=merged.dropna(subset=['z_eas','z_eur'])
pr=pearsonr(merged.z_eas,merged.z_eur)
summary['cross_ancestry']={'exact_matched_variants':len(merged),'pearson_r_z':float(pr[0]),'pearson_p':float(pr[1]),
 'sign_concordance':float((np.sign(merged.z_eas)==np.sign(merged.z_eur)).mean()),
 'eas_p_lt_1e3_matched':int((merged.p_eas<1e-3).sum())}
# Distances among lead signals.
leads={name:{'pos':int(df.sort_values('p').iloc[0].pos),'p':float(df.sort_values('p').iloc[0].p),'rsid':lead_rsids[name]} for name,df in datasets.items()}
summary['leads']=leads
json.dump(summary,open(OUT/'overlap_mr_summary.json','w'),indent=2)
print('OVERLAP',json.dumps(summary['overlap'],indent=2))
print('SINGLE_SNP_MR',json.dumps(summary['single_snp_mr'],indent=2))
print('LEAD_CROSSCHECKS',json.dumps(summary['lead_crosschecks'],indent=2))
print('CROSS_ANCESTRY',json.dumps(summary['cross_ancestry'],indent=2))
print('LEADS',json.dumps(summary['leads'],indent=2))
