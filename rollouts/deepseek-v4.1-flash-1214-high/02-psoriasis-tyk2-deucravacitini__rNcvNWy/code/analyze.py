#!/usr/bin/env python3
import json, math, gzip
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, chi2, ttest_rel, norm

OUT = {}
# 1. GWAS: two independent European psoriasis GWAS in TYK2 region
cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','hm_coordinate_conversion','hm_code','variant_id']
g1=pd.read_csv('/app/analysis/gwas_GCST90984669_TYK2_region.tsv',sep='\t',dtype=str)
g1=g1[g1.p_value!='p_value'].copy()
for c in ['base_pair_location','beta','standard_error','p_value','effect_allele_frequency']: g1[c]=pd.to_numeric(g1[c],errors='coerce')
g2=pd.read_csv('/app/analysis/GCST90472771_TYK2.tsv',sep='\t',header=None,names=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','direction','cum_eff_sample_size','hm_coordinate_conversion','hm_code','variant_id'],dtype=str)
for c in ['base_pair_location','beta','standard_error','p_value']: g2[c]=pd.to_numeric(g2[c],errors='coerce')
lead1=g1.loc[g1.p_value.idxmin()]; lead2=g2.loc[g2.p_value.idxmin()]
OUT['gwas']={
 'GCST90984669':{'sample':'39,358 cases/821,298 controls (European)','variants_in_2Mb_window':len(g1),'lead_rsid':lead1.rsid,'lead_pos':int(lead1.base_pair_location),'lead_ea':lead1.effect_allele,'lead_oa':lead1.other_allele,'lead_beta':float(lead1.beta),'lead_se':float(lead1.standard_error),'lead_p':float(lead1.p_value)},
 'GCST90472771':{'sample':'36,466 cases/458,078 controls (European)','variants_in_2Mb_window':len(g2),'lead_rsid':lead2.rsid,'lead_pos':int(lead2.base_pair_location),'lead_ea':lead2.effect_allele,'lead_oa':lead2.other_allele,'lead_beta':float(lead2.beta),'lead_se':float(lead2.standard_error),'lead_p':float(lead2.p_value)}
}
snps=['rs34536443','rs12720356','rs2304256','rs280519','rs11085727','rs280497']
OUT['index_snps']={}
for s in snps:
 a=g1[g1.rsid==s].iloc[0]; b=g2[g2.rsid==s].iloc[0]
 OUT['index_snps'][s]={'g1':{k:a[k] for k in ['effect_allele','other_allele','beta','standard_error','p_value']},'g2':{k:b[k] for k in ['effect_allele','other_allele','beta','standard_error','p_value']}}

# 2. eQTLGen full TYK2 association query
eq=json.load(open('/app/analysis/eqtlgen_TYK2_cis.json'))
eqd={x['SNP']['ID']:x for x in eq}
OUT['eqtlgen']={'n_variants_for_TYK2':len(eq),'index_snps':{}}
for s in snps:
 x=eqd.get(s)
 OUT['eqtlgen']['index_snps'][s]=None if x is None else {'assessed_allele':x['assessed_allele'],'other_allele':x['other_allele'],'z':x['zscore'],'p':x['pvalue'],'n_samples':x['nr_samples'],'n_cohorts':x['nr_cohorts']}

# 3. GTEx v10 eQTL/sQTL and v8 skin/blood eQTL
ve=json.load(open('/app/analysis/gtex_v10_TYK2_eqtl_all.json'))
vs=json.load(open('/app/analysis/gtex_v10_TYK2_sqtl_all.json'))
OUT['gtex_v10']={'eQTL_total_records':len(ve),'eQTL_tissues':len({x['tissueSiteDetailId'] for x in ve}),'sQTL_total_records':len(vs),'index_snps':{}}
for s in snps:
 z=[x for x in ve if x['snpId']==s]; q=[x for x in vs if x['snpId']==s]
 OUT['gtex_v10']['index_snps'][s]={'eQTL_n_tissue_hits':len(z),'eQTL_min_p':min([x['pValue'] for x in z],default=None),'eQTL_min_tissue':min(z,key=lambda x:x['pValue'])['tissueSiteDetailId'] if z else None,'eQTL_nes_at_min':min(z,key=lambda x:x['pValue'])['nes'] if z else None,'sQTL_n_tissue_phenotype_hits':len(q),'sQTL_min_p':min([x['pValue'] for x in q],default=None)}

# 4. local direction concordance between GWAS and GTEx v8 nominal significant pairs
OUT['local_gwas_eqtl_concordance']={}
for tissue in ['Skin_Not_Sun_Exposed_Suprapubic','Skin_Sun_Exposed_Lower_leg','Whole_Blood']:
 e=pd.read_csv(f'/app/analysis/GTEx_{tissue}_TYK2_all_v8.tsv',sep='\t')
 e['pos']=e.variant_id.str.split('_').str[1].astype(int); e['eea']=e.variant_id.str.split('_').str[3]; e['eoa']=e.variant_id.str.split('_').str[2]
 m=e.merge(g1,left_on='pos',right_on='base_pair_location'); ok=((m.eea==m.effect_allele)&(m.eoa==m.other_allele))|((m.eea==m.other_allele)&(m.eoa==m.effect_allele)); m=m[ok].copy()
 align=np.where((m.eea==m.effect_allele)&(m.eoa==m.other_allele),1,-1); m['eq_aligned_slope']=m.slope*align
 pr=pearsonr(m.beta,m.eq_aligned_slope); sr=spearmanr(m.beta,m.eq_aligned_slope)
 OUT['local_gwas_eqtl_concordance'][tissue]={'n_shared':len(m),'pearson_r':float(pr.statistic),'pearson_p':float(pr.pvalue),'spearman_rho':float(sr.statistic),'spearman_p':float(sr.pvalue),'min_eqtl_p':float(m.pval_nominal.min())}

# 5. eQTLGen MR estimate (5 index SNPs; rs34536443 absent from eQTLGen)
rows=[]; ratios=[]; wts=[]
for s in snps:
 e=eqd.get(s)
 if not e: continue
 z=g1[g1.rsid==s].iloc[0]
 sign=1 if e['assessed_allele']==z.effect_allele and e['other_allele']==z.other_allele else (-1 if e['assessed_allele']==z.other_allele and e['other_allele']==z.effect_allele else None)
 if not sign: continue
 bx=e['zscore']/math.sqrt(e['nr_samples']); sex=1/math.sqrt(e['nr_samples']); by=z.beta*sign; sey=z.standard_error
 ratio=by/bx; se_ratio=math.sqrt((sey**2)/(bx**2)+(by**2)*(sex**2)/(bx**4))
 rows.append((s,by,sey,bx,sex,ratio,se_ratio)); ratios.append(ratio); wts.append(1/se_ratio**2)
w=np.array(wts); ratios=np.array(ratios); ivw=float(np.sum(w*ratios)/np.sum(w)); se=float(1/math.sqrt(np.sum(w))); Q=float(np.sum(w*(ratios-ivw)**2))
OUT['eqtlgen_mr']={'n_snps':len(ratios),'method':'fixed-effect inverse-variance weighted Wald ratio (exposure uncertainty included)','beta_per_1SD_higher_TYK2':ivw,'se':se,'OR':math.exp(ivw),'p':float(2*norm.sf(abs(ivw/se))),'cochran_Q':Q,'Q_df':len(ratios)-1,'Q_p':float(chi2.sf(Q,len(ratios)-1)),'instruments':[dict(zip(['snp','beta_gwas','se_gwas','beta_eqtl_logscale','se_eqtl_logscale','wald_ratio','wald_se'],r)) for r in rows]}

# 6. ClinVar TYK2-only P/LP variants (raw classifications)
CV=json.load(open('/app/analysis/clinvar_tyk2_plp_summary.json'))
cls=Counter(); trt=Counter(); n=0
for k,v in CV.items():
 if not isinstance(v,dict): continue
 sig=v.get('germline_classification',{}).get('description','')
 plp=('Pathogenic' in sig or 'Likely pathogenic' in sig) and all(x not in sig for x in ['Conflicting','Uncertain','Benign'])
 if plp and [g.get('symbol') for g in v.get('genes',[])]==['TYK2']:
  n+=1; cls[sig]+=1
  for t in v.get('germline_classification',{}).get('trait_set',[]): trt[t.get('trait_name')]+=1
OUT['clinvar_tyk2_only']={'n_plp_records':n,'classes':dict(cls),'top_traits':trt.most_common(5)}

# 7. GSE146102 TYK2 KO airway epithelial RNA-seq
data=pd.read_csv('/app/analysis/GSE146102_Table_Normalized_counts_RN19132_AEC.txt.gz',sep='\t',index_col=0); X=np.log2(data+1)
import re
text=open('/app/analysis/GSE146104_gsm_brief.txt').read(); meta=[]
for b in text.split('^SAMPLE = ')[1:]:
 if 'GSE146102' not in b: continue
 title=re.search(r'!Sample_title = (.+)',b).group(1).strip(); gen=re.search(r'!Sample_characteristics_ch1 = genotype: (.+)',b).group(1).strip(); cro=title.split(':')[0]; cond=title.split(':')[1].strip(); meta.append((cro,gen,cond))
m=pd.DataFrame(meta,columns=['sample','genotype','cond']); m['treatment']=m['cond'].str.extract(r'(mock|IFNL|IFNab)')[0]
a=m[(m.genotype=='wt')&(m.cond.str.contains(r'IFNab 3 ng/ml',regex=True))&(m.cond.str.contains(r'IFNab 3 ng/ml',regex=True))]['sample'].tolist(); c1=m[(m.genotype=='wt')&(m.treatment=='mock')]['sample'].tolist(); b=m[(m.genotype=='tyk2 KO')&(m.cond.str.contains(r'IFNab 3 ng/ml',regex=True))&(m.cond.str.contains(r'IFNab 3 ng/ml',regex=True))]['sample'].tolist(); c2=m[(m.genotype=='tyk2 KO')&(m.treatment=='mock')]['sample'].tolist()
rw=X[a].mean(axis=1)-X[c1].mean(axis=1); rk=X[b].mean(axis=1)-X[c2].mean(axis=1); sel=rw>1; tt=ttest_rel(rw[sel],rk[sel])
tyk2='ENSMUSG00000032175'; mock=m[(m.treatment=='mock')]['sample'].tolist()
# separate 2x2 interaction model over WT/KO x mock/IFN-ab 3ng (3 replicates/cell), BH FDR
from statsmodels.stats.multitest import multipletests
from scipy.stats import t as tdist
cols12=['CRO416A1','CRO416A2','CRO416A3','CRO416A10','CRO416A11','CRO416A12','CRO416A13','CRO416A14','CRO416A15','CRO416A22','CRO416A23','CRO416A24']
Xmat=np.array([[1,0,0],[1,0,0],[1,0,0],[1,1,0],[1,1,0],[1,1,0],[1,0,1],[1,0,1],[1,0,1],[1,1,1],[1,1,1],[1,1,1]],float)
Ymat=np.log2(data[cols12].to_numpy().T+1); beta2=np.linalg.lstsq(Xmat,Ymat,rcond=None)[0]; resid2=Ymat-Xmat@beta2; mse2=(resid2**2).sum(0)/8
se2=np.sqrt(np.linalg.inv(Xmat.T@Xmat)[2,2]*mse2); t2=beta2[2]/np.where(se2==0,np.nan,se2); p2=2*tdist.sf(abs(t2),8); ok2=np.isfinite(p2); q2=np.full(len(p2),np.nan); q2[ok2]=multipletests(p2[ok2],method='fdr_bh')[1]
OUT['GSE146102']={'n_samples':data.shape[1],'IFN_ab_3ng_rep_design':'3 WT + 3 TYK2 KO vs 3 WT mock + 3 KO mock','WT_IFN_responders_log2FC_gt1':int(sel.sum()),'mean_WT_IFN_log2FC':float(rw[sel].mean()),'mean_KO_IFN_log2FC':float(rk[sel].mean()),'median_KO_to_WT_ratio':float((rk[sel]/rw[sel]).median()),'paired_t':float(tt.statistic),'paired_p':float(tt.pvalue),'interaction_model_genes_tested':int(ok2.sum()),'interaction_FDR_lt_0.05_all_genes':int((q2<0.05).sum()),'interaction_FDR_lt_0.05_among_WT_responders':int(((q2<0.05)&sel).sum()),'interaction_FDR_lt_0.05_negative_among_WT_responders':int(((q2<0.05)&sel&(beta2[2]<0)).sum()),'Tyk2_mock_WT_mean_log2':float(X.loc[tyk2,c1].mean()),'Tyk2_mock_KO_mean_log2':float(X.loc[tyk2,c2].mean())}

# 8. GSE281132 homeostatic/KO/kinase-dead counts
data2=pd.read_csv('/app/analysis/GSE281132_counts.tsv.gz',sep='\t',index_col=0); lib=data2.sum(axis=0); X2=np.log2(data2.divide(lib,axis=1)*1e6+1)
OUT['GSE281132']={'n_samples':data2.shape[1],'Tyk2_CPM_log2_by_group':{}}
for ct in ['CD8','Mac','NK']:
 for tr in ['Homeostatic','IFN-beta_20h']:
  for geno in ['WT','TYK2KO','TYK2KE']:
   cs=[c for c in data2.columns if c.startswith(ct+'_'+geno+'_') and f'_{tr}_' in c]
   OUT['GSE281132']['Tyk2_CPM_log2_by_group'][f'{ct}_{tr}_{geno}']={'n':len(cs),'mean':float(X2.loc[tyk2,cs].mean()),'sd':float(X2.loc[tyk2,cs].std())}
# Perturbation response across genes for 20h IFN beta in each cell type
OUT['GSE281132']['IFN20_genes_response']={}
for ct in ['CD8','Mac','NK']:
 wt=[c for c in data2.columns if c.startswith(ct+'_WT_IFN-beta_20h_')]; wt0=[c for c in data2.columns if c.startswith(ct+'_WT_None_20h_')]
 ko=[c for c in data2.columns if c.startswith(ct+'_TYK2KO_IFN-beta_20h_')]; ko0=[c for c in data2.columns if c.startswith(ct+'_TYK2KO_None_20h_')]
 wr=X2[wt].mean(axis=1)-X2[wt0].mean(axis=1); kr=X2[ko].mean(axis=1)-X2[ko0].mean(axis=1); sel=wr>0.5
 OUT['GSE281132']['IFN20_genes_response'][ct]={'n_WT_induced_gt0.5':int(sel.sum()),'mean_WT_log2FC':float(wr[sel].mean()),'mean_KO_log2FC':float(kr[sel].mean()),'median_KO_to_WT_ratio':float((kr[sel]/wr[sel]).median())}

# 9. structure contacts and ligand identity
OUT['structure']={'6NZP':{'resolution':2.35,'chains':2,'ligand_comp_id':'LB7','ligand_formula':'C20H22N8O3','pocket_residues_within_4.5A_chainA':['LEU595','GLY596','GLN597','GLY598','VAL603','VAL640','LYS642','ALA671','PHE672','THR687','GLU688','TYR689','VAL690','GLU691','HIS692','GLY693','PRO694','ARG738','ASN739','LEU741','SER758','ASP759'],'polar_contacts_under_3.6A_chainA':[['N2','VAL690','2.93'],['N6','ARG738 NH1','3.07'],['H1','THR687 O','3.08'],['H12','SER758 O','3.57']],'pocket_residues_within_4.5A_chainB':['LEU595','GLY596','GLN597','GLY598','VAL603','VAL640','LYS642','ALA671','PHE672','THR687','GLU688','TYR689','VAL690','GLU691','HIS692','GLY693','PRO694','ARG738','ASN739','LEU741','SER758','ASP759'],'chainB_contacts_under_3.6A':[['N2','VAL690','2.5'],['N6','ARG738','3.09'],['H1','THR687','3.0'],['H12','SER758','3.2']]},'identity':{'pubchem_cid':'134821691','pubchem_inchikey':'BZZKEPGENYLQSC-FIBGUPNXSA-N','ligand_LB7_inchikey':'BZZKEPGENYLQSC-UHFFFAOYSA-N','deuterium_stripped_connectivity_match':True}}
# 10. PubChem direct activity and selectivity from raw summaries
OUT['bioactivity']={
 'TYK2_JH2_HTRF_IC50_nM':0.2,'TYK2_JH2_Ki_nM':20,'TYK2_JH2_Kd_nM_reported_range':[0.003,0.008],
 'JAK1_JH2_HTRF_IC50_nM':1.0,'JAK1_JH2_Kd_nM':[0.23,0.33],'JAK2_JH2_Kd_nM':10,
 'JAK1_JAK2_JAK3_TYK2_JH1_IC50_gt_nM':10000,
 'whole_blood_TYK2_IFNalpha_STAT1_IC50_nM':34,'whole_blood_JAK1_IL6_STAT1_IC50_nM':660,'whole_blood_JAK1_JAK3_IL2_STAT5_IC50_nM':8500,'whole_blood_JAK2_GMCSF_STAT5_IC50_nM':26900}
open('/app/analysis/final_metrics.json','w').write(json.dumps(OUT,indent=2)+'\n')
