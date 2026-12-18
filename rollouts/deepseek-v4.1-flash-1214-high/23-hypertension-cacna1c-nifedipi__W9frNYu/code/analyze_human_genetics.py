import pandas as pd,json,numpy as np
from scipy.stats import norm,spearmanr
bp=pd.read_csv('/app/analysis/raw/GCST006624_SBP_CACNA1C_locus.tsv',sep='\t')
eq=json.load(open('/app/analysis/raw/gtex_cacna1c_significant.json'))['data']
mp=json.load(open('/app/analysis/raw/ensembl_grch37_variant_map.json'))
rows=[]
for z in eq:
    m=mp.get(z['snpId'],{}).get('mappings',[{}])[0]; pos=m.get('start')
    hit=bp[bp.pos==pos] if pos else pd.DataFrame()
    if len(hit)!=1: continue
    b=hit.iloc[0]
    parts=z['variantId'].split('_'); ref,alt=parts[2].lower(),parts[3].lower()
    if b.Allele1.lower()==alt: beff=b.Effect
    elif b.Allele2.lower()==alt: beff=-b.Effect
    else: continue
    se_e=abs(z['nes'])/norm.isf(z['pValue']/2)
    ratio=beff/z['nes']; se_r=np.sqrt((b.StdErr/z['nes'])**2+(beff*se_e/z['nes']**2)**2)
    rows.append({'rsid':z['snpId'],'tissue':z['tissueSiteDetailId'],'pos_grch37':pos,'alt':alt,'expression_nes_per_alt':z['nes'],'expression_p':z['pValue'],'expression_se_derived':se_e,'SBP_mmHg_per_alt':beff,'SBP_se':b.StdErr,'SBP_p':b.P,'wald_mmHg_per_SD_expression':ratio,'wald_se':se_r,'F_expression':(z['nes']/se_e)**2,'concordant_positive_effect':np.sign(z['nes']*beff)>0})
out=pd.DataFrame(rows)
out.to_csv('/app/analysis/output/human_eqtl_bp_harmonized.csv',index=False)
print('Matched significant GTEx variants',len(out),out.groupby('tissue').size().to_dict())
for t,g in out.groupby('tissue'):
 print('\n',t,'top expression p match rows')
 print(g.nsmallest(min(4,len(g)),'expression_p').to_string(index=False))
 print('positive concordant',sum(g.concordant_positive_effect),'of',len(g),'Spearman expression-vs-SBP effect',spearmanr(g.expression_nes_per_alt,g.SBP_mmHg_per_alt))
# Explicit top Aorta eQTL instrument
inst=out[(out.rsid=='rs1544502')&(out.tissue=='Artery_Aorta')].iloc[0]
print('\nTop aorta eQTL instrument ratio',inst.to_dict())
# GWAS-locus summary
print('\nGWAS locus n=',len(bp),'min p=',bp.P.min())
print(bp.nsmallest(1,'P').to_string(index=False))
print('P<5e-8 within CACNA1C GRCh37 gene body=',((bp.pos.between(2079952,2802108))&(bp.P<5e-8)).sum())
