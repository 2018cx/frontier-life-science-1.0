import sys,json,math,re
sys.path.insert(0,'/app/analysis/scripts')
from tabix_remote import lines_from_chunks
from scipy.stats import norm
# GTEx cis-eQTL significant entries
g=json.load(open('/app/analysis/raw/gtex_hrh1_eqtl_v8.json'))['data']
byrs={}
for x in g:
    if x['snpId'] not in byrs or x['pValue']<byrs[x['snpId']]['pValue']: byrs[x['snpId']]=x
lo=min(x['pos'] for x in byrs.values())-200000; hi=max(x['pos'] for x in byrs.values())+200000
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90476001-GCST90477000/GCST90476021/harmonised/GCST90476021.h.tsv.gz';tbi='/app/analysis/raw/GCST90476021.h.tsv.gz.tbi'
lines=lines_from_chunks(url,tbi,'3',lo,hi)
out_by_rs={}
for l in lines:
    f=l.split('\t')
    if len(f)<11 or f[0]!='3':continue
    try:pos=int(f[1])
    except:continue
    if pos<lo or pos>hi:continue
    out_by_rs[f[8]]=f
# Save locus slice
with open('/app/analysis/raw/gwas_GCST90476021_hrh1_locus.tsv','w') as o:
    for rs,f in sorted(out_by_rs.items()):o.write('\t'.join(f)+'\n')
# Strongest per unique GTEx variant: harmonize GTEx alt allele (variantId ref_alt) with GWAS effect
rows=[]
for rs,e in sorted(byrs.items(), key=lambda kv:kv[1]['pValue']):
    f=out_by_rs.get(rs)
    if not f:continue
    chrom,pos,ea,oa,ors,se_str,eaf,pval,rsid,ci_hi,ci_lo=f[:11]
    orv=float(ors); hi_v=float(ci_hi); lo_v=float(ci_lo)
    b=math.log(orv); se=(math.log(hi_v)-math.log(lo_v))/(2*1.959963984540054)
    # variantId suffix is REF_ALT, GTEx NES refers to ALT
    alt=e['variantId'].split('_')[-1]
    sign=1 if ea==alt else (-1 if oa==alt else 0)
    if sign==0: continue
    b*=sign; exposure=e['nes']; z_e=norm.isf(e['pValue']/2); se_e=abs(exposure)/z_e
    # delta-method Wald ratio
    ratio=b/exposure; se_r=abs(ratio)*math.sqrt((se/b)**2+(se_e/exposure)**2)
    rows.append({'snp':rs,'tissue_strongest':e['tissueSiteDetailId'],'exposure_NES_per_alt':exposure,'exposure_se_from_p':se_e,'exposure_p':e['pValue'],'F':(exposure/se_e)**2,'effect_allele_alt':alt,'gwas_effect_allele':ea,'harmonized_sign':sign,'gwas_OR':orv,'gwas_CI_low':lo_v,'gwas_CI_high':hi_v,'gwas_logOR':b,'gwas_logOR_se_from_CI':se,'gwas_p':pval,'wald_logOR_per_eQTL_SD':ratio,'wald_se_delta':se_r,'wald_ci_low':ratio-1.959963984540054*se_r,'wald_ci_high':ratio+1.959963984540054*se_r,'wald_p':2*norm.sf(abs(ratio/se_r))})
res={'study':'GCST90476021','trait':'Allergic rhinitis (PheCode 476), 92,310 cases / 311,377 controls, European ancestry','region_hg38':[lo,hi],'gtex_entries':len(g),'unique_gtex_variants':len(byrs),'matched_in_outcome':len(rows),'rows':rows}
json.dump(res,open('/app/analysis/processed/mr_gtex_gwas_hrh1.json','w'),indent=2)
# print strongest exposure row and all matched summary
print('GTEx entries',len(g),'unique',len(byrs),'GWAS locus rows',len(out_by_rs),'matched',len(rows))
for r in rows[:12]:
 print(r['snp'],r['tissue_strongest'],'F=%.1f'%r['F'],'out_p=',r['gwas_p'],'or=',r['gwas_OR'],'wald=',r['wald_logOR_per_eQTL_SD'],'rho_ci=',r['wald_ci_low'],r['wald_ci_high'],'p=',r['wald_p'])
