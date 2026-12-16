import json,math,csv,sys
import pandas as pd
# GTEx significant cis-eQTLs for XDH
g=pd.DataFrame(json.load(open('/app/data/raw/gtex_v8_XDH_eqtl_all.json')))
# GWAS-SSF files queried by tabix
ucols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','variant_id','rsid','ci_upper','ci_lower','hm_coordinate_conversion','hm_code']
dcols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','p_value','rsid','is_strand_flip','rs_id','N_ctrl','n_bbk','is_diff_AF_gnomAD','n_dataset','inv_var-het_p','direction','N_case','hm_coordinate_conversion','hm_code','variant_id']
u=pd.read_csv('/app/data/raw/GCST90319906_XDH_cis.tsv',sep='\t',header=None,names=ucols,dtype={'rsid':str})
d=pd.read_csv('/app/data/raw/GCST90399701_XDH_cis.tsv',sep='\t',header=None,names=dcols,low_memory=False,dtype={'rsid':str})
u['rsid']=u.rsid.str.lower();d['rsid']=d.rsid.str.lower();g['rsid']=g.snpId.str.lower()
# Validate unique rsids per dataset.
print('rows',len(g),len(u),len(d),'unique_rsid',g.rsid.nunique(),u.rsid.nunique(),d.rsid.nunique())
# Alt/ref from GTEx variant id and align GWAS betas to the GTEx alt allele.
comp=str.maketrans('ACGT','TGCA')
def alt(x):
    q=x.split('_');return q[2],q[3]
def normalign(trow,gw):
    ref,va=alt(trow.variantId)
    if pd.isna(gw.effect_allele):return None
    ea=str(gw.effect_allele).upper();oa=str(gw.other_allele).upper()
    if ea==va and oa==ref:return 1
    if oa==va and ea==ref:return -1
    if ea.translate(comp)==va and oa.translate(comp)==ref:return 1
    if oa.translate(comp)==va and ea.translate(comp)==ref:return -1
    return None
leads=g.sort_values('pValue').groupby('tissueSiteDetailId',as_index=False).first()
uix=u.drop_duplicates('rsid').set_index('rsid');dix=d.drop_duplicates('rsid').set_index('rsid')
rows=[]
for _,r in leads.iterrows():
    rec={'tissue':r.tissueSiteDetailId,'rsid':r.rsid,'egwas_nes':r.nes,'eqtl_p':r.pValue}
    for label,df in [('urate',uix),('gout',dix)]:
        if r.rsid in df.index:
            w=df.loc[r.rsid];s=normalign(r,w);rec[label+'_found']=1;rec[label+'_aligned']=s or 0
            if s:
                b=w.beta*s; rec[label+'_beta']=b;rec[label+'_se']=w.standard_error;rec[label+'_p']=w.p_value
                z=b/w.standard_error;rec[label+'_z']=z
                rec[label+'_wald']=b/r.nes
                # Approximate Wald-ratio SE = outcome SE / exposure effect.
                rec[label+'_wald_se']=w.standard_error/abs(r.nes)
        else:rec[label+'_found']=0
    rows.append(rec)
out=pd.DataFrame(rows)
out.to_csv('/app/analysis/tables/xdh_eqtl_leads_gwas.csv',index=False)
pd.set_option('display.max_columns',30);pd.set_option('display.width',200)
print(out.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# All overlapping eQTL variants: require aligned and list strongest trait results.
for label,df in [('urate',u),('gout',d)]:
    recs=[]
    for _,r in g.drop_duplicates('rsid').iterrows():
        q=df[df.rsid==r.rsid]
        if len(q):
            w=q.iloc[0];s=normalign(r,w)
            if s:recs.append((r.tissueSiteDetailId,r.rsid,r.nes,r.pValue,w.beta*s,w.standard_error,w.p_value))
    x=pd.DataFrame(recs,columns=['tissue','rsid','nes','eqtl_p','out_beta','out_se','out_p'])
    print('\n',label,'aligned overlaps',len(x),'unique',x.rsid.nunique())
    print(x.sort_values('out_p').head(12).to_string(index=False,float_format=lambda z:f'{z:.4g}'))
