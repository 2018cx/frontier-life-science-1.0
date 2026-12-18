#!/usr/bin/env python3
import json, math, re
from pathlib import Path
import requests, pysam, numpy as np, pandas as pd
from scipy.stats import t as tdist, norm

ROOT=Path('/app/analysis'); DATA=ROOT/'data'; OUT=ROOT/'results'; DATA.mkdir(parents=True,exist_ok=True); OUT.mkdir(exist_ok=True)
GTEX_API='https://gtexportal.org/api/v2'
GENCODE_V8='ENSG00000077238.13'
FG_URL='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_J10_ASTHMA_EXMORE.gz'
HEADERS={'User-Agent':'evidence-reconstruction/1.0'}

def get_json(url,params=None):
    r=requests.get(url,params=params,headers=HEADERS,timeout=120); r.raise_for_status(); return r.json()

def write_json(path,obj): Path(path).write_text(json.dumps(obj,indent=2))

# Sample sizes in the GTEx eQTL analysis, fetched from the GTEx metadata endpoint.
tissue_rows=get_json(GTEX_API+'/dataset/tissueSiteDetail',{'datasetId':'gtex_v8','items_per_page':100})['data']
v8_wb=next(x for x in tissue_rows if x['tissueSiteDetailId']=='Whole_Blood')
v10_rows=get_json(GTEX_API+'/dataset/tissueSiteDetail',{'datasetId':'gtex_v10','items_per_page':100})['data']
v10_wb=next(x for x in v10_rows if x['tissueSiteDetailId']=='Whole_Blood')
N8=v8_wb['eqtlSampleSummary']['totalCount']; N10=v10_wb['eqtlSampleSummary']['totalCount']

# GTEx v8 all reported significant/nominal Whole Blood associations for IL4R.
params=[('gencodeId',GENCODE_V8),('datasetId','gtex_v8'),('tissueSiteDetailId','Whole_Blood'),('items_per_page',1000)]
e8=get_json(GTEX_API+'/association/singleTissueEqtl',params)['data']
pd.DataFrame(e8).to_csv(DATA/'gtex_v8_IL4R_whole_blood.tsv',sep='\t',index=False)

# Independent-eQTL labels (used only to identify the strongest independent signal).
params=[('gencodeId',GENCODE_V8),('datasetId','gtex_v8'),('tissueSiteDetailId','Whole_Blood'),('itemsPerPage',100)]
ind=get_json(GTEX_API+'/association/independentEqtl',params)['data']
write_json(DATA/'gtex_v8_IL4R_independent.json',ind)

# GTEx v8 genotype-derived pairwise LD among variants in the IL4R cis-eQTL dataset.
params=[('gencodeId',GENCODE_V8),('datasetId','gtex_v8'),('itemsPerPage',100000)]
ld=get_json(GTEX_API+'/dataset/ld',params)['data']
pd.DataFrame([{'variant1':x[0].split(',')[0],'variant2':x[0].split(',')[1],'r2':x[1]} for x in ld]).to_csv(DATA/'gtex_v8_IL4R_ld.tsv',sep='\t',index=False)

# Obtain the FinnGen R12 asthma region. Column order is documented by FinnGen readme.
lo=min(x['pos'] for x in e8)-100000; hi=max(x['pos'] for x in e8)+100000
fg=pysam.TabixFile(FG_URL)
rows=[]
for line in fg.fetch('16',lo,hi):
    f=line.split('\t')
    rows.append({'chrom':f[0],'pos':int(f[1]),'ref':f[2],'alt':f[3],'rsid':f[4], 'nearest_genes':f[5],
                 'pval':float(f[6]),'mlogp':float(f[7]),'beta':float(f[8]),'se':float(f[9]),
                 'af_alt':float(f[10]),'af_cases':float(f[11]),'af_controls':float(f[12])})
fgdf=pd.DataFrame(rows); fgdf.to_csv(DATA/'finngen_R12_J10_ASTHMA_EXMORE_IL4R_region.tsv',sep='\t',index=False)

# Parse exact GRCh38 position/ref/alt from GTEx variant IDs and harmonize to FinnGen.
def parse_vid(v):
    p=v.split('_'); return int(p[1]),p[2],p[3]
g=pd.DataFrame(e8)
g[['pos','ref','alt']]=pd.DataFrame([parse_vid(x) for x in g.variantId],index=g.index)
merged=g.merge(fgdf,on=['pos','ref','alt'],suffixes=('_eqtl','_asthma'),how='inner')
merged['t_eqtl']=merged.nes/np.abs(merged.nes)*norm.isf(merged.pValue/2)
merged['se_eqtl']=np.abs(merged.nes/merged.t_eqtl)
merged['mr_logOR_per_SD']=merged.beta/merged.nes
merged['mr_se']=np.sqrt((merged.beta*merged.se_eqtl/merged.nes**2)**2 + (merged.se/merged.nes)**2)
merged['mr_OR']=np.exp(merged['mr_logOR_per_SD'])
merged['mr_ci_low']=np.exp(merged['mr_logOR_per_SD']-norm.ppf(.975)*merged.mr_se)
merged['mr_ci_high']=np.exp(merged['mr_logOR_per_SD']+norm.ppf(.975)*merged.mr_se)
merged['mr_p']=2*norm.sf(abs(merged['mr_logOR_per_SD']/merged.mr_se))
merged.to_csv(OUT/'gtex_finngen_harmonized.tsv',sep='\t',index=False)

# Greedy clumping among genome-wide-significant GTEx variants using measured r2<0.001.
ld_map={}
for _,r in pd.DataFrame(ld,columns=['pair','r2']).iterrows():
    a,b=r.pair.split(','); ld_map[(a,b)]=r.r2; ld_map[(b,a)]=r.r2
gws=g[g.pValue<5e-8].sort_values('pValue').copy(); selected=[]; clumped=[]
for _,r in gws.iterrows():
    maxr=max([ld_map.get((r.variantId,s),0) for s in selected],default=0)
    if maxr<0.001: selected.append(r.variantId)
    clumped.append((r.variantId,r.pValue,maxr,len(selected)))
pd.DataFrame(clumped,columns=['variantId','p_eqtl','max_r2_to_selected','selected_count']).to_csv(OUT/'gtex_v8_clumping.tsv',sep='\t',index=False)

# Primary variant: the only genome-wide-significant independent instrument.
primary=selected[0]
prow=merged[merged.variantId==primary].iloc[0].to_dict()

# v10 sensitivity at the same variant, explicitly treated as overlapping-sample sensitivity.
v10=get_json(GTEX_API+'/association/singleTissueEqtl',{'variantId':primary,'datasetId':'gtex_v10','tissueSiteDetailId':'Whole_Blood'})['data']
v10il=[x for x in v10 if x['geneSymbol']=='IL4R'][0]
z10=norm.isf(v10il['pValue']/2); se10=abs(v10il['nes'])/z10
by=prow['beta']; sey=prow['se']; bx10=v10il['nes']; mr10=by/bx10; se_mr10=math.sqrt((by*se10/bx10**2)**2+(sey/bx10)**2)

# All genes associated with the primary variant in GTEx v8 blood, for cis-specificity context.
variant_genes=get_json(GTEX_API+'/association/singleTissueEqtl',{'variantId':primary,'datasetId':'gtex_v8','tissueSiteDetailId':'Whole_Blood','itemsPerPage':1000})['data']
pd.DataFrame(variant_genes).to_csv(OUT/'primary_variant_blood_eqtl_genes.tsv',sep='\t',index=False)

summary={
 'inputs':{
   'gtex_v8_eqtl_n':N8,'gtex_v10_eqtl_n':N10,'gtex_reported_IL4R_variants':len(g),
   'finngen_region_variants':len(fgdf),'harmonized_exact_allele_variants':len(merged),
   'finngen_outcome':'J10_ASTHMA_EXMORE (FinnGen R12)',
   'finngen_cases':59100,'finngen_controls':259839
 },
 'clumping':{'genome_wide_significant_variants':len(gws),'r2_threshold':0.001,'independent_instruments':selected},
 'primary':{
   'variant':primary,'rsid':prow['rsid'],'pos':int(prow['pos']),'ref':prow['ref'],'alt':prow['alt'],
   'eqtl_nes':float(prow['nes']),'eqtl_p':float(prow['pValue']),'eqtl_se_derived':float(prow['se_eqtl']),'eqtl_F':float((prow['nes']/prow['se_eqtl'])**2),
   'asthma_beta_logOR':float(by),'asthma_se':float(sey),'asthma_p':float(prow['pval']),
   'mr_logOR_per_expression_SD':float(prow['mr_logOR_per_SD']),'mr_se':float(prow['mr_se']),'mr_OR':float(prow['mr_OR']),
   'mr_ci_low':float(prow['mr_ci_low']),'mr_ci_high':float(prow['mr_ci_high']),'mr_p':float(prow['mr_p'])
 },
 'v10_sensitivity_same_variant':{
   'eqtl_n':N10,'eqtl_nes':float(bx10),'eqtl_p':float(v10il['pValue']),'eqtl_se_derived':float(se10),
   'mr_OR':float(math.exp(mr10)),'mr_ci_low':float(math.exp(mr10-norm.ppf(.975)*se_mr10)),
   'mr_ci_high':float(math.exp(mr10+norm.ppf(.975)*se_mr10)),
   'mr_p':float(2*norm.sf(abs(mr10/se_mr10)))
 },
 'primary_variant_other_blood_eqtl_genes':[{'gene':x['geneSymbol'],'p':x['pValue'],'nes':x['nes']} for x in variant_genes if x['geneSymbol']!='IL4R']
}
write_json(OUT/'genetic_mr_summary.json',summary)
print(json.dumps(summary,indent=2))
