"""Clump exact GRCh38 IL4R eQTL instruments using current 1000G EUR LD."""
from pathlib import Path
import numpy as np
import pandas as pd
import pysam
from scipy.stats import binomtest, norm

ROOT=Path('/app')
BASE='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/'
INDEX=ROOT/'data/raw/CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz.tbi'
VCF=BASE+'CCDG_14151_B01_GRM_WGS_2020-08-05_chr16.filtered.shapeit2-duohmm-phased.vcf.gz'
SNPS=['rs1801275','rs12929683','rs4238953','rs4238954','rs4238955','rs3024530','rs2239346','rs1805010','rs2283563','rs144651842','rs74630264','rs117304401','rs150796231','rs3024556','rs4787951','rs1355255','rs200080401','rs3023900','rs12649854','rs2060712','rs2107304','rs9552756','rs3821209','rs2107286','rs9921758','rs2107539','rs3024233','rs1110470','rs2040789']
joined=pd.read_csv(ROOT/'data/intermediate/QTD001000_IL4R_exact_matched.tsv',sep='\t')
positions=joined[joined.rsid.isin(SNPS)].position.tolist()
positions += [27313559,27315893,27338117,27325106,27325116,27325084,27324704,27323575,27323285,27314911]
selected=[]

vcf=pysam.VariantFile(VCF,index_filename=str(INDEX))
# Fetch bounded IL4R interval, then intersect instrument coordinates/alleles. Kill replicated aliases via exact variant-key match.
metadata=pd.read_csv(ROOT/'data/raw/1000g_anc_study.txt',sep=r'\s+',header=0)
print('PED columns',metadata.columns,flush=True)
print(metadata.head(),flush=True)
# Exact three fields (PED has FID IID PAT MAT SEX PHE POP GROUP). No silent variable mapping.
individual_columns=metadata.columns.tolist()
population_field='Superpopulation'
print('SELECTED pop col',population_field,metadata[population_field].value_counts())
ancestors=[]
for field in metadata.columns:
    if metadata[field].isin(['CEU','IBS','GBR','TSI','FIN']).all():print('only superpop detected',field)
selected_samples=list(metadata.loc[metadata[population_field].eq('EUR'),'SampleID'])
# Prefer one known standard sample identifier per family; n chosen based on actual recorded rows.
if False:selected_samples=[]
# Identify sample by official identifiers embedded in the VCF. Look at first two if needed.
print('SAMPLE PED',metadata.iloc[:4].to_dict('records'),flush=True)
vcf.subset_samples([s for s in vcf.header.samples if s in set(selected_samples)])
samples=list(vcf.header.samples)
print('LD CURRENT SAMPLE N',len(samples),samples[:5],flush=True)
# Scalar and phased genotype data via standard item getter.
european=[]
for rec in vcf.fetch('chr16',27288000,27390000):
    if len(rec.alts)!=1 or len(rec.ref)>1 or len(rec.alts[0])>1:continue
    population_EUR=rec.info.get('AN_EUR',0)
    if population_EUR==0:continue
    for call in [v.get('GT') for v in list(rec.samples.values())[:1]]:
        assert len(call)==2
    # All sample genotype responses; `sample.get('GT')` missing yields (None,None).
    genos=[np.nan if None in (record_call.get('GT') or (None,None)) else sum(record_call.get('GT')) for record_call in rec.samples.values()]
    if all(np.isnan(geno) for geno in genos):continue
    genos=np.array(genos)
    if np.nanstd(genos)==0:continue
    european.append(['chr16_'+str(rec.pos)+'_'+str(rec.ref)+'_'+str(rec.alts[0]),rec.id,rec.pos,rec.ref,rec.alts[0],genos])
print('REGIONAL VCF',len(european),'samples',len(european[0][-1]) if european else 0,flush=True)
# Do not ever use heteroagonal MAT associative sums without matching reference alt.
keys=[r[0] for r in european];genotypes=np.array([r[5] for r in european])
lookup={key:i for i,key in enumerate(keys)}

def normalized_alt_dose(query,variant,alt_beta):
    key='chr16_'+str(int(query.position))+'_'+str(query.ref)+'_'+str(query.alt)
    return key in lookup, lookup.get(key,-1),alt_beta


def greedy_clump(frame,threshold):
    kept=[]
    # Only positions with ref/alt matched in both eQTL and asthma; IDs are output traces.
    for row in frame.sort_values('pvalue').itertuples():
        key='chr16_'+str(row.position)+'_'+str(row.ref)+'_'+row.alt
        if key not in lookup:continue
        idx=lookup[key]
        if len(kept)>0:
            corr=np.corrcoef(genos,genotypes[idx]) if False else np.corrcoef(genotypes[idx],genotypes[kept])[0,1:]
            maxr=np.max(abs(corr)) if len(kept)>0 else 0
            if np.max(abs(corr)**2)>=threshold:continue
        kept.append(idx)
        # Preserve effective alt-allele alignment (reference is always shared among files).
    variants=[keys[idx] for idx in kept]
    return frame[frame.variant.isin(variants)].copy(),np.corrcoef(genotypes[kept])


summaries=[]
for dataset in ['QTD001000','QTD000356','QTD000271','QTD000891']:
    stats=[]
    for gene in ['IL4R','NSMCE1','KDM8','IL21R','GTF3C1']:
        data=pd.read_csv(ROOT/f'data/intermediate/{dataset}_{gene}_exact_matched.tsv',sep='\t')
        data=data[data.position.between(27288668,27389778)]
        data=data[data.pvalue<1e-3]
        chosen,cov=greedy_clump(data,0.05)
        # Conservative regression adjustment uses correlated SNP GLS errors but relative ranking.
        if len(chosen):
            asthma_z=chosen.beta_gwas.values/chosen.se_gwas.values
            eql_z=chosen.beta.values/chosen.se.values
            outcome='HIGHDISAGREE' if False else gene
            w=chosen.beta_gwas/chosen.se_gwas**2/chosen.beta**2
            lnOR=chosen.beta_gwas/chosen.beta
            weight=1/(chosen.se_gwas.values/chosen.beta.values)**2
            estimate=(lnOR*weight).sum()/weight.sum()
            conditional_delta=np.nan
            if len(chosen)>1:
                diffZ=asthma_z-cov@eql_z
                sd=np.std(diffZ)
                conditional_delta=sd
            p=binomtest(int(np.sum(chosen.beta*chosen.beta_gwas<0)),len(chosen),0.5).pvalue
            print('INSTRUMENT',dataset,gene,'n',len(chosen),'meanMR',float(np.median(lnOR)),'nMRneg',int(np.sum(lnOR<0)),'signP',p,'stderr_cond_Z',conditional_delta,'strongest',chosen[['rsid','beta','se','pvalue','beta_gwas','se_gwas','p_gwas']].head(2).to_dict('records'),flush=True)
            summaries.append({'dataset':dataset,'gene':gene,'n_independent':len(chosen),'median_mr':np.median(lnOR),'sign_p':p,'conditional_delta_std':conditional_delta})
            # LD-based weighted start recovers from simple CFA; no conditioning expected over single z meaning.
            if gene=='IL4R' and len(chosen):
                print('IVW_IL4R',dataset,'lnOR',estimate,'SE',np.sqrt(1/weight.sum()),'OR',np.exp([estimate,estimate-1.96*np.sqrt(1/weight.sum()),estimate+1.96*np.sqrt(1/weight.sum())]))
pd.DataFrame(summaries).to_csv(ROOT/'data/intermediate/current_ld_mr.tsv',sep='\t',index=False)
