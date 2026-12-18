import csv, gzip, json, math, os
import pysam
import pandas as pd

REGIONS = {
    'CALCA': {'chrom': '11', 'start': 14966668-500000, 'end': 14972354+500000},
    'CALCRL': {'chrom': '2', 'start': 187343129-500000, 'end': 187448460+500000},
}
FINN_URL='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_G6_MIGRAINE.gz'
UKB_PATH='/app/analysis/gwas/GCST90077745_buildGRCh38.tsv.gz'

# FinnGen cis rows were extracted from the remote indexed file in the prior run.
fin_df=pd.read_csv('/app/analysis/gwas/finngen_regions.tsv.gz',sep='\t')

# UKB: the small GWAS file is downloaded locally; retain GRCh38 matching positions.
uk=[]
with gzip.open(UKB_PATH,'rt') as fh:
    reader=csv.DictReader(fh,delimiter='\t')
    for x in reader:
        try: chrom=x['chromosome']; pos=int(x['base_pair_location'])
        except (ValueError,KeyError): continue
        for gene,r in REGIONS.items():
            if chrom==r['chrom'] and r['start']<=pos<=r['end']:
                # beta is log(OR), matching FinnGen's log-odds scale.
                beta=math.log(float(x['odds_ratio']))
                uk.append(dict(study='UKB_GCST90077745',locus=gene,chrom=chrom,pos=pos,
                    ref=x['other_allele'],alt=x['effect_allele'],rsid=x['Name'],
                    p=float(x['p_value']),beta=beta,se=float(x['standard_error']),
                    af=float(x['effect_allele_frequency'])))
                break
uk_df=pd.DataFrame(uk)
uk_df.to_csv('/app/analysis/gwas/ukb_regions.tsv.gz',sep='\t',index=False,compression='gzip')

summary={}
for study,df in [('FinnGen',fin_df),('UKB',uk_df)]:
    summary[study]={}
    for gene in REGIONS:
        d=df[df.locus==gene].copy()
        d=d[(d.p>0)&(d.se>0)&d.beta.notna()]
        top=d.loc[d.p.idxmin()]
        gws=d[d.p<5e-8]
        summary[study][gene]={'n_variants':int(len(d)),'n_gws':int(len(gws)),
            'top':{k:(float(v) if isinstance(v,(float,int)) and k in ['p','beta','se','af'] else v)
                   for k,v in top.items()}}
print(json.dumps(summary,indent=2,default=lambda o:o.item()))
with open('/app/analysis/gwas/extraction_summary.json','w') as f: json.dump(summary,f,indent=2,default=lambda o:o.item())
