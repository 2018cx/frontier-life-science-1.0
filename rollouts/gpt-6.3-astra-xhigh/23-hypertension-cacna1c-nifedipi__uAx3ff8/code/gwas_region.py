"""Extract CACNA1C regional blood pressure summary statistics from indexed Pan-UKB files."""
import csv, gzip, io, json, pathlib, requests, pysam
BASE='https://pan-ukb-us-east-1.s3.amazonaws.com/'
ROOT=pathlib.Path('/app/analysis/data'); OUT=pathlib.Path('/app/analysis/results')
REGION=('12', 2079952, 2802108) # Ensembl GRCh37 CACNA1C locus
TRAITS={
 'SBP':'continuous-SBP-both_sexes-combined_medadj_raw.tsv.bgz',
 'DBP':'continuous-DBP-both_sexes-combined_medadj_raw.tsv.bgz'}
for trait,name in TRAITS.items():
    ix=ROOT/(name+'.tbi')
    if not ix.exists():
        r=requests.get(BASE+'sumstats_flat_files_tabix/'+name+'.tbi',timeout=60); r.raise_for_status(); ix.write_bytes(r.content)
    tb=pysam.TabixFile(BASE+'sumstats_flat_files/'+name,index=str(ix))
    cols=['chr','pos','ref','alt','af_meta_hq','beta_meta_hq','se_meta_hq','neglog10_pval_meta_hq','neglog10_pval_heterogeneity_hq','af_meta','beta_meta','se_meta','neglog10_pval_meta','neglog10_pval_heterogeneity']
    rows=[]
    for line in tb.fetch(*REGION):
        f=line.rstrip('\n').split('\t')
        d=dict(zip(cols,f))
        if d['neglog10_pval_meta_hq'] not in ('NA','nan',''):
            rows.append({k:(float(v) if k in cols[4:] and v not in ('NA','nan','') else
                            (None if k in cols[4:] else v)) for k,v in d.items()})
    rows.sort(key=lambda r:r['neglog10_pval_meta_hq'],reverse=True)
    with (OUT/f'{trait}_CACNA1C_all.tsv').open('w') as fh:
        fh.write('\t'.join(cols)+'\n')
        for r in rows:
            fh.write('\t'.join('NA' if r[k] is None else str(r[k]) for k in cols)+'\n')
    out={'trait':trait,'file':name,'region_grch37':REGION,'n_variants':len(rows),'n_p_lt_5e8':sum(r['neglog10_pval_meta_hq']>=-__import__('math').log10(5e-8) for r in rows),'top_variants':rows[:10]}
    (OUT/f'{trait}_CACNA1C.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'trait':trait,'n_variants':len(rows),'n_p_lt_5e8':out['n_p_lt_5e8'],'top_variants':rows[:5]},indent=2))
