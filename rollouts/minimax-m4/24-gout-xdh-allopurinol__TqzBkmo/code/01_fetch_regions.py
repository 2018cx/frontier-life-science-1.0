"""Fetch the XDH cis window (GRCh38) from three summary-statistics sources."""
import sys, os, time
sys.path.insert(0, '/app/analysis')
from tabix_http import TabixHTTP
import pandas as pd

CHR, START, END = '2', 31000000, 32000000
OUT = '/app/analysis/tables'

SOURCES = {
    'panukbb_urate': dict(
        url='https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/biomarkers-30880-both_sexes-irnt.tsv.bgz',
        header=['chr','pos','ref','alt','af_meta','beta_meta','se_meta','neglog10_pval_meta','neglog10_pval_heterogeneity',
                'af_AFR','af_AMR','af_CSA','af_EAS','af_EUR','af_MID','beta_AFR','beta_AMR','beta_CSA','beta_EAS','beta_EUR','beta_MID',
                'se_AFR','se_AMR','se_CSA','se_EAS','se_EUR','se_MID','neglog10_pval_AFR','neglog10_pval_AMR','neglog10_pval_CSA',
                'neglog10_pval_EAS','neglog10_pval_EUR','neglog10_pval_MID','low_confidence_AFR','low_confidence_AMR','low_confidence_CSA',
                'low_confidence_EAS','low_confidence_EUR','low_confidence_MID'], chrom='2'),
    'finngen_M13_GOUT': dict(
        url='https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_M13_GOUT.gz',
        header=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls'], chrom='2'),
    'finngen_GOUT_STRICT': dict(
        url='https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_GOUT_STRICT.gz',
        header=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls'], chrom='2'),
    'finngen_GOUT_NOS': dict(
        url='https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_GOUT_NOS.gz',
        header=['#chrom','pos','ref','alt','rsids','nearest_genes','pval','mlogp','beta','sebeta','af_alt','af_alt_cases','af_alt_controls'], chrom='2'),
}

for name, cfg in SOURCES.items():
    path = f'{OUT}/region_{name}_chr2_31-32Mb.tsv'
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(name, 'cached', flush=True); continue
    t = time.time()
    tb = TabixHTTP(cfg['url'])
    lines = tb.fetch(cfg['chrom'], START, END)
    rows = [l.split('\t') for l in lines]
    ncol = max(len(r) for r in rows)
    hdr = cfg['header'][:ncol] + [f'col{i}' for i in range(len(cfg['header']), ncol)]
    df = pd.DataFrame([r + [''] * (ncol - len(r)) for r in rows], columns=hdr)
    df.to_csv(path, sep='\t', index=False)
    print(f'{name}: {len(df)} variants in {time.time()-t:.1f}s -> {path}', flush=True)
    print(df.head(2).to_string(), flush=True)
