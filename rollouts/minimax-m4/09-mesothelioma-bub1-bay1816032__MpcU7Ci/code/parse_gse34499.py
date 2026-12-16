import gzip,glob,os,json,math
import pandas as pd
rows=[]
for f in sorted(glob.glob('/app/analysis/gse34499_raw/GSM850*.txt.gz')):
    sid=os.path.basename(f).split('.')[0]
    header=None
    with gzip.open(f,'rt',errors='replace') as h:
        for line in h:
            if line.startswith('FEATURES\t'):
                header=line.rstrip('\n').split('\t'); continue
            if header and line.startswith('DATA\t'):
                vals=line.rstrip('\n').split('\t')
                if len(vals)<len(header): vals += ['']*(len(header)-len(vals))
                d=dict(zip(header,vals))
                if d.get('ProbeName') in ('A_23_P124417','A_23_P163481'):
                    def fl(x):
                        try:return float(x)
                        except:return float('nan')
                    g=fl(d.get('gProcessedSignal')); r=fl(d.get('rProcessedSignal')); lr=fl(d.get('LogRatio'))
                    rows.append(dict(sample=sid,probe=d.get('ProbeName'),gene=d.get('GeneName'),
                        systematic=d.get('SystematicName'),log_ratio_agilent=lr,pvalue_logratio=fl(d.get('PValueLogRatio')),
                        g_processed=g,r_processed=r,log2_mpm_vs_normal=math.log2(r/g) if g>0 and r>0 else float('nan'),
                        log2_from_agilent=lr*math.log2(10),control_type=d.get('ControlType'),
                        g_found=d.get('gIsFound'),r_found=d.get('rIsFound')))
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/gse34499_bub1_probe.csv',index=False)
print(df.to_string(index=False))
for gene,sub in df.groupby('gene'):
    x=sub.log2_mpm_vs_normal.dropna()
    from scipy import stats
    print('\n',gene,'n',len(x),'mean',x.mean(),'median',x.median(),'sd',x.std(ddof=1),'positive',int((x>0).sum()))
    print('one-sample t',stats.ttest_1samp(x,0))
    print('wilcoxon',stats.wilcoxon(x))
    print('binom positive',stats.binomtest(int((x>0).sum()),len(x),0.5))
    print('mean CI',stats.t.interval(0.95,len(x)-1,loc=x.mean(),scale=stats.sem(x)))
