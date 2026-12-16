#!/usr/bin/env python3
import pandas as pd, numpy as np, json, scipy.stats as st
root='/app/analysis/data/'
out={}
for trait in ['SBP','DBP','PP']:
    p=root+f'gwas_CACNA1C_{trait}_hg19.tsv'
    first=open(p).readline().split()[0]
    names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
    df=pd.read_csv(p,sep=r'\s+',header=0 if first=='MarkerName' else None,names=None if first=='MarkerName' else names)
    parts=df.MarkerName.str.split(':',expand=True)
    df['CHR']=parts[0].astype(int); df['POS']=parts[1].astype(int); df['TYPE']=parts[2]
    df=df.replace([np.inf,-np.inf],np.nan).dropna(subset=['Effect','StdErr','P'])
    df=df[df.StdErr>0]
    lead=df.loc[df.P.idxmin()]
    sig=df[df.P<5e-8]
    # Wakefield approximate Bayes factors, prior SD 0.4 mmHg (sensitivity also 0.15 and 1.0)
    def abf(beta,se,w):
        v=se**2; r=w**2
        return 0.5*np.log(v/(v+r)) + 0.5*beta**2*r/(v*(v+r))
    res={'n_variants':len(df),'n_indels':int((df.TYPE=='INDEL').sum()),'lead':lead.to_dict(),'n_p5e8':len(sig),'min_p':float(df.P.min())}
    for w in [0.15,0.4,1.0]:
        z=df.Effect/df.StdErr
        logabf=abf(df.Effect.values,df.StdErr.values,w)
        # normalized posterior, common prior on each variant; this is a locus-cis credible set, not a fine-mapping model
        post=np.exp(logabf-np.max(logabf)); post/=post.sum()
        order=np.argsort(-post); cs=[]; cum=0
        for i in order:
            cs.append(i); cum+=post[i]
            if cum>=0.95: break
        res[f'cs95_w{w}']={'n':len(cs),'positions':sorted(df.iloc[cs].POS.astype(int).tolist()),'variants':df.iloc[cs].MarkerName.tolist(),'posterior_sum':float(cum)}
        res[f'lead_abf_w{w}']=float(logabf[df.index.get_loc(lead.name)])
    out[trait]=res
    print('\n',trait,'n',len(df),'lead',lead.MarkerName,'effect',lead.Effect,'se',lead.StdErr,'p',lead.P,'N',lead.TotalSampleSize,'n p<5e-8',len(sig))
    for w in [0.15,0.4,1.0]: print(' w',w,'95% set n',res[f'cs95_w{w}']['n'],'range',min(res[f'cs95_w{w}']['positions']),max(res[f'cs95_w{w}']['positions']))
json.dump(out,open('/app/analysis/results/gwas_locus_summary.json','w'),indent=1)
