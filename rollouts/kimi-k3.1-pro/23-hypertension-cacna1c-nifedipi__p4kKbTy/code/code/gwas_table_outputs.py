import gzip,pandas as pd
for n,trait in [(2,4080),(3,4079)]:
 d=pd.read_csv(f'analysis/data/CACNA1C_trait_{n}.raw.tsv',sep='\t');d.loc[d.tstat.abs().idxmax():].head(1).to_csv(f'analysis/outputs/UKBB_trait_{trait}_strongest.tsv',sep='\t',index=False)
 d[d.variant=='12:2519416:C:T'].to_csv(f'analysis/outputs/UKBB_trait_{trait}_commonlead.tsv',sep='\t',index=False)
 print('TRAIT',trait,'rows',len(d),'min_p',d.pval.min(),'strongest',d.loc[d.tstat.abs().idxmax()].to_dict())
