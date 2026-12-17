import gzip,csv,glob,os,pandas as pd
wanted=['HRH1','HRH2','HRH3','HRH4','PECAM1','VWF','TRPV1','SCN10A','TAC1','CALCA','HDC','HNMT']
out=[]
for f in sorted(glob.glob('/app/analysis/GSM627689*_humanEC.csv.gz')):
 with gzip.open(f,'rt') as z:
  rd=csv.reader(z); h=next(rd); n=len(h)-1; fn=os.path.basename(f)
  for r in rd:
   gene=r[0].strip('"') if r else ''
   if gene in wanted:
    x=[float(v or 0) for v in r[1:]]
    out.append({'sample':fn,'gene':gene,'n_cells':n,'detected':sum(v>0 for v in x),'fraction_detected':sum(v>0 for v in x)/n,'sum_normalized':sum(x),'median_nonzero':sorted(v for v in x if v>0)[len([v for v in x if v>0])//2-1] if sum(v>0 for v in x)%2==0 and sum(v>0 for v in x)>0 else (sorted(v for v in x if v>0)[len([v for v in x if v>0])//2] if sum(v>0 for v in x)>0 else 0)})
pd.DataFrame(out).to_csv('/app/analysis/GSE207086_humanEC_targeted.tsv',sep='\t',index=False)
print(pd.DataFrame(out).to_string(index=False))
