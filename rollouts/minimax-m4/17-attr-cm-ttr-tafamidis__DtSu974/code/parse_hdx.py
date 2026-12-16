import pandas as pd, numpy as np, re, os, json
files={'WT':'/app/data/raw/pride/PXD071902_wt.xlsx','V30M':'/app/data/raw/pride/PXD071902_v30m.xlsx','V122I':'/app/data/raw/pride/PXD071902_v122i.xlsx'}
times=['30s','150s','900s','5400s','14400s']
starts=[7,13,19,25,31,37,43,49,55,61]
rows=[]
for var,f in files.items():
 raw=pd.read_excel(f,header=None)
 # row 1 is header
 for i in range(2,len(raw)):
  r=raw.iloc[i]
  state=r.iloc[0]
  if pd.isna(state): continue
  for ti,t in enumerate(times):
   for rep,ci in enumerate([starts[2*ti],starts[2*ti+1]],1):
    rows.append({'variant':var,'state':str(state),'start':r.iloc[1],'end':r.iloc[2],'sequence':r.iloc[3],'search_rt':r.iloc[4],'charge':r.iloc[5],'maxD':r.iloc[6],'time':t,'replicate':rep,'start_rt':r.iloc[ci],'end_rt':r.iloc[ci+1],'D':r.iloc[ci+2],'pctD':r.iloc[ci+3],'score':r.iloc[ci+4],'conf':r.iloc[ci+5]})
df=pd.DataFrame(rows)
for c in ['start','end','charge','maxD','D','pctD','score']:
 df[c]=pd.to_numeric(df[c],errors='coerce')
df.to_csv('/app/analysis/tables/hdx_long.tsv',sep='\t',index=False)
print('rows',df.shape,'states',df.groupby(['variant','state']).size())
print('conf',df.conf.value_counts(dropna=False))
print('missing D',df.D.isna().mean())
# summary per state/time using peptide-charge rows, high/medium only
q=df[df.conf.isin(['High','Medium'])].copy()
s=q.groupby(['variant','state','time','replicate']).agg(n=('D','size'),meanD=('D','mean'),medianD=('D','median'),mean_pctD=('pctD','mean'),n_nonnull=('D','count')).reset_index()
s.to_csv('/app/analysis/tables/hdx_state_time_summary.tsv',sep='\t',index=False)
print(s.to_string(index=False))
