import pybigtools, numpy as np,pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
D=Path('/app/data/raw'); T=Path('/app/analysis/tables');
tracks={'V1':'pSer2PolII-DMSO-1','V2':'pSer2PolII-DMSO-2','P1':'pSer2PolII-GSK-1','P2':'pSer2PolII-GSK-2','Vin':'2-percent-input-DMSO','Pin':'2-percent-input-GSK'}
sel=['ESR1','E2F1','MKI67','PCNA','PRMT5','WDR77','RB1','MTAP','GAPDH','ACTB','RPLP0','TBP','GUSB','POLR2A']; ref=pd.read_csv(D/'refseqInfo.gz',sep='\t',header=None,usecols=[1,2,3,4,5,12],names=['acc','chr','strand','start','end','gene']);ref=ref[ref.gene.isin(sel)&ref.acc.str.startswith('NM_')&ref.chr.str.match(r'^chr([1-9][0-9]?|X)$')].assign(length=lambda x:x.end-x.start).sort_values('length',ascending=False).drop_duplicates('gene');
def get(z):
 i,(k,v)=z; gsm=f'GSM{7548835+i}'; base=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7548nnn/{gsm}/suppl/{gsm}_{v}.bw'; h=pybigtools.open(base); s=h.info()['summary']['mean']; out={};print(k,'track mean',s,flush=True)
 for row in ref.itertuples():
  try:
   a=h.values(row.chr,row.start,row.end,bins=1,summary='mean',uncovered=0,fillna=0)[0];out[row.gene]=a/s
  except Exception as e: print(k,row.gene,str(e)[:160],flush=True)
 return k,out
with ThreadPoolExecutor(6) as e: d=pd.DataFrame(dict(e.map(get,enumerate(tracks.items()))));
q=d.join(ref.set_index('gene')[['chr','start','end']]);q['V_enr']=q[['V1','V2']].mean(axis=1)/q.Vin;q['P_enr']=q[['P1','P2']].mean(axis=1)/q.Pin;q['log2_enr_ratio']=np.log2(q.P_enr/q.V_enr);q.to_csv(T/'drug_pol2_chip.csv');print(q.round(3).to_string())
