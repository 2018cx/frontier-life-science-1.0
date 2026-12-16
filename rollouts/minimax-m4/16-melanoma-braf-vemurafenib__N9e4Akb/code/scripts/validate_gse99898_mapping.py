from pathlib import Path
import pandas as pd,numpy as np
text=Path('/app/analysis/data/GSE99898_all.soft').read_text(errors='replace')
raw=pd.read_csv('/app/analysis/data/GSE99898_Non-normalized_data.txt.gz',sep='\t',encoding='latin1',dtype=str)
order=pd.read_json('/app/analysis/outputs/GSE99898_sample_metadata.json').gsm.tolist()
sample_cols=[f'SAMPLE {i}' for i in range(1,39)]
for c in sample_cols:raw[c]=pd.to_numeric(raw[c],errors='coerce')
raw=raw.dropna(subset=sample_cols).copy()
print(raw.shape,'dropped malformed rows',47325-len(raw))
def gsm_table(gsm):
 s=text.index(f'^SAMPLE = {gsm}');e=text.find('^SAMPLE = ',s+1)
 block=text[s:e]
 a=block.index('!sample_table_begin')+len('!sample_table_begin');b=block.index('!sample_table_end')
 rows=[l.split('\t') for l in block[a:b].strip().splitlines()]
 return pd.DataFrame(rows[1:],columns=rows[0]).set_index('ID_REF')['VALUE'].astype(float)
for gsm in ['GSM2663924','GSM2663925','GSM2663940','GSM2663961']:
 i=order.index(gsm)+1
 norm=gsm_table(gsm)
 vals=[]
 for j in range(1,39):
  x=raw.set_index('ID_REF')[f'SAMPLE {j}'].reindex(norm.index)
  ok=x.notna()&norm.notna()
  vals.append(np.corrcoef(np.log2(x[ok]+1),norm[ok])[0,1])
 best=np.argsort(vals)[::-1][:3]+1
 print(gsm,'expected sample',i,'best',best.tolist(),'r',[round(float(vals[k-1]),5) for k in best])
