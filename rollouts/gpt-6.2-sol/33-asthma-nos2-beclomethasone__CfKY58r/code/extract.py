"""Extract uniquely labeled probes and deposited sample values from GEO family SOFT."""
from pathlib import Path
import csv,re
import pandas as pd
root=Path('/app/data/raw')
sets={'GSE4302':'matrix_query.txt', 'GSE43696':'GSE43696.soft','GSE67472':'GSE67472.soft','GSE41904':'GSE41904.soft'}
human={'NOS1':4842,'NOS2':4843,'NOS3':4846,'POSTN':10631,'CLCA1':1179,'SERPINB2':5055,'RPLP0':6175,'GAPDH':2597,'KRT5':3852,'FOXJ1':2302,'SCGB1A1':7356,'FKBP5':2289,'TSC22D3':1831}
fish=set('nos1 nos2a nos2b fkbp5 tsc22d3 il1b cxcl8a cxcl8b mmp9 rplp0'.split())
def extract(g,n):
 probes={}; rows=[]; sample=None
 with (root/n).open(encoding='utf8',errors='replace') as h:
  for line in h:
   if line.startswith('!platform_table_begin'):
    header=next(h).rstrip('\r\n').split('\t'); ix={k:i for i,k in enumerate(header)}
    for line in h:
     if line.startswith('!platform_table_end'):break
     s=line.rstrip('\r\n').split('\t'); sym=None
     if g=='GSE67472':
      sym=next((k for k,v in human.items() if s[0]==f'{v}_at' and s[1]==str(v)),None)
     else:
      col=next(k for k in ('Gene Symbol','GENE_SYMBOL','Symbol','GeneName') if k in ix)
      name=s[ix[col]].strip()
      if name in (human if g not in {'GSE69444','GSE41904'} else fish):sym=name
     if sym: probes[s[0]]=sym
   if line.startswith('^SAMPLE = '):sample={'gsm':line.split(' = ',1)[1].strip()}
   if sample is not None and line.startswith(('!Sample_title = ','!Sample_source_name_ch1 = ','!Sample_characteristics_ch1 = ')):
    k,v=line.split(' = ',1);v=v.strip()
    if k=='!Sample_characteristics_ch1' and ': ' in v:k,v=v.split(': ',1)
    sample[k]=v
   if line.startswith('!sample_table_begin'):
    fields=next(h).strip().split('\t'); vals={}; det={}
    for line in h:
     if line.startswith('!sample_table_end'):break
     fields_=line.split('\t',2); p=fields_[0]
     if p not in probes:continue
     try:vals[p]=float(fields_[1])
     except (ValueError,IndexError):continue
     if len(fields_)>2 and fields[-1]=='Detection Pval':det[p]=float(fields_[2])
    rows.append(dict(sample,**vals,**{f'det_{p}':v for p,v in det.items()}))
 frame=pd.DataFrame(rows); frame.to_csv(f'/app/analysis/tables/{g}_samples.tsv',sep='\t',index=False)
 pd.DataFrame(list(probes.items()),columns=['probe','symbol']).to_csv(f'/app/analysis/tables/{g}_mapping.tsv',sep='\t',index=False)
 meta=[c for c in frame if c not in probes and not c.startswith('det_')]; print(g,len(frame),{k:frame[k].value_counts().to_dict() for k in meta if k not in {'gsm','!Sample_title','age'}},'target probes',[(k,v,int(frame[k].notna().sum()) if k in frame else 0) for k,v in probes.items() if v.upper().startswith('NOS')]);
if __name__=='__main__':
 for g,n in sets.items():extract(g,n)
