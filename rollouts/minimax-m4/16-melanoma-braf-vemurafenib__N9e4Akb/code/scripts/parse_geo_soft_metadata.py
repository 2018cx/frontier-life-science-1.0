import sys,re,os,json
from pathlib import Path
acc=sys.argv[1]
text=Path(f'/app/analysis/data/{acc}_all.soft').read_text(errors='replace')
samples=[];cur=None;in_table=False
for line in text.splitlines():
    if line.startswith('^SAMPLE = '):
        if cur:samples.append(cur)
        cur={'gsm':line.split('=',1)[1].strip(),'characteristics':{}};in_table=False
    elif cur is not None:
        if line.startswith('!sample_table_begin'):in_table=True
        if in_table:continue
        if line.startswith('!Sample_title = '):cur['title']=line.split('=',1)[1].strip()
        elif line.startswith('!Sample_source_name_ch1 = '):cur['source']=line.split('=',1)[1].strip()
        elif line.startswith('!Sample_characteristics_ch1 = '):
            v=line.split('=',1)[1].strip()
            if ': ' in v:
                k,val=v.split(': ',1);cur['characteristics'][k]=val
        elif line.startswith('!Sample_treatment_protocol_ch1 = '):cur['treatment_protocol']=line.split('=',1)[1].strip()
        elif line.startswith('!Sample_supplementary_file_1 = '):cur['file_url']=line.split('=',1)[1].strip()
if cur:samples.append(cur)
for s in samples:
    c=s['characteristics']
    s['cell_line']=c.get('cell line')
    s['genotype']=c.get('genotype')
    s['treatment']=c.get('treatment')
    s['cell_type']=c.get('cell type')
    s['tissue']=c.get('tissue')
    m=re.search(r'for (\d+)\s*h',str(s.get('treatment') or ''),re.I)
    s['hours']=int(m.group(1)) if m else None
    treatment=str(s.get('treatment') or '')
    s['condition']='DMSO' if treatment.startswith('DMSO') else ('vemurafenib' if 'PLX4032' in treatment or 'vemurafenib' in treatment.lower() else ('untreated' if treatment=='untreated' else 'other'))
    if s.get('file_url') and s['file_url']!='NONE':
        s['file_name']=os.path.basename(s['file_url'])
Path(f'/app/analysis/outputs/{acc}_sample_metadata.json').write_text(json.dumps(samples,indent=1))
import pandas as pd
pd.DataFrame(samples).drop(columns=['characteristics']).to_csv(f'/app/analysis/outputs/{acc}_sample_metadata.tsv',sep='\t',index=False)
print('samples',len(samples))
cols=['gsm','title','cell_line','genotype','treatment','hours','condition','file_name']
table=pd.DataFrame(samples).reindex(columns=cols)
print(table.to_string(index=False))
