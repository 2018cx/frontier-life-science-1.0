import json,re,pandas as pd
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json'));rows=[]
for s in samples:
 title=s['!Sample_title'][0];desc=s.get('!Sample_description',[]);lib=[d for d in desc if not d.startswith('Library name:')][-1];m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title);cell,day,trt,rep=m.groups();trt=trt.replace(' TTR Fibrils','').replace('TTR Fibrils','').replace(' TTR Fibril','').replace('TTR Fibril','').strip();pm=re.search(r'_p(\d+)_',lib)
 rows.append({'gsm':s['gsm'],'library':lib,'cell':cell,'day':int(day),'treatment':trt,'replicate':int(rep),'passage':'p'+pm.group(1)})
pd.DataFrame(rows).to_csv('/app/analysis/tables/GSE294021_metadata.tsv',sep='\t',index=False);d=pd.DataFrame(rows);print(pd.crosstab([d.cell,d.treatment],d.passage))
