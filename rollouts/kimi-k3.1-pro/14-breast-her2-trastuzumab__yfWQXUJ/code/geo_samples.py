import requests,json,time
from pathlib import Path
for acc,a,b in [('GSE114082',3132496,3132529),('GSE158969',4816746,4816774),('GSE121105',3426212,3426232)]:
 all=[]
 for x in range(a,b+1):
  gsm='GSM'+str(x)
  r=requests.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':gsm,'targ':'self','form':'text','view':'full'},timeout=60)
  p=Path('/app/data/geo')/(gsm+'_full.soft');p.write_bytes(r.content)
  lines=[l for l in r.text.splitlines() if any(s in l for s in ['Sample_title','Sample_source_name_ch1','Sample_characteristics_ch1','Sample_supplementary_file','Sample_library_strategy','Sample_data_processing'])]
  print(acc,gsm,' | '.join(lines),flush=True)
  time.sleep(.35)
