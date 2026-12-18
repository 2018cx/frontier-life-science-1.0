import requests,time
from pathlib import Path
base=Path('/app/data/depmap');base.mkdir(parents=True,exist_ok=True)
ids={46489063:('CRISPRGeneEffect.csv',419330454),46489741:('OmicsAbsoluteCNGene.csv',141912994),46490878:('OmicsExpressionProteinCodingGenesTPMLogp1.csv',460868099),46486180:('AchillesCommonEssentialControls.csv',17020),46486201:('AchillesNonessentialControls.csv',11492),46489597:('CRISPRInferredCommonEssentials.csv',27964),46489624:('CRISPRScreenMap.csv',35507),46489627:('HumagneGuideMap.csv',5935569),46489633:('HumagneRawReadcounts.csv',101423128),46500415:('README.txt',37597)}
for fid,(name,expected) in ids.items():
 p=base/name
 n=0
 while not(p.exists() and p.stat().st_size==expected) and n<250:
  n+=1;size=p.stat().st_size if p.exists() else 0
  start=size;stop=min(start+1024*1024-1,expected-1)
  h={'Range':f'bytes={start}-{stop}'}
  print(name,time.strftime('%T'),'start',start,'range_end',stop,'attempt',n,flush=True)
  try:
   r=requests.get(f'https://ndownloader.figshare.com/files/{fid}',headers=h,timeout=(20,60))
   print('HTTP',r.status_code,len(r.content),r.headers.get('Content-Range'),flush=True)
   if r.status_code==200 and start>0:print('range unsupported',flush=True);break
   if r.status_code==206 and len(r.content)==int(r.headers['Content-Range'].split()[1].split('/')[0].split('-')[1])-start+1:
    with open(p,'ab') as f:f.write(r.content)
   elif r.status_code==200 and len(r.content)==expected:p.write_bytes(r.content)
   else:print('retry invalid response',flush=True);time.sleep(.2)
  except Exception as e:print('retry',repr(e),flush=True);time.sleep(.2)
 print('STATUS',name,p.stat().st_size if p.exists() else 0,expected,flush=True)
