import json,pathlib,urllib.request,concurrent.futures
root=pathlib.Path('/app/data/raw/prism24q2');root.mkdir(parents=True,exist_ok=True)
j=json.load(open('/app/data/raw/figshare_repurposing24q2.json'))
wanted=['README.txt','Repurposing_Public_24Q2_Readme.txt','Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv','Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv','Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv','Repurposing_Public_24Q2_LFC_COLLAPSED.csv','Repurposing_Public_24Q2_Treatment_Meta_Data.csv','Repurposing_Public_24Q2_QC_table.csv']
files=[f for f in j['files'] if f['name'] in wanted]
def get(f):
 p=root/f['name']
 if p.exists() and p.stat().st_size==f['size']: print('exists',f['name'],flush=True);return
 with urllib.request.urlopen(f['download_url'],timeout=180) as r, open(p,'wb') as w:
  while c:=r.read(1024*1024):w.write(c)
 print(f['name'],p.stat().st_size,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:list(ex.map(get,files))
