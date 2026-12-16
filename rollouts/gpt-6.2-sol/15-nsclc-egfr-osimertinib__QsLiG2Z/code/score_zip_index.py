from concurrent.futures import ThreadPoolExecutor
import requests,struct,re,time, pathlib
p=pathlib.Path('data/raw'); names=['https://cog.sanger.ac.uk/cmp/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip','https://cmp.cog.sanger.ac.uk/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip','https://cog.sanger.ac.uk/cmp/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_latest.csv.gz']
def f(u):
 try:
  a=requests.get(u,headers={'Range':'bytes=-65536'},timeout=20);print(u,a.status_code,a.headers.get('Content-Range'),len(a.content),flush=True);d=a.content;i=d.rfind(b'PK\x05\x06');print(struct.unpack_from('<4s4H2LH',d,i),re.findall(rb'[\w. -]+\.(?:csv|txt|tsv|xlsx|gz)',d)[-30:],flush=True) if i>=0 else None
 except Exception as e:print(repr(e),flush=True)
with ThreadPoolExecutor() as e:list(e.map(f,names))
