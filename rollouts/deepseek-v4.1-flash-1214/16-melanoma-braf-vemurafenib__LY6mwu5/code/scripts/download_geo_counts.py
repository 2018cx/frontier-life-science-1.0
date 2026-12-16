import os,subprocess,concurrent.futures,time
sel=set(['GSM5683468','GSM5683469','GSM5683470','GSM5683471','GSM5683484','GSM5683485','GSM5683486','GSM5683487','GSM5683491','GSM5683492','GSM5683493','GSM5683494','GSM5683496','GSM5683497','GSM5683498','GSM5683499'])
items=[]
for line in open('/app/analysis/data/GSE188469_filelist.txt'):
 z=line.strip().split('\t')
 if len(z)>2 and z[1][:10] in sel:
  gsm=z[1][:10];f=z[1];url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5683nnn/{gsm}/suppl/{f}';out='/app/analysis/data/'+f;items.append((url,out))
def one(x):
 u,o=x
 for a in range(6):
  r=subprocess.run(['curl','--fail','--silent','--show-error','--max-time','180','--resolve','ftp.ncbi.nlm.nih.gov:443:130.14.250.12','-o',o,u])
  if r.returncode==0 and os.path.getsize(o)>100000:return o
  time.sleep(2**a)
 raise RuntimeError(o)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 for i,f in enumerate(concurrent.futures.as_completed([ex.submit(one,x) for x in items]),1):
  print(i,f.result(),flush=True)
