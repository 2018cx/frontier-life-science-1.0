import json,os,gzip,requests
from Bio import SeqIO,Seq
import pandas as pd
from concurrent.futures import ProcessPoolExecutor,as_completed
j=str(SeqIO.read('analysis/data/raw_fusion_target.fa','fasta').seq)
meta=[('control'+str(i),'SRR568'+str(2963+i)) for i in range(1,6)]+[('CML_CP'+str(i),'SRR568'+str(2968+i)) for i in range(1,6)]
# 100 MB compressed files are truncated deliberately; only full records before cutoff used.
def scan(item):
 name,run=item;path=f'analysis/data/raw_fastq/{run}_1.fastq.gz.part'
 if not os.path.exists(path):
  row=json.load(open(f'analysis/data/{run}_ena.json'))[0];url='https://'+row['fastq_ftp'].split(';')[0]
  print('GET',name,run,flush=True)
  with requests.get(url,headers={'Range':'bytes=0-100000000'},timeout=360) as r:
   r.raise_for_status();open(path,'wb').write(r.content)
 n=0;hits=[];truncated=False
 try:
  with gzip.open(path,'rt') as fh:
   for line in fh:
    if line.startswith('@SRR'):
     seq=next(fh).strip();next(fh);qual=next(fh)
     if not qual:truncated=True;break
     n+=1
     if j in seq:
      hits.append(['forward',line.strip(),seq])
     rc=str(Seq.Seq(seq).reverse_complement())
     if j in rc:hits.append(['reverse',line.strip(),seq])
 except EOFError:truncated=True
 out={'name':name,'run':run,'n':n,'hits':hits,'n_hit':len(hits),'truncated':truncated}
 json.dump(out,open(f'analysis/data/{name}_{run}_junction_scan.json','w'))
 print('DONE',out,flush=True)
 return out
if __name__=='__main__':
 rows=[]
 with ProcessPoolExecutor(max_workers=3) as ex:
  futures={ex.submit(scan,x):x for x in meta}
  for f in as_completed(futures):rows.append(f.result())
 pd.DataFrame(rows)[['name','run','n','n_hit','truncated']].to_csv('analysis/data/GSE100026_junction_prefix_scan.csv',index=False)
