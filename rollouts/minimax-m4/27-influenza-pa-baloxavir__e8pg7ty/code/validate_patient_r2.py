import gzip,glob,os,json
from collections import Counter
from Bio.Seq import Seq
comp=str.maketrans('ACGTN','TGCAN')
def rc(s):return s.translate(comp)[::-1]
contexts={'H1':[('GCTGCA','TGCACACA')],'H3':[('GCAGCA','TGCACT'),('GCAGCA','TGCACAC'),('GCCGCA','TGCACT'),('GCCGCA','TGCACAC')]}
def probes(ctx):
 d={}
 for L,R in ctx:
  for i in range(64):
   cod=''.join('ACGT'[(i//(4**k))%4] for k in (2,1,0));aa=str(Seq(cod).translate());p=L+cod+R
   d.setdefault(p,set()).add(aa);d.setdefault(rc(p),set()).add(aa)
 return d
meta={r['run_accession']:r for r in json.load(open('ena/metadata/PRJNA573567_read_runs.json'))}
rows=[]
for f in sorted(glob.glob('ena/PRJNA573567/fastq_r2_selected/*_2.fastq.gz')):
 if os.path.getsize(f)==0:continue
 run=os.path.basename(f).split('_')[0];typ='H1' if 'H1N1' in meta[run]['experiment_title'] else 'H3';d=probes(contexts[typ]);k=17 if typ=='H1' else 15;c=Counter();n=0
 with gzip.open(f,'rt') as fh:
  for i,l in enumerate(fh):
   if i%4!=1:continue
   s=l.strip().upper();n+=1;hits=set()
   for j in range(len(s)-k+1):
    a=d.get(s[j:j+k])
    if a:hits|=a
   if len(hits)==1:c[next(iter(hits))]+=1
 pos=sum(c.values());rows.append(dict(run=run,mate='R2',subtype=typ,total_reads=n,probe_positive=pos,I_fraction=c['I']/pos if pos else None,alt_calls=';'.join(f'{a}:{v}' for a,v in sorted(c.items()) if a!='I')))
import pandas as pd
x=pd.DataFrame(rows);print(x.to_string(index=False));x.to_csv('ena/PRJNA573567/i38_r2_validation.tsv',sep='\t',index=False)
