import requests,json,gzip,os,time,pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from collections import Counter
j=str(SeqIO.read('analysis/data/raw_fusion_target.fa','fasta').seq).upper()
left=j[:76];right=j[76:]
assert left==str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq).upper()[2978:3054]
assert right==str(SeqIO.read('analysis/data/NM_005157.6.gb','gb').seq).upper()[273:349]
print('VERIFY_LEFT_REFSEQ_AND_RIGHT_REFSEQ',len(left),len(right),flush=True)
# Independent chr38 genomic coordinates match the validated BCR_exon14 block and ABL exon2 first 76nt.
meta={'CP1':'SRR10446448','CP2':'SRR10446449','CP3':'SRR10446450','control1':'SRR10446444'}
MAX_RECORDS=2_000_000
s=requests.Session();out=[]
for name,run in meta.items():
 path=f'analysis/data/raw_fastq/{name}_{run}_1.fastq.gz.part'
 if not os.path.exists(path):
  row=json.load(open(f'analysis/data/{name}_{run}_ena.json'))[0]
  forward='https://'+row['fastq_ftp'].split(';')[0]
  print('START',name,forward,flush=True)
  r=s.get(forward,headers={'Range':'bytes=0-50000000'},timeout=240)
  print('FETCH',name,r.status_code,len(r.content),flush=True)
  open(path,'wb').write(r.content)
 count=Counter();n=0;fullhits=[];last='';first='';truncated=False
 # seed cross left (13 at exon end) + right (13 nt exon start). Full match to left/right if identifiable.
 seed=j[63:89]
 for off in range(58,66):
  seed+=j[off:off+18]+' '+j[off:off+16]
 t=time.time()
 try:
  with gzip.open(path,'rt') as fh:
   while n<MAX_RECORDS:
    h=fh.readline()
    if not h:break
    seq=fh.readline().strip();plus=fh.readline();qual=fh.readline()
    if not qual:truncated=True;break
    n+=1;first=first or h.strip();last=h.strip()
    # detect candidate by kmer nearest center or observed initial 24nt of both.
    for orient,x in [('plus',seq),('minus',str(Seq(seq).reverse_complement()))]:
     if j in x:
      count[orient+'_full']+=1;fullhits.append((name,run,h.strip(),orient,x,len(x)))
     else:
      # seed exact with either parent to shortlist, then look for segments from both parents.
      # 16nt left terminal plus 16nt right terminal; allow insertion offset plus or minus read end.
      for b in range(4,25):
       # chimeric junction take last b upstream and first b downstream in candidate
       ll=j[76-b:76];rr=j[76:76+b]
       lloc=x.find(ll);rloc=x.find(rr)
       if lloc>=0 and rloc>=lloc+len(ll) and rloc-(lloc)==len(j)-2*b:
        count[orient+f'_cross_anchor_b{b}']+=1
        cand=x[lloc:rloc+len(rr)]
        if cand==j:count[orient+'_full']+=1;fullhits.append((name,run,h.strip(),orient,x,len(x)))
 except EOFError:truncated=True
 print('RESULT',name,run,n,'counts',dict(count),'truncated',truncated,'elapsed',time.time()-t,flush=True)
 print('HITS',fullhits[:10],flush=True)
 out.append({'sample':name,'run':run,'nreads':n,'compressed_MB':os.path.getsize(path)/1e6,'counts':dict(count),'truncated':truncated,'hits':fullhits})
json.dump(out,open('analysis/data/primary_fusion_scan.json','w'),indent=2)
print(pd.DataFrame(out)[['sample','nreads','counts','truncated']].to_string(index=False))
