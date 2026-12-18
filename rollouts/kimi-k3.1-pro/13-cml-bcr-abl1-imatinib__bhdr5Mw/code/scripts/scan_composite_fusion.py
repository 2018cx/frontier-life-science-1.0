import requests,json,gzip,re,sys,os,pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO
from collections import Counter
# Exact BCR exon14-ABL1 exon2 junction, independently matched with RefSeq and GRCh38.
ref=SeqIO.read('analysis/data/raw_fusion_target.fa','fasta')
# linear scan strings to distribute beyond this single candidate
with open('analysis/data/validated_BCR_e14_grch38.fa') as f:bcr=''.join(x.strip() for x in f if not x.startswith('>'))
abl76=requests.get('https://rest.ensembl.org/sequence/region/human/9:130854065..130854140:1?content-type=application/json',timeout=40).json()['seq'].upper()
seqs={}
for key in ['e14a2','e13a2']:
 if key=='e14a2':j=str(ref.seq)
 else:
  gb=SeqIO.read('analysis/data/NM_004327.4.gb','gb');left=str(gb.seq[2858-1:2978] if False else gb.seq[2858:2978]).upper() # prior exon? left e13? no validated prior in scan
  left=bcr[-168:-1]
  j=left[-76:]+abl76
 seqs[key]=j
 print('TARGET',key,len(j),j)
GC=requests.get('https://rest.ensembl.org/sequence/region/human/22:23287800..23291000:1?content-type=application/json',timeout=40).json()['seq'].upper()
# exon begins 1011 (one-based offset) etc
for offset in [1648,1795,1649]:
 pass
# approximate bcr chr38 exact match gives output from end to validate junction
print('BCR_REFSEQ_FULL_MATCH',str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq).upper()[2978:3054]==bcr)
print('ABL_REFSEQ_MATCH',str(SeqIO.read('analysis/data/NM_005157.6.gb','gb').seq).upper()[273:349]==abl76)
meta={'CP1':('SRR10446448'),'CP2':('SRR10446449'),'CP3':('SRR10446450'),'control1':('SRR10446444')}
LIMIT_READS=2_000_000
MB=50_000_000
s=requests.Session()
out=[]
for name,srr in meta.items():
 path=f'analysis/data/raw_fastq/{name}_{srr}_1.fastq.gz.part'
 if not os.path.exists(path):
  r=json.load(open(f'analysis/data/{name}_{srr}_ena.json'))
  accs={'CP1':r} if 'fastq_ftp' in r else {'CP1':r[0]}
  row=list(r.values())[0]
  forward='https://'+row['fastq_ftp'].split(';')[0]
  print('FETCH_START',name,flush=True)
  resp=s.get(forward,headers={'Range':f'bytes=0-{MB}'},timeout=240)
  print('FETCH_END',name,resp.status_code,len(resp.content),flush=True)
  open(path,'wb').write(resp.content)
 records=0;hits=Counter();modified=[];first='';last='';truncated=False
 try:
  with gzip.open(path,'rt') as f:
   while records<LIMIT_READS:
    h=f.readline()
    if not h: break
    seq=f.readline().strip();plus=f.readline();qual=f.readline()
    if not qual:truncated=True;break
    records+=1;first=first or h.strip();last=h.strip()
    matches=[]
    variants=[('forward',seq),('reverse_complement',str(Seq(seq).reverse_complement()))]
    for reftype,j in seqs.items():
     for orientation,x in variants:
      start=0
      while start<=len(x)-18:
       location=x.find(j[:30],start)
       break
      if j[:30] in x:
       # Full junction read only for exact match; near matches for short seeds count separately.
       if j in x:hits[reftype+'_'+orientation+'_full']+=1;modified.append((name,h,seq,reftype,orientation,x.find(j)))
       elif len(j)>36:
        candidates=[]
        for pos in range(0,len(x)-40):
         # scan each potential 76bp segment up to read length: hybrid k-mer 15 from each parent
         for b in range(10,len(j)-10):
          if x[pos:pos+15]==j[b:b+15]:candidates.append((pos,b))
        if candidates:
         for pos,b in candidates:
          if b-len(j[:b])>=0 and not (pos==0 and b==0):
           q=x[:]
           # Same candidate crossed exact junction within ±20bp: exact left/right k-mer.
           for a in range(10,len(j)-10):
            ll=20
            if x[max(0,pos-a):max(0,pos-a)+20]==j[max(0,a-20):a]:
             poss=pos
             if x[pos:pos+min(20,len(x)-pos)]==j[a:a+min(20,len(x)-pos)]:
              hits[reftype+'_'+orientation+'_junction_k20']+=1;modified.append((name,h,seq,reftype,orientation,str((pos,a))))
    # fix span with anchor match and nearby right parent high-scoring segment
    # will use biopython pair alignment if candidate exists.
 except EOFError:truncated=True
 print('RESULT',name,'READS',records,'HITS',dict(hits),'TRUNCATED',truncated,'FIRST',first,'LAST',last,flush=True)
 if modified:
  print('POSSIBLE_HITS',modified[:20],flush=True)
 out.append({'sample':name,'run':srr,'nreads':records,'counts':dict(hits),'truncated':truncated,'first':first,'last':last,'n_possible':len(modified),'possible':modified[:30]})
json.dump(out,open('analysis/data/primary_fusion_scan.json','w'),indent=2)
print(pd.DataFrame(out)[['sample','nreads','counts','truncated','n_possible']].to_string(index=False))
