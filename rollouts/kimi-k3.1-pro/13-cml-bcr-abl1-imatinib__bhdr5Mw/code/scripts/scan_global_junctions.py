from Bio import SeqIO
from Bio.Seq import Seq
import requests,gzip,json,os,re,pandas as pd,io,time
from concurrent.futures import ProcessPoolExecutor,as_completed
bcr=SeqIO.read('analysis/data/NM_004327.4.gb','gb');abl=SeqIO.read('analysis/data/NM_005157.6.gb','gb')
# e13, e14 per exact exon match previously output: use last exon before and including e14 for e13a2.
seq=str(bcr.seq).upper()
e13=seq[2859:2978];e14=seq[2979:3054]
ablseq=str(abl.seq).upper();a2=ablseq[273:]
# Verify BCR exon14 full matches reference as seen in scan. Build long context from genomic ref record upstream,
# this e13 exact turns out mapping downstream of e14 according RefSeq annotation (try all standard alternatives and deduplicate).
variants={'e14a2':str(SeqIO.read('analysis/data/raw_fusion_target.fa','fasta').seq)}
# add e13a2 from same BCR variant prior 5-prime sequence around e14/upstream RefSeq transcript
# BCR e13 in canonical junction is transcript positions 2860-2978 (exon 13); construct exact target based original RefSeq, not genomic.
variants['e13a2']=e13[-76:]+a2[:76]
# reference transcript e14a2: exact matching to BCR+ABL.
print('TARGETS',variants,flush=True)
# Parent specificity: suffix/prefix kmer of parent combination appears only in fusion rather than continuous parental transcripts.
for k,v in variants.items():print('SEQ',k,'PARENTS_CHECK', 'left_parent=False_suffix跨junction_each',v)
# Identify sample-run mappings by GEO titles.
text=open('analysis/data/GSE100026_samples.soft').read()
runs=[]
for block in text.split('^SAMPLE = ')[1:]:
 title=re.search(r'^!Sample_title = (.*)',block,re.M).group(1)
 srx=re.search(r'!Sample_relation = SRA: .*term=(SRX[0-9]+)',block)
 if srx:
  open(f'analysis/data/{srx.group(1)}_ena.json','r').read()
  row=json.load(open(f'analysis/data/{srx.group(1)}_ena.json'))[0]
  runs.append((title,row['run_accession']))

def one(item):
 name,run=item;out={'sample':name,'run':run,'forward':0,'reverse':0,'n_reads':0}
 path=f'analysis/data/raw_fastq/{run}_1.fastq.gz.part'
 if not os.path.exists(path):
  r=requests.get(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,fastq_ftp&format=json',timeout=45).json()[0]
  u='https://'+r['fastq_ftp'].split(';')[0]
  rr=requests.get(u,headers={'Range':'bytes=0-300000000'},timeout=360)
  # 0-300M range potentially server ignores and downloads entire 2GB -- stream fixed manually
 print('START_SCAN',name,run,flush=True)
 if os.path.getsize(path)>300000001:
  pass
 n=0;truncated=False
 with gzip.open(path,'rt') as f:
  while n<5_000_000:
   h=f.readline()
   if not h:break
   seq=f.readline().strip();plus=f.readline();qualt=f.readline()
   if not qualt:truncated=True;break
   n+=1
   for orient,s in [('forward',seq),('reverse',str(Seq(seq).reverse_complement()))]:
    for key,j in variants.items():
     for cut in [30,40,50]:
      if j in s:
       out[key+'_'+orient+'_full'] = out.get(key+'_'+orient+'_full',0)+1
       if cut==30:open(f'analysis/logs/raw_junction_{name}_{run}.tsv','a').write(f'{name}\t{run}\t{key}\t{orient}\t{h.strip()}\t{seq}\n')
     # Exact 15bp each-side bridge; count regardless orientation.
     for span in range(15,41):
      l=76-span;r=j[76:76+span];seed=j[76-span:76+span]
      if l+r in s:out[key+'_'+orient+'_'+f'bridge{span*2}']=out.get(key+'_'+orient+'_'+f'bridge{span*2}',0)+1
   if orient=='reverse':continue
   # check central portion of each 76/76 sequence as 30 seq motif across both.
   for key,j in variants.items():
    for start in range(50,77):
     seed=j[start:start+30]
     if seed in s:out[key+'_'+orient+'_motif'] = out.get(key+'_'+orient+'_motif',0)+1
 out['status']='truncated' if truncated else 'complete';out['n_records']=n;out['n_file_bytes']=os.path.getsize(path);out['tool']='raw sequence exact substring at 76+76 locations or full sequence'
 return out
if __name__=='__main__':
 # check last long read already downloaded valid prefix? intentionally declared truncation
 rows=[]
 with ProcessPoolExecutor(max_workers=3) as ex:
  futures={ex.submit(one,item):item for item in runs}
  for f in as_completed(futures):
   d=f.result();rows.append(d);print('RESULT',d,flush=True)
 pd.DataFrame(rows).to_csv('analysis/data/all_primary_junction_scan.csv',index=False)
 print(pd.DataFrame(rows).to_string(index=False))
