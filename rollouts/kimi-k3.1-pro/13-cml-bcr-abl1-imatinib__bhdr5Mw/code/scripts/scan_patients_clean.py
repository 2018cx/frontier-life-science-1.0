import requests,gzip,json,re,os,pandas as pd,time
from Bio import SeqIO
from Bio.Seq import Seq
from concurrent.futures import ProcessPoolExecutor,as_completed
BCR=str(SeqIO.read('analysis/data/NM_004327.4.gb','gb').seq).upper();ABL=str(SeqIO.read('analysis/data/NM_005157.6.gb','gb').seq).upper()
func=SeqIO.read('analysis/data/raw_fusion_target.fa','fasta');full=str(func.seq).upper()
assert full[:76]==BCR[2978:3054];assert full[76:]==ABL[273:349]
# The preceding annotated exon ends with the exact reported K562 splice donor junction.
variants={'e14a2':full,'e13a2':BCR[2858:2978][-76:]+full[76:], 'e14a3':full[:76]+ABL[447:523], 'e13a3':BCR[2858:2978][-76:]+ABL[447:523]}
for name,fus in variants.items():print(name,'BCR_PART_ends',fus[76-5:76], 'ABL_PART_starts',fus[76:76+5],flush=True)
text=open('analysis/data/GSE100026_samples.soft').read();meta=[]
for block in text.split('^SAMPLE = ')[1:15]:
 title=re.search(r'^!Sample_title = (.*)',block,re.M).group(1)
 srx=re.search(r'!Sample_relation = SRA: .*term=(SRX[0-9]+)',block,re.M).group(1)
 run=json.load(open(f'analysis/data/{srx}_ena.json'))[0]['run_accession']
 meta.append((title,run))
print('META',meta,flush=True)
def download(run):
 path=f'analysis/data/raw_fastq/{run}_1.fastq.gz.part'
 if os.path.exists(path):return
 row=json.load(open(f'analysis/data/{run}_ena.json'))[0];u='https://'+row['fastq_ftp'].split(';')[0]
 # Never request an unlimited endpoint; cap server time. Use first 100MB explicitly.
 r=requests.get(u,headers={'Range':'bytes=0-100000000'},timeout=(20,360));r.raise_for_status()
 open(path,'wb').write(r.content)
def scan(item):
 name,run=item
 path=f'analysis/data/raw_fastq/{run}_1.fastq.gz.part';download(run)
 n=0;counts={};hits=[];trunc=False
 try:
  with gzip.open(path,'rt') as f:
   while True:
    h=f.readline()
    if not h:break
    seq=f.readline().strip();plus=f.readline();qual=f.readline()
    if not qual:trunc=True;break
    n+=1
    for orient,read in [('forward',seq),('reverse',str(Seq(seq).reverse_complement()))]:
     for v,j in variants.items():
      start=0;found=None
      if j in read:found='full'
      else:
       anchors=[]
       for left,right in [(j[65:76],j[76:87]),(j[61:76],j[76:91]),(j[61:76],j[76:86])]:
        li=read.find(left);ri=read.find(right)
        if ri>=0 and li>=0 and ri-li==76:
         found=f'junction_anchor_{len(left)}_{len(right)}'
      if found:
       key=value=v+'_'+orient+'_'+found;counts[key]=counts.get(key,0)+1
       hits.append({'name':name,'run':run,'fusion':v,'orient':orient,'read':seq,'match':found,'header':h.strip()})
 except EOFError:trunc=True
 stat={'name':name,'run':run,'records':n,'counts':counts,'truncated':trunc,'bytes':os.path.getsize(path),'hit_examples':hits[:10]}
 json.dump(stat,open(f'analysis/data/junction_stats_{name}_{run}.json','w'))
 print('DONE',stat,flush=True)
 return stat
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=3) as ex:
  outputs=list(ex.map(scan,meta))
 pd.DataFrame(outputs).to_csv('analysis/data/complete_CP_qPCR_READJUNCTION.csv',index=False)
