import struct,gzip,zlib,requests,json,math,concurrent.futures
from pathlib import Path
P=Path('/app/data/raw'); from scipy.stats import norm
ids=['rs76992529','rs28933979','rs28933981']; pos={json.loads((P/(i+'.json')).read_text())['mappings'][0]['start']:i for i in ids}; print('GRCh38 mapping',pos)
base='https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_'; panel={'fgorgan':('18',base+'E4_AMYL_ORGAN.gz'),'fgunspec':('18',base+'E4_AMYLNAS.gz'),'fgsecondary':('18',base+'E4_AMYL_SCNDSYST.gz'),'pan_idx':('18','https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/icd10-E85-both_sexes.tsv.bgz')}
def tbi(path,chr,lo,hi):
 buf=gzip.decompress(path.read_bytes());ptr=4
 def take(f):
  nonlocal ptr
  x=struct.unpack_from('<'+f,buf,ptr);ptr+=struct.calcsize('<'+f);return x
 assert buf[:4]==b'TBI\1'; n,fmt,cseq,cbeg,cend,meta,skip,l=take('8i'); names=buf[ptr:ptr+l].rstrip(b'\0').decode().split('\0');ptr+=l
 for label in names:
  nb,=take('i'); chunks=[]
  for _ in range(nb):
   bn,nc=take('Ii'); chunks.extend(take('QQ') for _ in range(nc) if True)
  ni,=take('i');lin=take(f'{ni}Q');
  if label==chr:
   a=lin[(lo-1)//16384];b=next(x for x in lin[(hi-1)//16384+1:] if x>a);return (a>>16,a&65535,b>>16)
 raise ValueError(names)
def fetch(item):
 k,(chrom,u)=item; a,off,b=tbi(P/k,chrom,31560000,31630000);r=requests.get(u,headers={'Range':f'bytes={a}-{b+65535}'},params={'locus':a},timeout=50);print(k,r.status_code,r.headers.get('Content-Range')); assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-');
 buf=r.content;out=[];i=0
 while i+18<len(buf):
  bs=int.from_bytes(buf[i+16:i+18],'little')+1
  if i+bs>len(buf):break
  out.append(zlib.decompress(buf[i:i+bs],wbits=31));i+=bs
 data=b''.join(out)[off:].decode(); lines=[l for l in data.splitlines() if l.startswith(chrom+'\t') and 31560000<=int(l.split('\t')[1])<=31630000];(P/(k+'_region.tsv')).write_text('\n'.join(lines)+'\n');
 print(k,'locus rows',len(lines),'min/max',lines[0].split('\t')[1],lines[-1].split('\t')[1]);
 for x in lines:
  t=x.split('\t'); p=int(t[1]);
  if p in pos or (k!='pan_idx' and t[4] in pos.values()):
   if k=='pan_idx': beta,se=map(float,t[6:8]); pv='10^-'+t[8]
   else:beta,se=map(float,t[8:10]);pv=t[6];
   print(k,pos.get(p),x,'OR CI', [round(math.exp(x),3) for x in (beta,beta-1.96*se,beta+1.96*se)],'p',pv)
 if k!='pan_idx':
  top=min(lines,key=lambda v:float(v.split('\t')[6]));print(k,'best in extracted interval (descriptive)',top)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(fetch,panel.items()))
pop=P/'US_variant.json'
if pop.exists():
 j=json.loads(pop.read_text()); print('Ensembl 1000 Genomes rs76992529',[(x.get('population'),x.get('allele'),x.get('allele_count')) for x in j['populations'] if x['population'] in ('1000GENOMES:phase_3:AFR','1000GENOMES:phase_3:EUR')]);
