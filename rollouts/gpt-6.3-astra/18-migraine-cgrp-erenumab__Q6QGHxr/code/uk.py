from regions import *
import pandas as pd,zlib
u='https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/categorical-20002-both_sexes-1265.tsv.bgz'
idx=indices('ukmig');head=zlib.decompress(requests.get(u,headers={'Range':'bytes=0-65535'}).content,31).splitlines()[0]
def lift(c,p):
 for line in gzip.open('chain.gz','rt'):
  a=line.split()
  if not a:continue
  if a[0]=='chain':
   ok=a[2]=='chr'+c and a[7]==a[2] and a[9]=='+' and int(a[5])<p<=int(a[6]);x=int(a[5]);y=int(a[10]);continue
  if ok:
   if x<p<=x+int(a[0]):return y+p-x
   if len(a)==3:x+=int(a[0])+int(a[1]);y+=int(a[0])+int(a[2])
def fetchuk(g):
 d=pd.read_table(g+'.tsv',dtype={'#chrom':str});c=d['#chrom'][0];s,e=genes[g,c];d=d[d.af_alt.between(.01,.99)&d.pos.between(s-50000,e+50000)].sort_values('pval');start=lift(c,s-50000);end=lift(c,e+50000);print(g,start,end,flush=True);off=idx[c][(start-1)//16384];lo=off>>16;hi=(idx[c][end//16384+2]>>16)+65536
 r=requests.get(u,headers={'Range':f'bytes={lo}-{hi}'},timeout=30);assert r.status_code==206
 f=bgzf.BgzfReader(fileobj=io.BytesIO(r.content),mode='rb');f.seek(off%65536)
 with open('uk'+g+'.tsv','wb') as out:
  out.write(head+b'\n')
  while True:
   l=f.readline();a=l.split();p=int(a[1]);
   if p>end:break
   if p>=start:out.write(l)
 t=pd.read_table('uk'+g+'.tsv');t=t[(t.low_confidence_EUR==False)&t.af_controls_EUR.between(.01,.99)].sort_values('neglog10_pval_EUR',ascending=False);print(g,len(t),t.iloc[0][['pos','ref','alt','beta_EUR','neglog10_pval_EUR']].to_list())
 for a in d.itertuples():
  p=lift(c,a.pos);q=t[(t.pos==p)&(t.ref==a.ref)&(t.alt==a.alt)]
  if len(q):print(g,'first match',a.rsids,a.pval,a.beta,p,q.iloc[0][['beta_EUR','se_EUR','neglog10_pval_EUR']].to_list());break
with cf.ThreadPoolExecutor(4) as ex:list(ex.map(fetchuk,['CALCA','CALCRL','RAMP1','PHACTR1']))
