import gzip,struct,io,requests,json,concurrent.futures,pysam,os
P='/app/data/raw/'
# Use tabix's hierarchical bins to fetch only the matching BGZF blocks via HTTP ranges.
def get_range(trait,regs):
 b=io.BytesIO(gzip.open(P+trait+'.tbi','rb').read())
 def i(n=1):return struct.unpack('<'+'i'*n,b.read(4*n))
 def q(n=1):return struct.unpack('<'+'Q'*n,b.read(8*n))
 assert b.read(4)==b'TBI\1'; n,fmt,cseq,cbeg,cend,meta,skip,l=i(8); names=b.read(l).strip(b'\0').decode().split('\0'); chunks=[]
 for chrom in names:
  selected=set()
  for ch,start,end in regs:
   if chrom.removeprefix('chr')==ch:
    for shift,offset in [(29,0),(26,1),(23,9),(20,73),(17,585),(14,4681)]:selected.update(range(offset+(start>>shift),offset+((end-1)>>shift)+1))
  for _ in range(i()[0]):
   binid,num=i(2); z=q(num*2)
   if binid in selected:chunks.extend((v>>16,w>>16) for v,w in zip(z[::2],z[1::2]))
  b.seek(8*i()[0],1)
 ranges=[(0,65535)]
 for start,end in sorted((v,w+65535) for v,w in chunks):
  if start<=ranges[-1][1]+1:ranges[-1]=(ranges[-1][0],max(end,ranges[-1][1]))
  else:ranges.append((start,end))
 url=open(P+trait+'.url').read(); path=P+trait+'.sparse.bgz'
 if not os.path.exists(path):
  with open(path,'wb') as o,requests.Session() as ses:
   for start,end in ranges:
    r=ses.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=30);assert r.status_code==206,(r.status_code,url);o.seek(start);o.write(r.content); total=int(r.headers['Content-Range'].split('/')[-1]);
   # Copy canonical BGZF end block for htslib's file completeness check.
   r=ses.get(url,headers={'Range':'bytes=-28'},timeout=30);assert r.status_code==206 and len(r.content)==28;o.seek(total-28);o.write(r.content)
 with pysam.TabixFile(path,index=P+trait+'.tbi') as tx,open('/app/analysis/tables/'+trait+'.tsv','w') as out:
  with pysam.BGZFile(path) as raw: print(raw.readline().decode(),file=out)
  counts=[]
  for ch,start,end in regs:
   chrom=next(v for v in tx.contigs if v.removeprefix('chr')==ch); count=0
   for line in tx.fetch(chrom,start,end): print(line,file=out);count+=1
   counts.append(count)
 print(trait, 'tabix columns',fmt,cseq,cbeg,cend,'interval row counts',counts,'wire bytes',sum(y-x+1 for x,y in ranges),flush=True)
 os.remove(path)
regs=[('2',31000000,31800000),('4',8500000,10800000),('4',87000000,90000000)] # XDH, SLC2A9, ABCG2, GRCh37
print('intervals (zero-based half-open)',regs,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(lambda t:get_range(t,regs),['urate','gout','gout2','creatinine']))
