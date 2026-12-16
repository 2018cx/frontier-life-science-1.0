import struct,subprocess,sys,os,zlib,binascii
URL='https://cmp.cog.sanger.ac.uk/download/Project_score_raw_counts.zip'
RESOLVE='cmp.cog.sanger.ac.uk:443:193.62.207.3'
def entries(cd):
 p=0; out=[]
 while p<len(cd):
  x=struct.unpack_from('<4s6H3L5H2L',cd,p); n,e,c=x[10],x[11],x[12]
  out.append(dict(name=cd[p+46:p+46+n].decode(),flag=x[3],method=x[4],crc=x[7],csize=x[8],usize=x[9],off=x[16]))
  p+=46+n+e+c
 return out
def curl_range(start,end,out):
 subprocess.run(['curl','-sS','--retry','4','--retry-all-errors','--max-time','300','--resolve',RESOLVE,'-r',f'{start}-{end}',URL,'-o',out],check=True)
def fetch(e,path):
 hdr=path+'.hdr'; curl_range(e['off'],e['off']+29,hdr)
 hb=open(hdr,'rb').read(); assert hb[:4]==b'PK\x03\x04'
 n,x=struct.unpack_from('<HH',hb,26); ds=e['off']+30+n+x
 raw=path+'.raw'; curl_range(ds,ds+e['csize']-1,raw)
 if e['method']==0: data=open(raw,'rb').read()
 elif e['method']==8: data=zlib.decompress(open(raw,'rb').read(),-15)
 else: raise ValueError(e['method'])
 if len(data)!=e['usize'] or (binascii.crc32(data)&0xffffffff)!=e['crc']: raise ValueError('integrity')
 open(path,'wb').write(data); os.unlink(hdr);os.unlink(raw)
if __name__=='__main__':
 end=struct.unpack('<4s4H2LH',open('/app/analysis/projectscore_zip_tail.bin','rb').read()[-22:])[3]
 cd=open('/app/analysis/projectscore_cd.bin','rb').read(); es=entries(cd)
 for e in es:
  if e['name'].endswith(sys.argv[1]): fetch(e,sys.argv[2]);print(e)
